"""DoQSh alpha: replay supported QSAR models locally."""
import argparse
import csv
import json
from collections import defaultdict
from datetime import datetime
from html import escape
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors
from audit_model import audit as evidence, number, render
from . import targets, science, validation, extra_checks, stereo
from .deepchem_audit import audit_predictions, audit_deepchem
from . import refit
from .uncertainty import conformal_intervals
from .models import (FORMAT_V2, Model, available_descriptors, export_model, featurize,
                     load_model, rdkit_check)

__version__ = "0.3.0a10.dev0"
FEATURES = ("MolWt", "MolLogP", "TPSA", "NumRotatableBonds")
FORMAT = "doqsh-linear-v1"
RDKIT_STATUS = {"same": "Aynı sürüm", "different": "Sürüm farkı", "missing": "Sürüm kaydı yok"}


def features(mol):
    return [getattr(Descriptors, name)(mol) for name in FEATURES]


def _score(rows, field):
    rows = [r for r in rows if r[field] is not None and r["observed"] is not None]
    if not rows:
        return dict(n=0, molecules=0, r2=None, rmse=None, rmse_ci95=None)
    y = np.array([r["observed"] for r in rows])
    err = (y - [r[field] for r in rows])**2
    ss = np.sum((y-y.mean())**2)
    clusters = defaultdict(list)
    for r,e in zip(rows,err):
        clusters[r["key"]].append(e)
    groups = list(clusters.values())
    ci = None
    if len(groups) >= 2:
        sums, counts = np.array([sum(g) for g in groups]), np.array([len(g) for g in groups])
        rng = np.random.default_rng(42)
        means = []
        for _ in range(1000):
            ids = rng.integers(len(groups), size=len(groups))
            means.append(np.sqrt(sums[ids].sum()/counts[ids].sum()))
        ci = np.quantile(means,[.025,.975]).tolist()
    return dict(n=len(rows), molecules=len(groups), r2=float(1-err.sum()/ss) if ss else None,
                rmse=float(np.sqrt(err.mean())), rmse_ci95=ci)


def audit(data, model, *, output=None, metadata=None, atol=1e-6, reference=None, target_unit=None, target_atol=1e-6,
          training_recipe=None, permutations=19, scientific=True, fit_manifest=None):
    """Replay an explicitly supported JSON model. Return the HTML report path."""
    if not np.isfinite(atol) or atol < 0:
        raise ValueError("atol sonlu ve negatif olmayan bir sayı olmalı.")
    if (reference is None) != (target_unit is None):
        raise ValueError("Ölçüm denetimi için reference ve target_unit birlikte gerekli.")
    spec = json.loads(Path(model).read_text(encoding="utf-8-sig"))
    if type(permutations) is not int or permutations < 1:
        raise ValueError("Permütasyon sayısı pozitif tam sayı olmalı.")
    recipe=training_recipe if training_recipe is not None else spec.get("training_recipe")
    if isinstance(recipe,(str,Path)):
        recipe=json.loads(Path(recipe).read_text(encoding="utf-8-sig"))
    science_train=[]
    replay = load_model(spec)
    rdkit = rdkit_check(replay.rdkit_version)
    report = evidence(data, model, metadata)
    with Path(data).open(encoding="utf-8-sig",newline="") as handle:
        records = list(csv.DictReader(handle))
    target_check = targets.compare(records,reference,target_unit,target_atol) if reference is not None else None
    point=lambda r:number(r["y"]) if (r.get("relation") or "=").strip()=="=" else None
    train = defaultdict(list)
    train_sources, test_sources = set(), set()
    has_source = "source_id" in records[0]
    results, pending, unreadable_train = [], [], []
    for i,r in enumerate(records,2):
        smiles = (r["smiles"] or "").strip()
        m = Chem.MolFromSmiles(smiles) if smiles else None
        key = Chem.MolToSmiles(m) if m is not None and m.GetNumAtoms() else None
        split = r["split"].strip().lower()
        source = (r.get("source_id") or "").strip()
        if source and split in ("train", "test"):
            (train_sources if split=="train" else test_sources).add(source)
        if split == "train":
            if key is None:
                unreadable_train.append(i)
            else:
                train[key].append(i)
                if scientific:
                    x,err=replay.featurizer(m)
                    if err is None:
                        scaf=science.MurckoScaffoldSmiles(mol=m) or "acyclic"
                        science_train.append((x,point(r),scaf,i))
            continue
        res = dict(row=i,split=split,key=key,source_id=source,observed=point(r),submitted=number(r["y_pred"]),
                   replayed=None,absolute_error=None,replay_status="replayed",replay_detail="")
        if key is None:
            res.update(replay_status="unreadable_structure",replay_detail="SMILES okunamadı veya boş")
        else:
            x, problem = replay.featurizer(m)
            if problem:
                res.update(replay_status="feature_error",replay_detail=problem)
            else:
                pending.append((res,x))
        results.append(res)
    if pending:
        for (res,_),pred in zip(pending, replay.predict(np.vstack([x for _,x in pending]))):
            if np.isfinite(pred):
                res["replayed"] = float(pred)
            else:
                res.update(replay_status="prediction_error",replay_detail="Model sonlu tahmin üretmedi")
    test_keys = defaultdict(list)
    for r in results:
        if r["split"] == "test" and r["key"]:
            test_keys[r["key"]].append(r["row"])
    for r in results:
        r["matching_train_rows"] = train.get(r["key"],[]) if r["key"] else []
        r["matching_test_rows"] = test_keys.get(r["key"],[]) if r["split"] == "external" and r["key"] else []
        r["source_overlap"] = (r["source_id"] in train_sources or
            (r["split"]=="external" and r["source_id"] in test_sources)) if r["source_id"] else None
        if r["replayed"] is None:
            r["comparison"] = "not_replayed"
        elif r["submitted"] is None:
            r["comparison"] = "missing_submission"
        else:
            r["absolute_error"] = abs(r["replayed"]-r["submitted"])
            r["comparison"] = "mismatch" if r["absolute_error"] > atol else "within_tolerance"
    scores = {}
    for split in ("test","external"):
        sub = [r for r in results if r["split"]==split]
        if sub:
            # CSV and model scores always use the same replayed, submitted and measured records.
            paired = [r for r in sub if r["submitted"] is not None and r["replayed"] is not None]
            scores[split] = {"submitted":_score(paired,"submitted"), "replayed":_score(sub,"replayed"),
                             "paired_replayed":_score(paired,"replayed"),
                             "unseen":_score([r for r in sub if not r["matching_train_rows"]],"replayed")}
            if split == "external":
                scores[split]["unseen_train_test"] = _score([r for r in sub if not
                    (r["matching_train_rows"] or r["matching_test_rows"])],"replayed")
    checked = [r for r in results if r["absolute_error"] is not None]
    mismatch = [r["row"] for r in checked if r["absolute_error"] > atol]
    coverage = {}
    for s in scores:
        rr = [r for r in results if r["split"] == s]
        coverage[s] = dict(total=len(rr), missing_submission=sum(r["submitted"] is None for r in rr),
                       missing_target=sum(r["observed"] is None for r in rr),
                       unreadable_structure=sum(r["replay_status"]=="unreadable_structure" for r in rr),
                       not_replayed=sum(r["replayed"] is None for r in rr),
                       mismatched=sum(r["comparison"]=="mismatch" for r in rr))
        if has_source:
            known = sum(r["source_overlap"] is not None for r in rr)
            shared = sum(r["source_overlap"] is True for r in rr)
            report["findings"].append(dict(title=f"Kaynak kimliği örtüşmesi ({s})",
                status="Ortak kaynak gözlendi" if shared else "İnceleme gerekli",
                detail=f"{len(rr)} kaydın {known} tanesinde kaynak kimliği mevcut. {shared} kayıt referans "
                       "kümesindeki bilinen bir kaynakla eşleşti. Test için referans eğitim, dış küme için "
                       "eğitim ve testtir. Kaynak kimlikleri beyana dayanır."))
    detail_rdkit = {"same": "Model dosyasında kayıtlı RDKit sürümü kurulu sürümle aynı.",
        "different": f"Model {rdkit['model']} ile, denetim {rdkit['installed']} ile hesaplandı. Tanımlayıcı "
                     "hesapları sürümler arasında değişebilir; tolerans dışı tahminlerin bir kısmı bu farktan kaynaklanabilir.",
        "missing": f"Model dosyası rdkit_version alanı içermiyor. Denetim {rdkit['installed']} ile yapıldı. "
                   "Tolerans dışı tahminler sürüm farkından kaynaklanabilir."}[rdkit["status"]]
    report["findings"].insert(0, dict(title="RDKit sürümü (model / denetim)", status=RDKIT_STATUS[rdkit["status"]],
                                      detail=detail_rdkit))
    if unreadable_train:
        report["findings"].insert(1, dict(title="Okunamayan eğitim yapıları", status="Kısmen değerlendirildi",
            detail=f"{len(unreadable_train)} eğitim kaydı okunamadı ve örtüşme karşılaştırmasına katılmadı. "
                   "Kayıt numaraları (başlık 1): " + ", ".join(map(str, unreadable_train[:20]))))
    report.update(version=__version__, target_check=target_check, model_format=spec["format"], estimator=replay.kind,
                  n_features=replay.n_features, rdkit_check=rdkit, unreadable_train_rows=unreadable_train,
                  scores=scores, records=results, atol=atol, coverage=coverage,
                  compared=len(checked), mismatched_rows=mismatch,
                  scope="Kayıtlı modelin tahminleri RDKit özellikleriyle yeniden hesaplandı. "
                        "Eğitim geçmişi doğrulanmadı. OECD uygunluk onayı değildir.")
    scientific_results=science.run(replay,science_train,[(r,x) for r,x in pending if r["replayed"] is not None],recipe,
        permutations,len(science_train)!=report["counts"]["train"]) if scientific else {}
    report["scientific_checks"]=scientific_results
    extra=""
    if scientific_results:
        sh,dom,rob=(scientific_results[k] for k in ("shap","domain","robustness"))
        for f in report["findings"]:
            if f["title"] in ("SHAP analizi","Y-randomization","Uygulanabilirlik alanı"):
                f["title"]+=" · model kartı"
        def finding(name,result,msg):
            report["findings"].insert(1,dict(title=name,status="Hesaplandı" if result["status"]=="computed" else "Hesaplanamadı",
                detail=msg+" "+result["detail"]))
        finding("Y-scrambling ve iskelet çapraz doğrulaması",rob,
            (f"{rob['n_train']} eğitim kaydı, {rob['scaffold_folds']} kat, gerçek RMSE {rob['observed_rmse']:.4g}, "
             f"karıştırılmış medyan RMSE {np.median(rob['shuffled_rmse']):.4g}, {permutations} permütasyon, p={rob['p_value']:.4g}.") if rob["status"]=="computed" else "")
        finding("Yapısal özelliklerin eğitim aralığı",dom,
            (f"{dom['evaluated']} değerlendirme kaydından {len(dom['outside_rows'])} tanesi en az bir özellikte aralık dışında.") if dom["status"]=="computed" else "")
        finding("Model tahminine SHAP katkıları",sh,
            (f"{len(sh['rows'])} değerlendirme ve {len(sh['background_rows'])} arka plan kaydı. Ortalama mutlak katkılar: "+
            ", ".join(f"{k} {v:.3g}" for k,v in sh["top"].items())) if sh["status"]=="computed" else "")
        mapping=[("1 · Tanımlı endpoint","Model kartında tanım ve birim aranır. Ölçüm protokolü uzman tarafından incelenir."),
                 ("2 · Açık algoritma","Desteklenen modelin tahminleri yeniden hesaplanır. Eğitim geçmişi ayrıca doğrulanmalıdır."),
                 ("3 · Uygulanabilirlik alanı","Özellik aralığı kontrolü: "+("hesaplandı." if dom["status"]=="computed" else "yapılamadı.")),
                 ("4 · Uyum, sağlamlık ve tahmin gücü","Bildirilen bölmelerin skorları raporlanır. İskelet doğrulaması ve Y-scrambling: "+("hesaplandı." if rob["status"]=="computed" else "yapılamadı.")),
                 ("5 · Mümkünse mekanistik yorum","SHAP, tahminde özellik katkısını açıklar. Mekanistik yorum için bağımsız bilimsel kanıt gerekir.")]
        report["oecd_evidence"]=mapping
        extra="<h2>OECD ilkeleri ve denetim kapsamı</h2><ul>"+"".join(f"<li><b>{a}</b> · {b}</li>" for a,b in mapping)+"</ul>"
        if sh["status"]=="computed":
            extra+="<h2>SHAP · ortalama mutlak katkı</h2><table><tr><th>Özellik</th><th>Katkı (model çıktı birimi)</th></tr>"+ "".join(f"<tr><td>{escape(k)}</td><td>{v:.4g}</td></tr>" for k,v in sh["top"].items())+"</table><p>İmzalı kayıt bazlı katkılar ve referans tahmin audit.json içinde saklanır.</p>"
    lines = []
    fmt = lambda x: "—" if x is None else f"{x:.4f}"
    for split, parts in scores.items():
        for key,label in [("submitted","CSV tahminleri · ortak kayıtlar"),
                          ("paired_replayed","Model tahminleri · aynı ortak kayıtlar"),
                          ("replayed","Model tahminleri · ölçümü bulunan tüm kayıtlar"),
                          ("unseen","Eğitimde görülmemiş moleküller"),
                          ("unseen_train_test","Eğitim ve testte görülmemiş dış moleküller")]:
            if key not in parts:
                continue
            v = parts[key]
            ci = v["rmse_ci95"]
            lines.append(f"<tr><td>{split}</td><th>{label}</th><td>{v['n']}</td><td>{v['molecules']}</td>"
                         f"<td>{fmt(v['r2'])}</td><td>{fmt(v['rmse'])}</td><td>{' – '.join(map(fmt,ci)) if ci else '—'}</td></tr>")
    overlaps = [r for r in results if r["matching_train_rows"]]
    warnings = "".join(f"<li>{s} · {v['total']} kayıt içinde eksik/geçersiz CSV tahmini {v['missing_submission']}, "
                       f"eksik/geçersiz ölçüm {v['missing_target']}, okunamayan yapı {v['unreadable_structure']}, "
                       f"yeniden hesaplanamayan tahmin {v['not_replayed']}, tolerans dışı tahmin {v['mismatched']}.</li>"
                       for s,v in coverage.items())
    detail = "".join(f"<li>{r['split']} #{r['row']} ↔ train {', '.join(map(str,r['matching_train_rows']))}</li>" for r in overlaps)
    front = f"""<h1>DoQSh · Model denetimi</h1><p>{len(results)} değerlendirme kaydının {len(checked)} tanesinde
    tahmin çifti karşılaştırıldı. Mutlak tolerans {atol:g}. Tolerans dışındaki kayıt sayısı <b>{len(mismatch)}</b>.</p>
    <p>RDKit · {escape(RDKIT_STATUS[rdkit['status']])}: {escape(detail_rdkit)}</p>
    <ul>{warnings}</ul><p>CSV ve model skorlarını karşılaştırmak için ilk iki satırı kullanın.
    İki skor aynı ölçüm ve tahmin çiftlerini kapsar. Okunamayan veya yeniden hesaplanamayan kayıtlar skor dışında kalır.</p>
    <p><a href="records.csv">Kayıt bazında tahminler, karşılaştırma durumu ve eşleşen kayıt numaraları (CSV)</a></p>
    <p>Eğitimle örtüşen değerlendirme kaydı <b>{len(overlaps)}</b>. Kimlik ölçütü kanonik izomerik SMILES.</p>
    <table><tr><th>Küme</th><th>Değerlendirme</th><th>Kayıt</th><th>Molekül</th><th>R²</th><th>RMSE</th><th>RMSE %95 aralık</th></tr>
    {''.join(lines)}</table><p>RMSE aralıkları molekül bazlı 1000 bootstrap tekrarıyla hesaplandı.
    Bunlar sabit model ve mevcut örneklem için yaklaşık aralıklardır. Alt küme farkı nedensel etki göstermez.</p>
    <details><summary>Örtüşen kayıt numaraları ({len(overlaps)})</summary><ul>{detail}</ul></details>
    <details><summary>Tolerans dışındaki kayıtlar ({len(mismatch)})</summary>{escape(str(mismatch))}</details>"""
    if target_check is not None:
        labels = {"match":"uyumlu", "value_mismatch":"sayısal uyuşmazlık","ambiguous_reference":"birden çok kaynak kaydı",
                  "reference_missing":"referans bulunamadı","structure_mismatch":"yapı uyuşmazlığı",
                  "structure_unreadable":"okunamayan yapı","unsupported_unit":"desteklenmeyen birim","unusable_measurement":"eksik/geçersiz ölçüm"}
        hints = sum(r["hint"] is not None for r in target_check["records"])
        labels.update(bound_match="sınır değeri uyumlu",relation_mismatch="eşitsizlik uyuşmazlığı",unsupported_relation="desteklenmeyen eşitsizlik",endpoint_unverified="IC50 endpoint doğrulanamadı",assay_unverified="deney kimliği doğrulanamadı")
        summary = "".join(f"<li>{escape(split)} · "+", ".join(f"{labels[k]} = {v}" for k,v in c.items())+"</li>"
                          for split,c in target_check["counts"].items())
        front = front.replace("<ul>",f"<h2>Kaynak ölçümü denetimi</h2><p>Beyan edilen hedef birimi {escape(target_unit)}. "
            f"Kaynak {escape(target_check['reference_file'])}. Ölçüm toleransı {target_atol:g}. "
            f"Diğer enerji birimiyle sayısal olarak uyuşan şüpheli kayıt sayısı: {hints}. "
            "Karşılaştırma skorları veya tahminleri dönüştürmez. Birim ipucu kesin neden değildir. "
            "Kaynağın bağımsızlığı ve deney koşulları ayrıca incelenmelidir.</p>"
            f"<ul>{summary}</ul><p><a href='measurements.csv'>Kayıt bazında kaynak karşılaştırması</a></p><ul>",1)
    else:
        front += "<p>Kaynak ölçümü denetimi yapılmadı. Referans ölçüm tablosu sunulmadı.</p>"
    if scientific:
        key_by_row={i:key for key,indices in train.items() for i in indices}
        leave=validation.loo(replay,science_train,recipe,len(science_train)!=report["counts"]["train"],
                             [key_by_row[r[3]] for r in science_train])
    else:
        leave=dict(status="skipped",reason="Yalnızca yeniden hesaplama modu seçildi.")
    labels=[point(r) for r in records if r["split"].strip().lower()=="train"]
    # An incomplete training target distribution cannot be silently used as the reference.
    ytrain=labels if all(v is not None for v in labels) else []
    panels={}
    for split in scores:
        rr=[r for r in results if r["split"]==split]
        for name,field,subset in [("Model","replayed",rr),("Bildirilen CSV","submitted",rr),
                ("Referans kümelerde görülmeyen yapılar","replayed",[r for r in rr if r["key"] and
                not (r["matching_train_rows"] or r["matching_test_rows"])])]:
            pairs=[(r["observed"],r[field]) for r in subset if r["observed"] is not None and r[field] is not None]
            m=validation.metrics([a for a,_ in pairs],[b for _,b in pairs],ytrain,leave.get("q2"))
            m["eligible_rows"]=len(subset)
            panels[f"{split} · {name}"]=m
    report["classical_validation"]=dict(loo=leave,panels=panels)
    extra+=validation.section(panels,leave)
    checks=(leave, scientific_results.get("robustness",{}))
    if scientific and any(c.get("reason_code")=="refit_mismatch" for c in checks):
        diagnosis=refit.diagnose(science_train,key_by_row,[r["key"] for r in results],recipe,permutations,
                                 len(science_train)!=report["counts"]["train"])
        report["recipe_refit"]=diagnosis
        extra+=refit.section(diagnosis)
        report["findings"].append(dict(title="Yalnız eğitim tarifinin doğrulaması",
            status={"computed":"Hesaplandı","partial":"Kısmen hesaplandı","skipped":"Hesaplanamadı"}[diagnosis["status"]],
            detail=diagnosis.get("reason",f"{diagnosis['n_train_used']} eğitim satırı kullanıldı. "
                "Sonuçlar ayrı tarif doğrulaması bölümündedir. Kayıtlı modelin sonuçları değişmedi.")))
    trace=extra_checks.fit_trace(records,fit_manifest)
    note=extra_checks.skipped_refit_note(trace,scientific_results.get("robustness",{}),leave)
    if note:
        trace["skipped_checks_note"]=note
        report["findings"].append(dict(title="Atlanan testler ve fit kaydı",status="İnceleme gerekli",detail=note))
    stereo_by_row={s["row"]:s for s in report["stereo_overlap"]}
    stereo.analyze(report, [r["smiles"] for r in records], model=replay, atol=atol)
    for r in results:
        r["stereo_only_train_rows"]=stereo_by_row.get(r["row"],{}).get("train_rows",[])
        r["stereo_only_test_rows"]=stereo_by_row.get(r["row"],{}).get("test_rows",[])
    interval=extra_checks.intervals(records,results)
    near=extra_checks.neighborhood(records,results)
    report.update(fit_trace=trace,prediction_intervals=interval,structural_neighbors=near)
    extra+="<h2>Eğitim sızıntısı, yapısal benzerlik ve belirsizlik</h2>"
    extra+="<p>Fit kaydı: "+{"leakage":"ayrılmış kayıtlar fit işleminde kullanılmış","unverified":"doğrulanamadı","no_overlap_in_log":"sunulan olaylarda ayrılmış kayıt görülmedi"}[trace["status"]]+". "+trace["detail"]+"</p>"
    for event in trace.get("events",[]):
        extra+=f"<p>{escape(event['stage'])} · fit kaydı {event['n']}, ayrılmış kayıt {len(event['heldout'])}, bilinmeyen kimlik {len(event['unknown'])}.</p>"
    if near["median"] is not None:
        extra+=f"<p>{near['n_evaluated']} yapı için en yakın eğitim komşusuna medyan Tanimoto benzerliği {near['median']:.3f}. Tek başına alan içinde/dışında kararı vermez.</p>"
    extra+="<p>"+interval["detail"]+"</p>"
    for g in interval.get("groups",[]):
        extra+=f"<p>{g['split']} · nominal %{100*g['nominal']:.1f}, gözlenen kapsama {g['covered']}/{g['n']} (%{100*g['coverage']:.1f}), ortalama genişlik {g['mean_width']:.4g}.</p>"
    if interval.get("unusable_rows"):extra+=f"<p>Aralık hesabına alınamayan kayıt: {len(interval['unusable_rows'])}.</p>"
    page = render(report).replace("<h1>QSAR-Inspector</h1>",front+extra).replace("QSAR-Inspector denetimi","DoQSh denetimi")
    payload = json.dumps(report,ensure_ascii=False,allow_nan=False,indent=2)
    dest = Path(output) if output else Path(datetime.now().strftime("doqsh-%Y%m%d-%H%M%S-%f"))
    dest.mkdir(parents=True,exist_ok=False)
    if "recipe_refit" in report:
        refit.write_predictions(dest,report["recipe_refit"])
    stereo.write_pairs(dest,report)
    (dest/"audit.json").write_text(payload,encoding="utf-8")
    if leave["status"]=="computed":
        with (dest/"loo_predictions.csv").open("w",encoding="utf-8-sig",newline="") as handle:
            w=csv.writer(handle)
            w.writerow(["input_row","observed","loo_prediction","loo_residual","leave_one_molecule_out_prediction"])
            group_pred=leave.get("leave_one_molecule_out",{}).get("predictions",[None]*len(science_train))
            for (_,y,_,i),p,g in zip(science_train,leave["predictions"],group_pred):
                w.writerow([i,y,p,y-p,g])
    if target_check is not None:
        targets.write_csv(dest/"measurements.csv",target_check["records"])
    with (dest/"records.csv").open("w",encoding="utf-8-sig",newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["row","split","key","source_id","source_overlap","observed","submitted","replayed",
            "absolute_error","comparison","replay_status","replay_detail","matching_train_rows","matching_test_rows","stereo_only_train_rows","stereo_only_test_rows"])
        writer.writeheader()
        for row in results:
            exported = dict(row)
            exported["key"] = exported["key"] or ""
            for k in ("key","source_id","replay_detail"):
                if exported[k].lstrip().startswith(("=", "+", "-", "@")):
                    exported[k] = "'" + exported[k]
            writer.writerow({**exported, **{k:" ".join(map(str,row[k])) for k in
                            ("matching_train_rows","matching_test_rows","stereo_only_train_rows","stereo_only_test_rows")}})
    (dest/"report.html").write_text(page,encoding="utf-8")
    return dest/"report.html"


def demo(output=None):
    p = Path(__file__).parent/"example"
    return audit(p/"data.csv",p/"model.json",metadata=p/"card.json",output=output,
                 training_recipe={"estimator":"LinearRegression","params":{},"scaler":None})


def cli():
    parser=argparse.ArgumentParser(prog="doqsh")
    sub=parser.add_subparsers(dest="command",required=True)
    d=sub.add_parser("demo")
    uq=sub.add_parser("intervals",help="Regresyon için yüzde 90 tahmin aralığı ve grup kapsaması")
    uq.add_argument("data")
    uq.add_argument("--output",required=True)
    uq.add_argument("--fit-manifest")
    uq.add_argument("--method",choices=["global","similarity"],default="global",
                    help="Ortak yarı genişlik (global) veya benzerlik grubuna özgü yarı genişlik (similarity)")
    table=sub.add_parser("predictions",help="Denetimi dışarıdan gelen regresyon tahminleriyle çalıştır")
    table.add_argument("data")
    table.add_argument("--output",required=True)
    a=sub.add_parser("audit")
    a.add_argument("data")
    a.add_argument("--model",required=True)
    a.add_argument("--metadata")
    a.add_argument("--reference", help="Reference measurement CSV")
    a.add_argument("--target-unit",choices=["kcal/mol","kJ/mol","pIC50"])
    a.add_argument("--fit-manifest",help="Fit aşamalarına giren kayıt kimliklerini içeren JSON")
    a.add_argument("--target-atol",type=float,default=1e-6)
    a.add_argument("--atol",type=float,default=1e-6)
    a.add_argument("--training-recipe",help="İsteğe bağlı JSON eğitim tarifi")
    a.add_argument("--permutations",type=int,default=19)
    a.add_argument("--replay-only",action="store_true")
    for p in (d,a):
        p.add_argument("--output")
    args=parser.parse_args()
    if args.command=="intervals":
        page=conformal_intervals(args.data,output=args.output,method=args.method,fit_manifest=args.fit_manifest)
        print(page.resolve())
        if json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))["status"] in ("blocked","insufficient_calibration"):
            raise SystemExit(2)
        return
    if args.command=="predictions":
        print(audit_predictions(args.data, output=args.output).resolve())
        return
    print((demo(args.output) if args.command=="demo" else audit(args.data,args.model,metadata=args.metadata,
          atol=args.atol,output=args.output,reference=args.reference,target_unit=args.target_unit,target_atol=args.target_atol,
          training_recipe=args.training_recipe,permutations=args.permutations,scientific=not args.replay_only,fit_manifest=args.fit_manifest)).resolve())
