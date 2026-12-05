"""Local, prediction-based audit of a submitted regression model."""
import argparse
import csv
import hashlib
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def number(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def stereo_overlap(parts):
    """Compare evaluation records with their references after removing only stereochemistry.

    Test records are compared with train; external records with train and test,
    the same references used for exact structure overlap.
    """
    cache = {}
    def without_stereo(key):
        if key not in cache:
            mol = Chem.MolFromSmiles(key)
            Chem.RemoveStereochemistry(mol)
            cache[key] = Chem.MolToSmiles(mol, isomericSmiles=True)
        return cache[key]
    index = {split: defaultdict(list) for split in ("train", "test")}
    for split, rows in index.items():
        for row, key, *_ in parts[split]:
            if key:
                rows[without_stereo(key)].append((row, key))
    def others(split, key):
        return [i for i, other in index[split].get(without_stereo(key), ()) if key != other]
    matches = []
    for split in ("test", "external"):
        for row, key, *_ in parts[split]:
            if key:
                train = others("train", key)
                test = others("test", key) if split == "external" else []
                if train or test:
                    matches.append(dict(row=row, split=split, train_rows=train, test_rows=test))
    return matches


def audit(data, model, metadata=None, *, require_train=True):
    meta = json.loads(Path(metadata).read_text(encoding="utf-8-sig")) if metadata else {}
    if not isinstance(meta, dict) or any(not isinstance(v, str) for v in meta.values()):
        raise ValueError("Model kartı metin alanlarından oluşan bir JSON nesnesi olmalı.")
    if model is not None and not Path(model).stat().st_size:
        raise ValueError("Model dosyası boş.")
    findings = []
    def add(title, status, detail):
        findings.append(dict(title=title, status=status, detail=detail))
    def declaration(title, field):
        value = meta.get(field, "").strip()
        add(title, "Araştırmacı beyanı" if value else "Bilgi sunulmadı",
            value or "Model kartında açıklama bulunmuyor.")

    parts = {k: [] for k in ("train", "test", "external")}
    with Path(data).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        missing = {"smiles", "split", "y", "y_pred"} - set(fields)
        if missing or len(set(fields)) != len(fields):
            raise ValueError("CSV başlıklarını kontrol edin. Gerekli alanlar: smiles, split, y, y_pred.")
        for i, row in enumerate(reader, 2):
            split = (row["split"] or "").strip().lower()
            if split not in parts or None in row:
                raise ValueError(f"CSV satırı {i}: bölme etiketi veya sütun sayısı geçersiz.")
            s = (row["smiles"] or "").strip()
            m = Chem.MolFromSmiles(s) if s else None
            key = Chem.MolToSmiles(m) if m is not None and m.GetNumAtoms() else None
            scaffold = MurckoScaffoldSmiles(mol=m) if key else None
            point=number(row["y"]) if (row.get("relation") or "=").strip()=="=" else None
            parts[split].append((i, key, scaffold, point, number(row["y_pred"])))
    if require_train and not parts["train"]:
        raise ValueError("En az bir train ve bir test veya external kaydı gerekli.")
    if not (parts["test"] or parts["external"]):
        raise ValueError("En az bir test veya external kaydı gerekli.")
    if not parts["train"]:
        add("Eğitim kayıtları", "Veri sunulmadı", "Eğitime göre yapısal örtüşme ve eğitim referanslı ölçütler doğrulanamaz.")
    declaration("Ölçülen özellik ve birim (endpoint)", "endpoint")
    declaration("Algoritma ve ön işleme", "algorithm")
    declaration("Moleküler standardizasyon protokolü", "standardization")
    invalid = sum(r[1] is None for rows in parts.values() for r in rows)
    add("Yapıların okunabilirliği", "Eksik yapı bilgisi" if invalid else "Hesaplandı",
        f"{invalid} satırda yapı okunamadı. Kanonik izomerik SMILES karşılaştırıldı. Tuz ve tautomer eşdeğerliği incelenmedi.")
    metrics = {}
    stereo = stereo_overlap(parts)
    partial = invalid or not parts["train"]
    status = "Eşleşme gözlendi" if stereo else ("Veri yetersiz" if partial else "Eşleşme gözlenmedi")
    add("Stereokimya farkıyla eğitim kümesine eşleşen kayıtlar", status,
        f"{len(stereo)} değerlendirme kaydı en az bir farklı referans yapısıyla stereokimya kaldırılınca eşleşti. "
        "Test kayıtları eğitimle, external kayıtları eğitim ve testle karşılaştırıldı. "
        "İzotop etiketleri korundu. Belirtilmemiş stereokimya da fark sayılır. "
        "Bu eşleşme tek başına sızıntı kanıtı değildir. Tam yapı kopyaları ayrıca sayılır."
        + (" Eksik eğitim verisi veya okunamayan yapılar karşılaştırmayı sınırlar." if partial else ""))
    for name in ("test", "external"):
        rows = parts[name]
        if not rows:
            continue
        ref = parts["train"] + (parts["test"] if name == "external" else [])
        reference = "train + test" if name == "external" else "train"
        keys = {r[1] for r in ref if r[1]}
        shared = [r[0] for r in rows if r[1] and r[1] in keys]
        incomplete = not parts["train"] or any(r[1] is None for r in rows + ref)
        add(f"Molekül örtüşmesi ({reference} / {name})",
            "Risk tespit edildi" if shared else ("Kısmen değerlendirildi" if incomplete else "Örtüşme gözlenmedi"),
            f"{len(shared)}/{len(rows)} değerlendirme satırı referans kümesinde de var. "
            + ("İlk kayıt numaraları (başlık 1): " + ", ".join(map(str, shared[:20])) if shared else ""))
        rings = {r[2] for r in ref if r[2]}
        nring = sum(bool(r[2]) for r in rows)
        shared_ring = sum(bool(r[2]) and r[2] in rings for r in rows)
        add(f"İskelet ayrımı ({reference} / {name})", "Örtüşme gözlendi" if shared_ring else
            ("Kısmen değerlendirildi" if incomplete or nring != len(rows) or not rings else "Örtüşme gözlenmedi"),
            f"{shared_ring}/{nring} halkalı değerlendirme kaydı ortak Bemis–Murcko iskeleti taşıyor. "
            "Halkasız yapılar karşılaştırma dışında. Bu kontrol çapraz doğrulama yapıldığını göstermez.")
        valid = [(y, p) for _, _, _, y, p in rows if y is not None and p is not None]
        n = len(valid)
        total = sum((y-p)**2 for y,p in valid)
        mean = sum(y for y,_ in valid)/n if n else None
        ss = sum((y-mean)**2 for y,_ in valid)
        metrics[name] = dict(n_total=len(rows), n_scored=n, rmse=math.sqrt(total/n) if n else None,
                             mae=sum(abs(y-p) for y,p in valid)/n if n else None,
                             r2=1-total/ss if ss and n > 1 else None)
    declaration("Y-randomization", "y_randomization")
    declaration("Uygulanabilirlik alanı", "applicability_domain")
    declaration("SHAP analizi", "shap")
    declaration("Mekanistik yorum", "mechanism")
    declaration("Tahmin belirsizliği ve kalibrasyon", "uncertainty")
    add("Bağımsız dış validasyon", "Köken incelemesi gerekli" if parts["external"] else "Dış küme sunulmadı",
        f'{len(parts["external"])} external kaydı. ' + (meta.get("external_origin") or "Bağımsız köken doğrulanmadı."))
    return dict(version="0.1", rdkit=rdBase.rdkitVersion, counts={k:len(v) for k,v in parts.items()},
                inputs={k:dict(name=Path(p).name, sha256=digest(p)) for k,p in
                        [("data",data),("model",model),("metadata",metadata)] if p},
                findings=findings, metrics=metrics, stereo_overlap=stereo, scope="Regresyon denetimi. Model dosyası yalnızca SHA-256 ile kaydedildi. "
                "Tahminler yeniden üretilmedi. Sonuçlar sunulan veriye ve bölme etiketlerine dayanır. "
                "OECD uyumluluk onayı değildir.")


def render(report):
    esc = lambda x: html.escape(str(x))
    rows = "".join(f"<tr><th>{esc(f['title'])}</th><td>{esc(f['status'])}</td><td>{esc(f['detail'])}</td></tr>" for f in report["findings"])
    fmt = lambda x: "—" if x is None else f"{x:.4g}"
    scores = "".join(f"<tr><th>{esc(k)}</th><td>{v['n_scored']} / {v['n_total']}</td>" +
                     "".join(f"<td>{fmt(v[m])}</td>" for m in ("rmse","mae","r2"))+"</tr>" for k,v in report["metrics"].items())
    files = "".join(f"<li>{esc(v['name'])} <code>{esc(v['sha256'])}</code></li>" for v in report["inputs"].values())
    return f"""<!doctype html><html lang="tr"><meta charset="utf-8"><title>QSAR-Inspector denetimi</title>
<style>body{{max-width:1050px;margin:3em auto;padding:0 1em;font:16px/1.55 system-ui;color:#172e39}}h1,h2{{color:#075658}}
table{{border-collapse:collapse;width:100%}}th,td{{padding:.6em;text-align:left;border-bottom:1px solid #ccdada}}code{{overflow-wrap:anywhere}}</style>
<h1>QSAR-Inspector</h1><p>{esc(report['scope'])}</p><h2>Sunulan tahminlerin performansı</h2>
<table><tr><th>Küme</th><th>Puanlanan / toplam</th><th>RMSE</th><th>MAE</th><th>R²</th></tr>{scores}</table>
<p>Ölçüm veya tahmin eksikse kayıt metrikten çıkarılır. Çizgi tanımsız değeri gösterir.</p>
<h2>Denetim bulguları</h2><table><tr><th>Kontrol</th><th>Sonuç</th><th>Dayanak ve sınır</th></tr>{rows}</table>
<h2>Dosya kimlikleri</h2><ul>{files}</ul><p>Sürüm {esc(report['version'])} · RDKit {esc(report['rdkit'])}</p></html>"""


def save(data, model, metadata, output):
    dest = Path(output)
    # A new report directory prevents accidental replacement of inputs or past audits.
    report = audit(data, model, metadata)
    payload = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)
    page = render(report)
    dest.mkdir(parents=True, exist_ok=False)
    (dest/"audit.json").write_text(payload, encoding="utf-8")
    (dest/"report.html").write_text(page, encoding="utf-8")
    return dest/"report.html"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data")
    parser.add_argument("model")
    parser.add_argument("output", help="New report directory")
    parser.add_argument("--metadata")
    args = parser.parse_args()
    print(save(args.data, args.model, args.metadata, args.output))
