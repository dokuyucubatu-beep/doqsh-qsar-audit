"""Side-by-side: DoQSh audit.json versus independent_validation.py output. Usage: python compare_tool_vs_independent.py CASES_DIR"""
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])
lines = ["| Vaka | Ölçüt | DoQSh | Bağımsız | Uyum |", "|---|---|---|---|---|"]


def row(case, name, tool, mine, tol=1e-3):
    if tool is None or mine is None:
        ok = "—"
    elif isinstance(tool, (int, float)) and isinstance(mine, (int, float)):
        ok = "evet" if abs(tool - mine) <= tol else "HAYIR"
    else:
        ok = "evet" if tool == mine else "HAYIR"
    fmt = lambda v: "—" if v is None else (f"{v:.4f}" if isinstance(v, float) else str(v))
    lines.append(f"| {case[:1]} | {name} | {fmt(tool)} | {fmt(mine)} | {ok} |")


for d in sorted(p for p in root.iterdir() if p.is_dir()):
    mine_path, tool_path = d / "bagimsiz_dogrulama.json", d / "rapor" / "audit.json"
    if not tool_path.exists():
        lines.append(f"| {d.name[:1]} | (araç raporu henüz yok) | — | — | — |")
        continue
    m, t = json.loads(mine_path.read_text(encoding="utf-8")), json.loads(tool_path.read_text(encoding="utf-8"))
    panel = t["classical_validation"]["panels"]
    csv_panel = next(v for k, v in panel.items() if k.startswith("test") and "CSV" in k)
    sc = t["scientific_checks"]["robustness"]
    c = d.name
    row(c, "Test RMSE (CSV tahminleri)", csv_panel["rmsep"], m["submitted_all"]["rmse"])
    row(c, "Test R² (test ortalamalı, Q²F2)", csv_panel["q2_f2"], m["submitted_all"]["r2_testmean"])
    row(c, "Q²F1", csv_panel["q2_f1"], m["submitted_all"]["q2_f1"])
    row(c, "Q²F3", csv_panel["q2_f3"], m["submitted_all"]["q2_f3"])
    row(c, "Lin CCC", csv_panel["ccc"], m["submitted_all"]["ccc"])
    row(c, "Eğitimle örtüşen test kaydı (yapı)", sum(bool(r["matching_train_rows"]) for r in t["records"] if r["split"] == "test"),
        m["overlap_n"], 0)
    row(c, "Model yeniden hesaplama, tolerans dışı kayıt", len(t["mismatched_rows"]), int(m["replay_max_abs_diff"] > 1e-6), 0)
    row(c, "Fit manifest durumu", t["fit_trace"]["status"], "leakage" if any(e["test_ids_in_fit"] for e in m["manifest"]) else "no_overlap_in_log")
    if sc.get("status") == "computed":
        row(c, "İskelet CV RMSE (eğitim)", sc["observed_rmse"], m["scaffold_cv_rmse"], 0.05)
        row(c, "Y-scrambling p (19 perm.)", sc["p_value"], m["scramble_p"], 1e-9)
    row(c, "Medyan en yakın komşu Tanimoto", t["structural_neighbors"]["median"], m["median_nn_tanimoto"], 0.02)
    row(c, "Aralık dışı test kaydı", len(t["scientific_checks"]["domain"]["outside_rows"]), m["outside_train_range"], 0)
    loo = t["classical_validation"]["loo"]
    row(c, "Q²LOO (yalnız araç)", loo.get("q2"), None)
    lines.append(f"| {c[:1]} | Aracın kendi bulgu başlıkları | " + "; ".join(f["title"] + " → " + f["status"] for f in t["findings"][:6]) + " | — | — |")
out = "\n".join(lines)
(root / "karsilastirma.md").write_text(out, encoding="utf-8")
sys.stdout.buffer.write((out + "\n").encode("utf-8"))
