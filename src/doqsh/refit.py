"""Cross-validate the submitted recipe separately when the saved model is not reproduced."""
import csv
from html import escape
from . import science, validation


def diagnose(rows, key_by_row, evaluation_keys, recipe, permutations, incomplete):
    result = dict(scope="recipe_only", reason_code="refit_mismatch", n_train_input=len(rows),
                  excluded_train_rows=[], n_train_used=0)
    if incomplete or not all(evaluation_keys):
        return dict(result, status="skipped", reason="Eğitim veya değerlendirme yapıları eksik. Kopyalar güvenle ayıklanamadı.")
    heldout=set(evaluation_keys)
    kept=[]
    for r in rows:
        if key_by_row[r[3]] in heldout:
            result["excluded_train_rows"].append(r[3])
        else:
            kept.append(r)
    result["n_train_used"]=len(kept)
    loo=validation.loo(None,kept,recipe,False,[key_by_row[r[3]] for r in kept])
    try:
        rob=science.robustness(None,kept,recipe,permutations)
    except (ValueError,TypeError,ArithmeticError) as exc:
        rob=dict(status="skipped",detail=str(exc))
    done=sum(v["status"]=="computed" for v in (loo,rob))
    result.update(status=("skipped","partial","computed")[done],loo=loo,robustness=rob)
    return result


def section(result):
    parts=["<h2>Eğitim tarifinin ayrı doğrulaması</h2>",
           "<p>Aşağıdaki sonuçlar yeniden eğitilen tarife aittir. Kayıtlı modelin Q²LOO veya Golbraikh–Tropsha kararına aktarılmaz.</p>"]
    if "reason" in result:
        return "".join(parts)+"<p>"+escape(result["reason"])+"</p>"
    parts.append(f"<p>{len(result['excluded_train_rows'])} eğitim satırı test veya dış küme ile aynı yapıya sahip olduğu için çıkarıldı. "
                 f"{result['n_train_used']} eğitim satırı kaldı. Değerlendirme hedefleri kullanılmadı. Ölçekleyici tarifte varsa her katta yeniden eğitildi.</p>")
    loo,rob=result["loo"],result["robustness"]
    if loo["status"]=="computed":
        parts.append(f"<p>Tarif Q²LOO = {loo['q2']:.5g}, RMSECV = {loo['rmsecv']:.5g}. "
                     "<a href='recipe_loo_predictions.csv'>Tarifin kat dışı tahminleri</a></p>")
    else:
        parts.append("<p>Tarif LOO çalıştırılamadı. "+escape(loo["reason"])+"</p>")
    if rob["status"]=="computed":
        parts.append(f"<p>Tarif için iskelet CV RMSE = {rob['observed_rmse']:.5g}, "
                     f"Y-karıştırma p = {rob['p_value']:.5g} ({rob['permutations']} permütasyon).</p>")
    else:
        parts.append("<p>Tarif için Y-karıştırma ve iskelet CV çalıştırılamadı. "+escape(rob["detail"])+"</p>")
    return "".join(parts)


def write_predictions(dest,result):
    loo=result.get("loo",{})
    if loo.get("status")=="computed":
        with (dest/"recipe_loo_predictions.csv").open("w",encoding="utf-8",newline="") as f:
            w=csv.writer(f)
            w.writerow(["input_row","recipe_loo_prediction"])
            w.writerows(zip(loo["rows"],loo["predictions"]))
