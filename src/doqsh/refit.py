"""Cross-validate the submitted recipe separately when the saved model is not reproduced."""
import csv
from html import escape
from . import science, validation


def diagnose(rows, key_by_row, evaluation_keys, recipe, permutations, incomplete, n_jobs=1):
    science.validate_n_jobs(n_jobs)
    result = dict(scope="recipe_only", reason_code="refit_mismatch", n_train_input=len(rows),
                  excluded_train_rows=[], n_train_used=0)
    if incomplete or not all(evaluation_keys):
        return dict(result, status="skipped", reason="Training or evaluation structures are missing. Duplicates could not be removed safely.")
    heldout=set(evaluation_keys)
    kept=[]
    for r in rows:
        if key_by_row[r[3]] in heldout:
            result["excluded_train_rows"].append(r[3])
        else:
            kept.append(r)
    result["n_train_used"]=len(kept)
    loo=validation.loo(None,kept,recipe,False,[key_by_row[r[3]] for r in kept],n_jobs=n_jobs)
    try:
        rob=science.robustness(None,kept,recipe,permutations,n_jobs=n_jobs)
    except (ValueError,TypeError,ArithmeticError)+science.WORKER_ERRORS as exc:
        rob=dict(status="skipped",detail=str(exc))
    done=sum(v["status"]=="computed" for v in (loo,rob))
    result.update(status=("skipped","partial","computed")[done],loo=loo,robustness=rob)
    return result


def section(result):
    parts=["<h2>Separate validation of the training recipe</h2>",
           "<p>The results below belong to the refit recipe. They are not carried over to the saved model's Q²LOO or Golbraikh–Tropsha decision.</p>"]
    if "reason" in result:
        return "".join(parts)+"<p>"+escape(result["reason"])+"</p>"
    parts.append(f"<p>{len(result['excluded_train_rows'])} training rows were removed because they share a structure with the test or external set. "
                 f"{result['n_train_used']} training rows remain. Evaluation targets were not used. If the recipe has a scaler, it was refit in each fold.</p>")
    loo,rob=result["loo"],result["robustness"]
    if loo["status"]=="computed":
        parts.append(f"<p>Recipe Q²LOO = {loo['q2']:.5g}, RMSECV = {loo['rmsecv']:.5g}. "
                     "<a href='recipe_loo_predictions.csv'>Out-of-fold predictions of the recipe</a></p>")
    else:
        parts.append("<p>Recipe LOO could not be run. "+escape(loo["reason"])+"</p>")
    if rob["status"]=="computed":
        parts.append(f"<p>Recipe scaffold CV RMSE = {rob['observed_rmse']:.5g}, "
                     f"Y-scrambling p = {rob['p_value']:.5g} ({rob['permutations']} permutations).</p>")
    else:
        parts.append("<p>Y-scrambling and scaffold CV could not be run for the recipe. "+escape(rob["detail"])+"</p>")
    return "".join(parts)


def write_predictions(dest,result):
    loo=result.get("loo",{})
    if loo.get("status")=="computed":
        with (dest/"recipe_loo_predictions.csv").open("w",encoding="utf-8-sig",newline="") as f:
            w=csv.writer(f)
            w.writerow(["input_row","recipe_loo_prediction"])
            w.writerows(zip(loo["rows"],loo["predictions"], strict=True))
