"""Compare random, scaffold and source-group cross-validation for QSAR regression."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error, r2_score
from sklearn.model_selection import GroupKFold, KFold

K = 5
METRICS = ("r2", "rmse", "rho", "r2_base")


def prepare(path, scol, ycol, gcol):
    # Preserve source IDs such as "001" and "NA". Only empty IDs are unknown.
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    required = [scol, ycol] + ([gcol] if gcol != "-" else [])
    missing = sorted(set(required) - set(df.columns))
    if missing:
        raise ValueError("Missing columns: " + ", ".join(missing))
    target = pd.to_numeric(df[ycol], errors="coerce").to_numpy(dtype=float)
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    X, keep, keys, scaffolds = [], [], [], []
    invalid_smiles = 0
    for i in np.flatnonzero(np.isfinite(target)):
        s = df[scol].iat[i].strip()
        mol = Chem.MolFromSmiles(s) if s else None
        if mol is None or mol.GetNumAtoms() == 0:
            invalid_smiles += 1
            continue
        X.append(generator.GetCountFingerprintAsNumPy(mol))
        keys.append(Chem.MolToSmiles(mol, isomericSmiles=True))
        scaffolds.append(MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "acyclic")
        keep.append(i)
    groups = df[gcol].iloc[keep].str.strip().to_numpy() if gcol != "-" else None
    counts = dict(n_input=len(df), n_invalid_target=int((~np.isfinite(target)).sum()),
                  n_invalid_smiles=invalid_smiles,
                  n_missing_group=int((groups == "").sum()) if groups is not None else None)
    return (np.asarray(X, dtype=np.float32), target[keep], np.asarray(keys),
            np.asarray(scaffolds), groups, counts)


def evaluate(X, y, keys, splits):
    pred, base = np.empty(len(y)), np.empty(len(y))
    shared_counts, seen_rows = [], 0
    for tr, te in splits:
        model = RandomForestRegressor(n_estimators=200, n_jobs=-1, random_state=0)
        model.fit(X[tr], y[tr])
        pred[te] = model.predict(X[te])
        base[te] = y[tr].mean()
        shared = set(keys[tr]) & set(keys[te])
        shared_counts.append(len(shared))
        seen_rows += sum(key in shared for key in keys[te])
    variable = np.ptp(y) > 0
    return dict(r2=r2_score(y, pred) if variable else np.nan,
                rmse=mean_squared_error(y, pred) ** 0.5,
                rho=spearmanr(y, pred)[0] if variable and np.ptp(pred) else np.nan,
                r2_base=r2_score(y, base) if variable else np.nan,
                seen_test_fraction=seen_rows / len(y),
                max_shared_molecules=max(shared_counts))


def main(path, scol, ycol, gcol, name, out):
    X, y, keys, scaffolds, groups, counts = prepare(path, scol, ycol, gcol)
    rows = []
    for scheme in ("random", "scaffold", "group"):
        idx = np.arange(len(y))
        if scheme == "group":
            idx = np.flatnonzero(groups != "") if groups is not None else idx[:0]
        labels = scaffolds[idx] if scheme == "scaffold" else (
            groups[idx] if scheme == "group" and groups is not None else None)
        row = dict(dataset=name, scheme=scheme, **dict.fromkeys(METRICS, np.nan),
                   n=len(idx), n_groups=len(set(groups[idx]) - {""}) if groups is not None else None,
                   n_scaffolds=len(set(scaffolds[idx])), **counts)
        if scheme == "group" and groups is None:
            reason = "no source column supplied"
        elif len(idx) < K:
            reason = f"requires {K} eligible rows (found {len(idx)})"
        elif labels is not None and len(set(labels)) < K:
            reason = f"requires {K} distinct groups (found {len(set(labels))})"
        else:
            reason = ""
        row.update(status="skipped" if reason else "ok", reason=reason,
                   seen_test_fraction=np.nan, max_shared_molecules=np.nan)
        if not reason:
            xsub, ysub, ksub = X[idx], y[idx], keys[idx]
            splits = ([KFold(K, shuffle=True, random_state=r).split(xsub) for r in range(3)]
                      if scheme == "random" else [GroupKFold(K).split(xsub, groups=labels)])
            runs = [evaluate(xsub, ysub, ksub, split) for split in splits]
            for field in (*METRICS, "seen_test_fraction"):
                row[field] = np.mean([run[field] for run in runs])
            row["max_shared_molecules"] = max(run["max_shared_molecules"] for run in runs)
        rows.append(row)
    result = pd.DataFrame(rows)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(out, index=False)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("csv", "smiles_col", "y_col", "group_col", "name", "out_csv"):
        parser.add_argument(arg)
    args = parser.parse_args()
    try:
        print(main(*vars(args).values()).round(3).to_string(index=False))
    except (ValueError, OSError) as exc:
        parser.exit(2, f"Input/output error: {exc}\n")
