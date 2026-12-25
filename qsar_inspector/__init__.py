"""One-call regression audit for notebooks and command-line use."""
import argparse
import csv
import json
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from sklearn.base import clone
from sklearn.model_selection import GroupKFold
from rdkit import Chem
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

from doqsh.audit_model import audit, render
from doqsh.rows import is_masked

__version__ = "0.2.0"


def _refit(report, data, estimator, permutations):
    """Accept a cloneable, complete sklearn pipeline consuming raw SMILES."""
    with Path(data).open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    # Three row conventions the audit path applies and this one did not.
    # doqsh.rows.is_masked: w = 0 keeps the row out of fitting, and this entry
    # point read only the split. A blank y is an absent measurement, not a
    # number, and float("") raised here on a file the audit accepts. A relation
    # other than "=" is a bound, not a point measurement, and fitting it as an
    # exact value fed the refit RMSE and the permutation p-value a number the
    # source never reported.
    train, masked, unusable = [], 0, 0
    for i, row in enumerate(rows, start=2):
        if row["split"].strip().lower() != "train":
            continue
        if is_masked(row, i):
            masked += 1
            continue
        point = (row.get("relation") or "=").strip() == "="
        text = (row.get("y") or "").strip()
        if not point or not text:
            unusable += 1
            continue
        train.append(row)
    smiles = np.array([r["smiles"].strip() for r in train])
    y = np.array([float(r["y"]) for r in train])
    mols = [Chem.MolFromSmiles(s) for s in smiles]
    if not np.isfinite(y).all() or any(m is None or not m.GetNumAtoms() for m in mols):
        raise ValueError("Refitting requires all training structures and targets to be valid.")
    groups = [MurckoScaffoldSmiles(mol=m) or "acyclic" for m in mols]
    k = min(5, len(set(groups)))
    result = report["findings"]
    if k < 2 or np.ptp(y) == 0:
        result.append(dict(title="Scaffold validation and Y-randomization", status="Not computed",
                           detail="At least two scaffold groups and a non-constant training target are required."))
        return
    folds = list(GroupKFold(k).split(smiles, y, groups))
    def score(target):
        pred = np.empty(len(y))
        for tr, te in folds:
            pipe = clone(estimator).fit(smiles[tr], target[tr])
            vals = np.asarray(pipe.predict(smiles[te]), dtype=float)
            if vals.shape != (len(te),) or not np.isfinite(vals).all():
                raise ValueError("The model must return one finite prediction per record.")
            pred[te] = vals
        return float(np.sqrt(np.mean((target-pred)**2)))
    observed = score(y)
    rng = np.random.default_rng(42)
    null = [score(rng.permutation(y)) for _ in range(permutations)]
    p = (1 + sum(v <= observed for v in null))/(1 + permutations)
    report["refit"] = dict(folds=k, seed=42, rmse=observed, shuffled_rmse=null, permutation_p=p,
                           n_train_used=len(y), masked_excluded=masked,
                           not_a_point_measurement=unusable)
    result.append(dict(title="Revalidation with the supplied training pipeline", status="Computed",
                       detail=f"{k} scaffold folds, out-of-fold RMSE on training data {observed:.4g}. "
                       + (f"{len(y)} training rows were used; {masked} were left out by w = 0. " if masked else "")
                       + (f"{unusable} rows carry no point measurement and were left out. " if unusable else "")
                       + f"{permutations} target permutations, one-sided empirical p={p:.4g}. "
                       "Whether rows are exchangeable under permutation and whether the pipeline matches the saved model must be reviewed separately."))


def inspect_model(data, model, *, metadata=None, output=None, estimator=None, permutations=199):
    """Write HTML and JSON and return the HTML path. Never deserialize a model file.

    estimator optionally supplies a cloneable regressor accepting 1-D SMILES strings.
    Its preprocessing must be inside the pipeline. Seed stochastic estimators.
    """
    if estimator is not None and (not isinstance(permutations, int) or permutations < 1):
        raise ValueError("permutations must be a positive integer.")
    # Refuse an existing folder before any work, not after the refit: the refit
    # fits the pipeline once per fold per permutation, so this cost the user
    # every one of those fits before telling them the folder was taken. The
    # audit path already checks it first; this is the same order.
    dest = Path(output) if output else Path.cwd()/datetime.now().strftime("qsar-audit-%Y%m%d-%H%M%S-%f")
    if dest.exists():
        raise FileExistsError(f"Output directory already exists: {dest}. Choose a new folder name.")
    report = audit(data, model, metadata)
    report["version"] = __version__
    if estimator is not None:
        _refit(report, data, estimator, permutations)
    payload = json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False)
    page = render(report)
    dest.mkdir(parents=True, exist_ok=False)
    (dest/"audit.json").write_text(payload, encoding="utf-8")
    html_path = dest/"report.html"
    html_path.write_text(page, encoding="utf-8")
    return html_path


def demo(output=None):
    """Run a fully synthetic example supplied with the wheel."""
    base = Path(__file__).parent/"examples"
    return inspect_model(base/"demo.csv", base/"demo_model.json", metadata=base/"demo_card.json", output=output)


def cli():
    parser = argparse.ArgumentParser(prog="qsar-inspector")
    sub = parser.add_subparsers(dest="action", required=True)
    d = sub.add_parser("demo")
    d.add_argument("--output")
    a = sub.add_parser("audit")
    a.add_argument("data")
    a.add_argument("model")
    a.add_argument("--metadata")
    a.add_argument("--output")
    args = parser.parse_args()
    path = demo(args.output) if args.action == "demo" else inspect_model(
        args.data, args.model, metadata=args.metadata, output=args.output)
    print(path.resolve())
