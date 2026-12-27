"""Describe recorded stereo differences and check what the submitted model sees."""
import csv
from collections import Counter
from functools import lru_cache

import numpy as np
from rdkit import Chem

from .chem_utils import parse_smiles


def _profile(mol):
    elements = list(Chem.FindPotentialStereo(mol))
    if mol.GetStereoGroups() or not elements:
        return "unresolved"
    if any(e.specified != Chem.StereoSpecified.Specified for e in elements):
        return "incomplete"
    kinds = [e.type for e in elements]
    if kinds == [Chem.StereoType.Atom_Tetrahedral]:
        return "tetrahedral"
    if kinds == [Chem.StereoType.Bond_Double]:
        return "double_bond"
    if all(k in (Chem.StereoType.Atom_Tetrahedral, Chem.StereoType.Bond_Double) for k in kinds):
        return "multiple"
    return "unresolved"


def analyze(report, smiles, *, model=None, predictions=None, atol=1e-6):
    """smiles and replayed predictions follow original CSV order, with header at 1."""
    @lru_cache(maxsize=512)
    def inspect(s):
        mol = parse_smiles(s)
        if mol is None:
            return "unresolved", None, None
        profile = _profile(mol)
        if model is None:
            return profile, None, None
        x, error = model.featurizer(mol)
        if error:
            return profile, None, None
        pred = float(model.predict(x[None, :])[0])
        return profile, x, pred if np.isfinite(pred) else None

    pairs = []
    for match in report["stereo_overlap"]:
        row = match["row"]
        # External records may also pair with test rows; test_row names those partners.
        partners = [(i, "train") for i in match["train_rows"]] + [(i, "test") for i in match.get("test_rows", [])]
        for other, other_split in partners:
            a, x, p = inspect(smiles[row-2])
            b, z, q = inspect(smiles[other-2])
            if "unresolved" in (a,b):
                kind = "unresolved"
            elif "incomplete" in (a,b):
                kind = "incomplete"
            else:
                kind = a if a == b else "unresolved"
            if predictions is not None:
                p, q = predictions[row-2], predictions[other-2]
            delta = abs(p-q) if p is not None and q is not None else None
            pairs.append(dict(row=row, train_row=other if other_split == "train" else None,
                              split=match["split"], stereo_class=kind,
                              same_features=bool(np.array_equal(x,z)) if x is not None and z is not None else None,
                              max_abs_feature_delta=float(np.max(np.abs(x-z))) if x is not None and z is not None else None,
                              prediction_delta=delta, within_atol=delta <= atol if delta is not None else None,
                              test_row=other if other_split == "test" else None))
    classes = dict(Counter(p["stereo_class"] for p in pairs))
    measured = [p for p in pairs if p["within_atol"] is not None]
    features = [p for p in pairs if p["same_features"] is not None]
    report["stereo_sensitivity"] = dict(pairs=pairs, classes=classes, n_pairs=len(pairs),
        feature_pairs=len(features), same_features=sum(p["same_features"] for p in features),
        predicted_pairs=len(measured), equal_within_atol=sum(p["within_atol"] for p in measured), atol=atol)
    if not pairs:
        return
    names = dict(tetrahedral="single tetrahedral centre", double_bond="single double bond",
                 multiple="more than one defined element", incomplete="stereochemistry incomplete",
                 unresolved="could not be classified")
    detail = ", ".join(f"{names[k]} ({n})" for k,n in classes.items()) + ". "
    if features:
        detail += f"Model inputs are identical in {sum(p['same_features'] for p in features)} of {len(features)} pairs. "
    if measured:
        detail += (f"In {sum(p['within_atol'] for p in measured)} of {len(measured)} pairs the recomputed "
                   f"prediction difference is within the {atol:g} tolerance. ")
    else:
        detail += "The model's prediction sensitivity was not measured. "
    report["findings"].append(dict(title="Stereochemistry and model sensitivity in matched pairs",
        status="Pairs reviewed", detail=detail+"A missing stereo label does not prove a specific isomer."))


def write_pairs(dest, report):
    pairs = report["stereo_sensitivity"]["pairs"]
    if pairs:
        with (dest/"stereo_pairs.csv").open("w", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(pairs[0]))
            writer.writeheader()
            writer.writerows(pairs)
