"""Additive flagging of records that become identical only after salt stripping and tautomer canonicalization.

Records stay separate everywhere else in the audit. Nothing is removed, merged or averaged here;
matches are listed with record IDs, values and spread so a person can decide.
"""
from html import escape

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from . import audit_evidence
from .chem_utils import parse_smiles, suppress_rdkit_logs

# Per-molecule caps on tautomer enumeration (RDKit defaults are 1000 / 1000). When a cap is reached the
# canonical tautomer is the best of the tautomers found so far, which can differ between molecules that
# are really the same compound; such records are counted in `tautomer_cap_reached`.
MAX_TAUTOMERS = 200
MAX_TRANSFORMS = 500

NOTE = ("Match after standardization only: the records have different canonical isomeric SMILES (so they are not "
        "exact matches and are not merged anywhere else in the audit) but become identical after keeping the largest "
        "fragment (salt and solvent stripping, LargestFragmentChooser), neutralizing charges (Uncharger) and picking "
        "RDKit's canonical tautomer (TautomerEnumerator.Canonicalize), with isomeric SMILES of the result as the key. "
        "Records are only flagged: none is deleted, merged or averaged, and measurements are not combined. "
        "Largest fragment is chosen by RDKit's default rules, which can pick the wrong component for unusual "
        "mixtures; canonical tautomers are an RDKit heuristic, and tautomer enumeration is run with stereo marks "
        "kept, so records differing only in tetrahedral or double-bond configuration keep separate keys and are not "
        "flagged as matches; records that "
        "fail standardization are skipped and counted. A large spread may come from different salt forms, assays "
        "or conditions rather than an error. Cost: one standardization per distinct structure, each bounded by "
        f"{MAX_TAUTOMERS} tautomers and {MAX_TRANSFORMS} transforms; tautomer canonicalization is the slow step on large sets.")


def _enumerator():
    e = rdMolStandardize.TautomerEnumerator()
    e.SetMaxTautomers(MAX_TAUTOMERS)
    e.SetMaxTransforms(MAX_TRANSFORMS)
    # RDKit strips tetrahedral and double-bond stereo during enumeration by
    # default, so enantiomers and E/Z isomers would reach PickCanonical as the
    # same molecule and be reported as one compound measured twice. Keep the
    # marks: a stereocentre that tautomerization genuinely destroys is dropped
    # by the transform itself, which is the behaviour we want.
    e.SetRemoveSp3Stereo(False)
    e.SetRemoveBondStereo(False)
    return e


def standardize_key(smiles, chooser, uncharger, enumerator):
    """Return (standardized isomeric SMILES, cap_reached). Raises on failure."""
    with suppress_rdkit_logs():
        m = parse_smiles(smiles)
        if m is None:
            raise ValueError("unreadable")
        m = chooser.choose(m)
        m = uncharger.uncharge(m)
        res = enumerator.Enumerate(m)
        capped = res.status != rdMolStandardize.TautomerEnumeratorStatus.Completed
        m = enumerator.PickCanonical(res)
        out = Chem.MolToSmiles(m)
    if not out:
        raise ValueError("empty result")
    return out, capped


def standardized_matches(records, keyed_rows, point, tol=audit_evidence.REPLICATE_TOL_DEFAULT):
    """Group records that share a standardized key but not an original canonical key.

    keyed_rows: (row, split, canonical isomeric key or None) for every record (same as the replicate check).
    """
    chooser, uncharger, enumerator = rdMolStandardize.LargestFragmentChooser(), rdMolStandardize.Uncharger(), _enumerator()
    cache, failed, capped, changed = {}, [], [], 0
    std_rows = []
    unreadable = sum(1 for _, _, k in keyed_rows if k is None)
    with suppress_rdkit_logs():
        for row, split, key in keyed_rows:
            if key is None:
                std_rows.append((row, split, None))
                continue
            if key not in cache:
                try:
                    cache[key] = standardize_key(key, chooser, uncharger, enumerator)
                except Exception:  # RDKit raises several exception types; one bad record must not stop the audit
                    cache[key] = (None, False)
            std, cap = cache[key]
            if std is None:
                failed.append(dict(row=row, split=split))
            if cap:
                capped.append(dict(row=row, split=split))
            if std is not None and std != key:
                changed += 1
            std_rows.append((row, split, std))
    orig = {row: key for row, _, key in keyed_rows}
    ids = any((r.get("record_id") or "").strip() for r in records)
    by_key = audit_evidence._members(std_rows, records, point, ids)
    groups = []
    for std, members in by_key.items():
        originals = {orig[m["row"]] for m in members}
        if len(members) < 2 or len(originals) < 2:
            continue
        g = audit_evidence._group(std, members, tol)
        g["standardized_key"] = g.pop("key")
        g["scope"] = "cross_set" if len(g["splits"]) > 1 else "within_set"
        g["match_after_standardization_only"] = True
        g["members"] = [dict(row=m["row"], split=m["split"], record_id=m["record_id"], original_key=orig[m["row"]],
                             changed_by_standardization=orig[m["row"]] != std) for m in members]
        groups.append(g)
    groups.sort(key=lambda g: g["rows"][0])
    measured = [g for g in groups if g["spread"] is not None]
    per_split = {}
    for g in groups:
        for s in g["splits"]:
            per_split[s] = per_split.get(s, 0)+1
    return dict(status="computed", note=NOTE, tolerance=float(tol),
                settings=dict(largest_fragment=True, uncharge=True, canonical_tautomer=True,
                              max_tautomers=MAX_TAUTOMERS, max_transforms=MAX_TRANSFORMS),
                n_records=len(keyed_rows), n_unreadable_structures=unreadable,
                n_standardization_failed=len(failed), standardization_failed=failed,
                n_changed_by_standardization=changed,
                n_tautomer_cap_reached=len(capped), tautomer_cap_reached=capped,
                n_groups=len(groups), n_groups_within_set=sum(g["scope"] == "within_set" for g in groups),
                n_groups_cross_set=sum(g["scope"] == "cross_set" for g in groups),
                n_groups_compared=len(measured), n_exceeding_tolerance=sum(g["exceeds_tolerance"] for g in measured),
                groups_by_split=per_split, groups=groups)


def standardized_section(r):
    out = ["<h2>Matches after standardization only</h2>",
           f"<p>{r['n_groups']} group(s): {r['n_groups_cross_set']} across sets, {r['n_groups_within_set']} within one set. "
           f"{r['n_groups_compared']} with at least two point values, {r['n_exceeding_tolerance']} above the spread tolerance "
           f"{r['tolerance']:g}. Skipped: unreadable {r['n_unreadable_structures']}, standardization failed "
           f"{r['n_standardization_failed']}; tautomer cap reached for {r['n_tautomer_cap_reached']} record(s).</p>"]
    if r["groups"]:
        out.append("<details><summary>Groups</summary><ul>")
        for g in r["groups"]:
            ids = f" ({', '.join(map(str, g['record_ids']))})" if g["record_ids"] else ""
            spread = "n/a" if g["spread"] is None else f"{g['spread']:.4g}"
            out.append(f"<li>{escape(g['scope'])} · rows {', '.join(map(str, g['rows']))}{escape(ids)} · "
                       f"splits {escape(', '.join(g['splits']))} · values {escape(str(g['values']))} · spread {spread}</li>")
        out.append("</ul></details>")
    out.append("<p>"+escape(NOTE)+"</p>")
    return "".join(out)
