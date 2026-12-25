"""Prediction-table writer for run_all.py.

Lines end in LF on every platform (newline=""), so the SHA-256 that DoQSh records
for the table in audit.json matches the file as committed (.gitattributes
normalizes text files to LF).
"""
import csv
import math


def write_prediction_csv(path, rows, predictions):
    """Write smiles,split,y,y_pred; training rows and missing predictions stay blank."""
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["smiles", "split", "y", "y_pred"])
        for r, p in zip(rows, predictions, strict=True):
            blank = r["split"] == "train" or math.isnan(p)
            w.writerow([r["smiles"], r["split"], r["y"], "" if blank else repr(float(p))])
