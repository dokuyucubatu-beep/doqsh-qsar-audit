# OECD QSAR validation principles vs. current DoQSh checks

Decision informed: how far to extend the existing OECD summary in the report (owner's scientific decision).

## Sources and limits
- Principle and QMRF wording: JRC QMRF v1.2 (2008-05-26). The OECD Guidance Document 69 text was not accessible (HTTP 403). The current QMRF v2.1 (OECD, 2023) was not opened; section numbers below follow v1.2 and may differ.
- The code was read, not run. Rows marked "present" rest on what the code and docs show.
- Already in the code: the report contains a one-line-per-principle OECD summary (`doqsh/__init__.py`, `oecd_evidence`), and states it is not an OECD compliance approval.

## Mapping
| Principle | Aspect | Status | Where |
|---|---|---|---|
| 1 Defined endpoint | Endpoint/unit declared; unit check | Partial (two energy unit families, pIC50) | `audit_model.py`, `doqsh/__init__.py` |
| 1 | Protocol equivalence | Not machine-checkable | `docs/BILIMSEL-KILAVUZ.md` |
| 1 | Data quality / variability (3.7) | Not present | |
| 2 Unambiguous algorithm | Prediction replay from JSON models | Present (supported estimators only) | `doqsh/models.py` |
| 2 | Descriptors recomputed (RDKit, Morgan) | Present | `doqsh/models.py` |
| 2 | Descriptor selection / fit manifest | Partial (reported events only) | `doqsh/extra_checks.py` |
| 2 | Software version | Present (RDKit only) | `doqsh/models.py` |
| 2 | Unsupported model classes; descriptor/chemical ratio (4.7) | Not present | |
| 3 Applicability domain | Feature range, nearest-neighbor similarity | Partial (no threshold) | `doqsh/science.py`, `extra_checks.py` |
| 3 | Response range (5.1 f); graphical depiction (5.1 g) | Not present | |
| 4 Fit, robustness, predictivity | External metrics (RMSEP, CCC, Q2F1/F2/F3, Golbraikh-Tropsha) | Present | `doqsh/validation.py` |
| 4 | LOO; Y-scrambling | Present (needs a recipe) | `doqsh/validation.py`, `science.py` |
| 4 | Leave-many-out; bootstrap | Partial (scaffold folds; test-set RMSE interval) | `science.py`, `doqsh/__init__.py` |
| 4 | Training-set fit statistics (6.7) | Not present | |
| 4 | Test-set independence | Partial (SMILES, scaffold, source-id overlap) | `audit_model.py` |
| 5 Mechanistic interpretation | Free-text declaration; SHAP as description | Not machine-checkable | `science.py` |

Spot-checked by the contributor: the existing five-line OECD summary, and that metric panels are built for test/external splits only.
