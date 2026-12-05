# Licensing, PyPI metadata and Zenodo

Decision informed: license choice (owner's decision), when the repository becomes public, how data files are handled. This is not legal advice.

## Options observed
| License | Notes | Seen in |
|---|---|---|
| MIT | Short, permissive | chemprop, DeepChem |
| BSD-3-Clause | Permissive, no-endorsement clause | RDKit, scikit-learn |
| Apache-2.0 | Permissive, explicit patent grant | (none of the four checked) |
| GPL-3.0 | Copyleft | (none of the four checked) |

Only four packages were checked, so "permissive is the norm in this field" is a weak generalization.

## Data under CC BY-NC
- Code and data can be licensed separately (e.g. code in `LICENSE`, data in `LICENSE-DATA` plus a notice file naming each data source). Alternatively, do not ship the data and provide a download script or DOI.
- Unresolved: whether files derived from NC data (model weights, learned parameters, ID mappings, summaries) stay under the NC terms. No reliable source found; the license office of the contributors' institution is the right place to ask.
- CC itself recommends not using CC licenses for software.

## PyPI
- PEP 639: `license = "<SPDX expression>"` and `license-files = [...]` in `pyproject.toml`; the old `License` field and `License ::` classifiers are deprecated.
- Anything inside the wheel is distributed to everyone via PyPI. Data files can be excluded from the wheel.

## Zenodo
- The GitHub integration needs a **public** repository. A private repository cannot be archived this way.
- A GitHub Release creates a Zenodo version DOI (plus a concept DOI for all versions).
- `.zenodo.json` takes precedence over `CITATION.cff` for archive metadata; sources disagree on how `CITATION.cff` is used. Keep both in sync.
- A published archive is permanent, so check data files before the first release.

## Not verified
Zenodo's GitHub integration help page (404 at the time) and the GNU GPL FAQ (429) could not be read; some Zenodo points come from search summaries.
