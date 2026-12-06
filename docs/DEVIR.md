# Developer handoff note

## First session

1. Clone the repository and run `python -m pip install -e .` from the root in a separate virtual environment. Open the example with `doqsh demo --output first-report`.
2. Read the results in the [multi-model report](../outputs/DoQSh-cok-modelli/rapor.md) (in Turkish). Use the [score table](../outputs/DoQSh-cok-modelli/sonuclar/vaka-puanlari.csv) to confirm known gaps. NA means no decision could be taken from that call.
3. Before a change, run the tests in the repository root and the separate pilot tests. Then run your own trial in a new output folder. Keep the archived reports as the baseline for comparison.

## First three tasks and acceptance criteria

| Priority | Task | Done when |
|---|---|---|
| 1 | Integrate within-set duplicates into the main report | Scan the training, test and external sets separately. Show the IDs of both rows, both measurements and the difference. Do not delete records. The three positive and three negative tasks caught by the [trial script](../outputs/DoQSh-cok-modelli/ek_kontrol.py) must pass, plus extra tests that shuffle the input row order. |
| 2 | Allow direct input from a published table into the audit | Measurement–prediction pairs must be scorable without a model file. A fixed equation with named descriptors and coefficients must also be runnable. Give a clear error if a feature name or unit is missing. Report both paths separately from replay from SMILES. |
| 3 | Compare the claim in a paper with the computed value | Metric, definition, set, sample size, tolerance and source table must be stored together. The difference must show in the PI3Kγ RMSEP and PIM-1 MSE examples. No false alarm may be raised for the PIM-1 training MSE example. |

The existing prototype for the first task **is not a feature of the main package**. For the second task, the current basic table audit is in `audit_model.py`. For the third task, the threshold in the competitor comparison script is only for the controlled experiment. Do not carry it over as a universal tolerance.

## Last known comparison

DoQSh 0.3.0a9 found the six error tasks it gave a decision on. It had no ready decision on the three within-set duplicate tasks. ProQSAR 0.0.9 found nine, with extra standardization and row-matching code. Neither tool raised false alarms on its scored negatives. puqsar was run on the interval-building task. These small datasets, partly seen during development, do not provide a general product ranking.

## Using the archive

- The comparison scripts load a pinned wheel from `outputs/` so that version changes do not affect them. The wheels are no longer committed (permanent archive); rebuild them as described in the README section on historical records. A fix in the source code does not automatically show up in a report run with the old wheel. After the development tests pass, use a separate version and results folder.
- The [PI3Kγ experiment folder](../outputs/PI3Kg-Sadeghi-2022/) keeps the first numeric audit, the model variant on the training set and the test of competitors on the same equation separate.
- The [multi-model protocol](../outputs/DoQSh-cok-modelli/protokol.md), [expected answers](../outputs/DoQSh-cok-modelli/sonuclar/beklenen.json) and [tool decisions](../outputs/DoQSh-cok-modelli/sonuclar/arac-kararlari.json) are stored together. Record the rules before tuning a new audit against the expected answer.
- Past alpha wheels are for repeating experiments. New development should start from **the source code in the repository root**.
- There is no PyPI release yet (planned). The source code is MIT-licensed (see `LICENSE`).
