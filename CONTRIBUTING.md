# Contributing to DoQSh

DoQSh exists to check whether someone else's reported results can be reproduced from
what they distributed. That makes a reproducibility defect in our own work worse than
a missing feature: a reviewer who finds one stops reading.

Each rule below is here because it already went wrong. The incident is named so the
rule can be argued with rather than obeyed. If you think a rule is wrong, say so in
the pull request — but say so about the incident, not about the rule in the abstract.

---

## 1. One definition, one number

Every count, rate or bound that leaves this repository — in a report, a paper, a
README, a commit message — must come from one reproducible run through
`doqsh.definitions`, and must be quoted together with the definition that produced it.

- Never derive a count by arithmetic from other counts. Count it.
- Never put two numbers in the same sentence, table or ratio without
  `require_same_definition`.
- A number without its definition is not a number. `Counts.line()` prints both.

**Why.** On 2026-12-25 three figures in the OPERA melting-point audit disagreed between
our own documents: 44 vs 45 conflicting structures, 8590 vs "approximately 8592"
distinct structures, 8.32 vs 8.59 °C error floor. None was a computation bug. Each was
computed over a different pool of records, and the pool was never written down; one was
derived by subtraction instead of being counted. We were about to publish, against a
US federal agency, the same defect we were accusing it of.

`tests/test_definitions.py` encodes the case: the same records give 44 **or** 45
conflicting structures, and both answers are correct. The layer's job is to make that
visible instead of silent.

---

## 2. Nothing the package imports may live outside the package

Everything `doqsh` imports belongs under `src/doqsh/`. No top-level modules, no
`py-modules` in `pyproject.toml`, no imports that resolve differently depending on the
working directory.

**Why.** `audit_model.py` sat at the repository root and was imported by six modules
inside the package. Separately, an empty `doqsh/` directory containing only
`__pycache__` appeared at the root and shadowed `src/doqsh`. Four test files then
stopped being collected — not failing, *not collected*, which no one notices. Both were
the same fault: an import that resolves by accident of layout. `audit_model.py` now
lives at `src/doqsh/audit_model.py`.

If you add a module, add it inside the package and import it relatively.

---

## 3. The audit environment is part of the result

Do not install anything into an environment that runs the audit tests unless the
package needs it. If you must, rebuild the environment afterwards and re-run the full
suite before trusting any number from it.

**Why.** Installing PyTDC — to check an unrelated claim about another dataset — made
three subtests of `tests/cdk2_validation/test_cdk2_cases.py` fail. Those tests assert
`mismatched_rows == []`, i.e. that replayed predictions match the stored ones exactly.
`numpy`, `scikit-learn` and `scipy` were **identical before and after** (2.4.6 / 1.9.1 /
1.17.1); a fresh environment at those same versions passed. Something else the install
pulled in — most likely the BLAS or threading layer — changed floating-point summation
order.

This is also an open defect, not merely a process rule: our declared dependencies
(`numpy>=1.23`, `scikit-learn>=1.2`) do not capture what exact-match replay actually
depends on. Either the assertion needs a documented tolerance, or the report needs to
record the numerical environment it was produced in. The second fits what we tell
others to do.

---

## 4. A claim from a model, an agent or a search is a hypothesis

Anything produced by an LLM, a subagent, or a web search is a lead. It becomes usable
only when a human-readable primary source has been opened and the exact wording checked.
Quote the source location precisely enough that a reviewer can re-check it.

**Why.** In one session an assisting model produced four fabricated claims: a "%90 of
QSAR failures" statistic, an R² drop from 0.85 to 0.38, an 18% figure, and two verbatim
"quotations" from Therapeutics Data Commons documentation stating InChIKey
deduplication and a zero-leakage guarantee. The word "InChIKey" does not appear anywhere
in the TDC repository, and none of the three TDC documentation pages makes either claim.
Each fabrication was withdrawn when challenged — but only because it was challenged.

The same discipline applies to our own earlier notes. A memory note recorded that two
QMRFs stated deduplication; the primary documents show twelve of fourteen do.

---

## 5. Generated output is not source

Audit reports, figures, CSVs and HTML produced by running the tool belong outside the
repository or behind `.gitignore`. `outputs/` currently holds 200 tracked files and
7.5 MB of generated material; it is the single largest thing a visitor has to decode
before finding the tool. Do not add to it.

---

## Before you open a pull request

- [ ] `python -m pytest` passes in a **freshly created** environment, and you say in
      the PR how many tests ran. A drop in the collected count is a failure, not a
      detail: compare against the previous run.
- [ ] Every number in the PR description comes from a run you can point to.
- [ ] No new top-level module, and no import that depends on the working directory.
- [ ] Any claim taken from a model, agent or search is cited to a primary source.
- [ ] No generated output added to the tree.

## Scope decisions that are not yours to make alone

`pilot/`, `qsar_inspector/` and `outputs/` are tracked, and `qsar-inspector` is a
published console entry point. Removing any of them is a breaking change and a decision
for the project owners, not a tidy-up. Propose it; do not do it in passing.
