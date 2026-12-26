# AI usage log

This file records where and how AI tools were used in the DoQSh repository. Each entry
names a human who verified the result; responsibility rests with that person. Per-commit
detail is in the commit trailers.

**A note on trailers.** Two conventions appear in the history: 110 commits end with
`Co-Authored-By: Claude ...` and 18 with `Assisted-by: TOOL:MODEL`. Both mean the same
thing here. `Assisted-by:` is the convention `CONTRIBUTING.md` asks for going forward;
the `Co-Authored-By:` commits are not being rewritten, because rewriting published
history to tidy a trailer costs more than the inconsistency does.

## Entry template

| Date | Tool | Model / version | What for (files, commit or PR) | Verified by | How it was verified |
|---|---|---|---|---|---|
| YYYY-MM-DD | | | | | |

## Entries

| Date | Tool | Model / version | What for (files, commit or PR) | Verified by | How it was verified |
|---|---|---|---|---|---|
| 2026-12-05 | Claude Code | Sonnet 5.5 (also Opus 5.5 for early drafts) | Pull requests for the pip install fix, `src/` layout, CI, research notes; `docs/research/` | Galip Koray Şahin | Tests run before and after each change; wheel contents compared; spot checks noted in each pull request |
| 2026-12-05 – 2026-12-19 | Claude Code | Sonnet 5.5 (98 commits), Opus 5.5 (12 commits) | The bulk of the repository: feature branches, CI, documentation, example audits. 110 commits carry a Claude co-author trailer, 18 an `Assisted-by:` trailer | Galip Koray Şahin | Test suite run per pull request; results compared against `outputs/` baselines, some byte-for-byte with SHA-256 |
| 2026-12-19 | Claude Code | Sonnet 5.5 | Noise ceiling audit check, prototype (`13cdf1d`) | Galip Koray Şahin | Tests run; marked a prototype and kept additive |
| 2026-12-25 | Claude Code | Opus 5 | Audit of OPERA v2.9 and the CATMoS/CERAPP/CoMPARA consensus models: extraction scripts, record matching, group statistics, error floors; research notes | Galip Koray Şahin | Every reported figure recomputed from the primary SDF and QMRF files in a single run; SHA-256 digests of the source files recorded alongside the results. **Three figures were wrong and were corrected**: conflicting structures 45 to 44, conflicting records 99 to 97, distinct structures "about 8592" to 8590 (counted, not derived), error floor 8.59 to 8.32 C. The cause was an unstated record pool, which is why `doqsh.definitions` exists |
| 2026-12-25 | Claude Code | Opus 5 | `src/doqsh/definitions.py`, `tests/test_definitions.py`, `tests/test_repo_hygiene.py`, `CONTRIBUTING.md`, `.zenodo.json` (`4a8eee1`, `f30d695`, `3a9ef04`) | Galip Koray Şahin | 199 tests pass in a freshly created environment; the definitions layer reproduces all twelve OPERA melting-point figures checked by hand, for both record pools |
| 2026-12-25 | Gemini (API) | gemini-3.5-flash | Adversarial review of the conference abstract and of the project thesis | Galip Koray Şahin | Treated as hypotheses, not findings. **Four claims it produced were fabricated** - a "90% of QSAR failures" statistic, an R2 drop from 0.85 to 0.38, an 18% figure, and two verbatim "quotations" from Therapeutics Data Commons documentation. None survived a check against the primary source; each was withdrawn. Its substantive criticisms of the abstract were accepted and the abstract was rewritten |
| 2026-12-25 | LM Studio (local) | qwen3-30b-a3b | Attempt to extract curation statements from 14 QMRF PDFs | Galip Koray Şahin | Benchmarked against a keyword scan on the same documents: the scan returned 15-19 candidate sentences per document, the local model 0-3, with one HTTP 400. The attempt was abandoned and the keyword scan used instead |

## Scope of this log

It covers the repository. The conference abstract and the research notes were produced
the same way and the 2026-12-25 entries name them, but a submission carries its own
disclosure obligations: check what the venue requires, and state tool use in the methods
where a venue or journal asks for it.
