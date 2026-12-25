# Minting the first DOI — what is ready and what is not

Prepared 2026-12-25. Companion to `licensing-and-zenodo.md`, which holds the
background research. This file is the operational checklist.

A Zenodo DOI is what makes the project citable on a CV, in a poster, and in a paper.
The metadata files are now in the repository. The remaining steps require the owner's
accounts and three decisions that are not a maintainer's to make.

---

## DECIDE FIRST — author order

`CITATION.cff` and `.zenodo.json` currently list:

1. Dokuyucu, Batu
2. Şahin, Galip Koray

**This order has not been confirmed.** As of 2026-12-25 the position discussed between
the authors was that Galip Koray Şahin might take first authorship, but it was
explicitly not settled.

A DOI is permanent. Zenodo can publish a new version, but the published record stays
visible, so an author order corrected after the fact is corrected in public. Settle it
in writing between the authors before tagging, then edit **both** files — they must
agree, and `.zenodo.json` wins where they differ.

Nothing else on this list matters until this is answered.

## Also decide

- **Which version gets the first DOI.** The code is `0.3.0a10`, an alpha. An alpha can
  carry a DOI, but a release cut to match the conference submission reads better in a
  poster and on a CV than an alpha tag. If the poster is submitted in January, consider
  tagging `0.4.0` then rather than archiving the alpha now.
- **What goes in the archive.** A published Zenodo archive is permanent. `outputs/`
  currently holds 200 tracked files and 7.5 MB of generated material; it will be
  archived along with everything else unless it is removed first. Decide before, not
  after.

## Ready in the repository

- [x] Repository is public — required; Zenodo cannot archive a private repository.
- [x] `LICENSE` — MIT, "Copyright (c) 2026 Batu Dokuyucu and DoQSh contributors".
- [x] `CITATION.cff` — present; GitHub renders a "Cite this repository" button from it.
- [x] `.zenodo.json` — added 2026-12-25; controls the archive metadata.
- [x] `CONTRIBUTING.md` — states the rules a citing reader would expect to see.

## Still to do, in order

1. **Settle author order** (above) and edit `CITATION.cff` + `.zenodo.json` to match.
2. **Add ORCID iDs and affiliations.** Optional for Zenodo, but without them the record
   does not link to either author's profile, which removes most of the CV value. Add to
   both files, e.g. in `.zenodo.json`:
   `{"name": "...", "orcid": "0000-0000-0000-0000", "affiliation": "..."}`.
   Do not guess an ORCID; each author supplies their own.
3. **Fill the GitHub repository description.** It is currently empty. It is the first
   line a visitor and most indexers see.
4. **Set `date-released` in `CITATION.cff`** to the actual tag day. It currently reads
   `2026-12-06` and is marked in the file as a placeholder.
5. **Connect Zenodo to GitHub.** Owner's action, on the owner's Zenodo account:
   sign in at zenodo.org with GitHub, authorise it, then switch this repository on in
   the GitHub settings list. This must be done *before* the release — Zenodo only
   archives releases created after the switch is on.
6. **Create the GitHub release.** Tag, title, and notes naming what changed. Zenodo then
   mints a version DOI plus a concept DOI that always resolves to the newest version.
   **Cite the concept DOI** in the poster and the paper, not the version DOI.
7. **Put the DOI badge in `README.md`** and the DOI itself in `CITATION.cff` under
   `doi:` and `identifiers:`.

## Note on the Zenodo steps

The Zenodo integration help page could not be read when `licensing-and-zenodo.md` was
written (it returned 404), so steps 5 and 6 come from secondary sources. Check the
current Zenodo documentation when you do it; the order "authorise, switch on, then
release" is the part that is easy to get wrong and silently produces no DOI.
