# The nonlinear normal branch at negative and zero net phonon strength

Compare the negative and zero net strength branches in a dynamically screened fast-phonon family.

**Preprint, sole author: Davis Rens.**

[Replay instructions and reference digests](REPLAY.md)


Davis Rens, SuperMatics (acquired 2026) ([ORCID](https://orcid.org/0000-0001-5839-5197), [davrens101](https://github.com/davrens101)).

- [Technical report PDF](paper/dynamically-screened-nonlinear-gap.pdf) · DOI [10.5281/zenodo.24694295](https://doi.org/10.5281/zenodo.24694295)
- Software supplement DOI [10.5281/zenodo.24694297](https://doi.org/10.5281/zenodo.24694297)
- Related preprints: [A spectral limit for a dynamically screened pairing onset](https://doi.org/10.5281/zenodo.24694259) and [Unbounded Linear Onset Escape in a Dynamically Screened Full-Band Eliashberg Model with Fast Phonon Modes](https://doi.org/10.5281/zenodo.24694271).

For a mathematical fast-mode family with full dynamic screening, negative net phonon strength excludes any admissible bounded normal-state fixed point above an explicit O(j³) threshold. Zero net strength gives a two-sided j⁴ linearized-onset scale for sufficiently large j. Neither result claims a measured transition or a material prediction.

| Evidence | Scope |
|---|---|
| [`negative/PROOF.md`](negative/PROOF.md), [`negative/RESULT.md`](negative/RESULT.md), [`negative/NOTES.md`](negative/NOTES.md) | Analytic exclusion; separately, negative-strength finite-grid Ritz samples are numerical and do not certify a crossing or its absence. |
| [`zero/PROOF-R2.md`](zero/PROOF-R2.md), [`zero/RESULT-R2.md`](zero/RESULT-R2.md) | Analytic tails and an outward-rounded finite certificate establish the R2 zero-strength result. The separate finite-j matrix calculation is corroborative only. |
| [`dependency/main-R2.tex`](dependency/main-R2.tex) | Line-stable mathematical reference for the two proofs. Bibliographic authority is the full-band preprint cited above. |
| [`REPLAY.md`](REPLAY.md) | Commands, exit codes and the R2 proof, replay and receipt digests. |

This work was supported by SuperMatics Inc., which employed the author at the time and provided computing resources; no external grant was received.

AI agents generated the proofs, code and drafts under D. Rens' direction, and separate AI agents carried out the independent reviews.

This preprint has not been peer reviewed. The code is Apache-2.0; the report is CC BY 4.0.

AI agents drafted code, proofs and manuscripts under my review; disclosed in each paper.
