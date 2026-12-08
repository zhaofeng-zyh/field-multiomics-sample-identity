# Changelog

## 0.1.1 — 2026-09-23

Input validation for `check` (found by an independent code review). In 0.1.0 a missing `--unit-col` column, a
genotyped sample absent from the metadata, or an empty claimed unit silently produced the verdict `OK`, and a missing
`per_sample_stats.txt` let identity calls proceed with call-rate `NA`. Now:

- the `--id-col` and `--unit-col` columns must exist, sample IDs must be non-empty and unique — otherwise `check` exits
  with an error;
- a genotyped sample with no claimed unit is classed `NOID` (not judged) and listed in a warning — never `OK`;
- `per_sample_stats.txt` is required; a sample without a call-rate is classed `LOWQC` — never judged;
- samples that fail QC (`LOWQC`) are excluded from clustering, from the vote that sets each unit's main cluster, from
  best-match candidates and from the reciprocity test, so a sample that cannot be judged cannot change another
  sample's verdict;
- `tests/test_check_validation.py` covers these cases (8 tests; 0.1.0 fails 7 of them).

On valid input the verdicts are unchanged: the synthetic demo gives byte-identical `per_sample_qc.tsv` and
`conflicts.tsv` under 0.1.0 and 0.1.1.

## 0.1.0 — 2026-07-25 (submission copy prepared 2026-09-23)

First release.

- Three-step workflow `panel` / `geno` / `check`; the `--denovo` mode needs no additional DNA data.
- **The primary criterion is cluster-level.** The first draft classified samples by their per-sample best match and,
  in the authors' own re-run, produced **cascading false positives**: when sample X is mislabelled, a correctly
  labelled sample Y from the same plant can be flagged too because its nearest neighbour is X.
  The criterion now finds each claimed unit's main cluster and calls a sample OK if it falls in that cluster.
  **This change was made after the re-run results were seen, so it is not counted towards that re-run's result**;
  its validity must be re-tested on independent data.
- Four fixed design choices: all samples share fixed REF/ALT; low-depth genotypes are set missing and **never merged as 0/0**;
  a call requires a minimum number of shared sites; the tool reports evidence and never edits data.
- Known boundary: only genetically distinct individuals can be separated (within a clonal garden the individual plant
  cannot be identified); in the study data 112 of 164 decidable samples (68%) have a best-versus-second margin below 0.01,
  so calls are cluster-level rather than unique nearest-neighbour assignments.
- Submission copy: comments, messages and `report.md` translated to English; decision logic unchanged (see `EQUIVALENCE.md`).
