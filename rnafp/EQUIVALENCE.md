# Equivalence of this submission copy with the authors' working version

## 0.1.1 (2026-09-23)

The same input-validation change (see CHANGELOG) was applied to both versions by one patch script, which inserts
identical logic and differs only in the language of the error and warning messages. Tests, both versions:
`tests/test_check_validation.py` 8/8 pass on each; 0.1.0 fails 7 of 8. On the synthetic demo both 0.1.1 versions give

| output | working version sha256 | this copy sha256 |
|---|---|---|
| `per_sample_qc.tsv` | `50087ec1cb0f9b907f96bb2c16f9091b488a942c950d1632eb6ecfe38f9c41bb` | `50087ec1cb0f9b907f96bb2c16f9091b488a942c950d1632eb6ecfe38f9c41bb` |
| `conflicts.tsv` | `629c9131a19ab0064c5420055bfa07ac78215f810f43c723eae25e4a34627143` | `629c9131a19ab0064c5420055bfa07ac78215f810f43c723eae25e4a34627143` |

— identical to each other and to the 0.1.0 outputs below, so validation did not change any verdict on valid input.
Scope: this is one synthetic example plus seven unit tests; it does not prove equivalence of every code path.

## 0.1.0

The authors' working version of rnafp has Chinese comments, messages and report text. This copy translates only those
(comments, `--help` strings, error/log messages, and the text written to `report.md`); no executable logic was changed.
The translation was applied as exact string substitutions, each asserted to match once, followed by a check that no CJK
character remains.

Test (2026-09-23): both versions were run on the same synthetic demo (`example/make_synthetic_demo.R`, fixed construction).

| output | working version sha256 | this copy sha256 |
|---|---|---|
| `demo_synth/conflicts.tsv` | `629c9131a19ab0064c5420055bfa07ac78215f810f43c723eae25e4a34627143` | `629c9131a19ab0064c5420055bfa07ac78215f810f43c723eae25e4a34627143` |
| `demo_synth/per_sample_qc.tsv` | `50087ec1cb0f9b907f96bb2c16f9091b488a942c950d1632eb6ecfe38f9c41bb` | `50087ec1cb0f9b907f96bb2c16f9091b488a942c950d1632eb6ecfe38f9c41bb` |

Both tabular outputs are byte-identical; only `report.md` differs (language). Result on the demo: the two planted samples
(`unit1_r3`, `unit2_r3`) are called `SWAP`, the other ten `OK`.
Syntax checks: `bash -n bin/rnafp`, Python compile of `bin/rnafp_check.py`, R parse of `example/make_synthetic_demo.R` — all pass.
