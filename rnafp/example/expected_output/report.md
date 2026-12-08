# rnafp identity-check report

- samples **12**; fingerprint clusters **4**
- thresholds: concordance >= 0.88, shared sites >= 1000, call-rate >= 0.5

| class | samples | meaning |
|---|---|---|
| OK | 10 | in the same fingerprint cluster as most samples of its claimed unit |
| SWAP | 2 | in another cluster, which in turn has a sample in this unit's cluster (reciprocal; strongest evidence) |
| MISMATCH | 0 | in another cluster, not reciprocal |
| ORPHAN | 0 | no qualifying match |
| LOWQC | 0 | call-rate or shared sites insufficient; no call made |
| NOID | 0 | no claimed identity in the metadata; not judged |

## Claimed units spanning clusters (primary criterion)

Samples of one claimed unit should fall in one fingerprint cluster. Units spanning clusters need manual review.

| claimed unit | clusters (cluster: samples) |
|---|---|
| unit1 | cluster 1: 2, cluster 2: 1 |
| unit2 | cluster 1: 1, cluster 2: 2 |

## Samples for manual review

| sample | claimed unit | best match | unit of best match | concordance | margin | class |
|---|---|---|---|---|---|---|
| unit1_r3 | unit2 | unit1_r1 | unit1 | 0.9843 | 0.0020 | SWAP |
| unit2_r3 | unit1 | unit2_r2 | unit2 | 0.9840 | 0.0010 | SWAP |

> The tool reports evidence and classes only and **never edits data**. Any identity correction must be reviewed by a person and recorded in the frozen sample table.
