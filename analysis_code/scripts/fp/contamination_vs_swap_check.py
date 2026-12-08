#!/usr/bin/env python3
"""Cluster membership of the two flagged libraries (bcftools gtcheck --use GT output, 5,985-site panel).
Reports discordance of BL3 and KL9 to their registered tree-mates and to the libraries of the cluster each falls
into, a same-plant reference range, and two structural checks: (i) whether the partner is reciprocal (KL7, registered
to the tree whose cluster KL9 joins, falls into the cluster of KL9's registered tree) and (ii) whether BL3's
reassignment is one-directional (BL3's registered tree-mates stay distant from the cluster BL3 joins).
Scope: the check shows that each flagged library carries the dominant genotype of another registered tree. Genotypes
are discrete calls and no allele-balance or mixture model is fitted, so this check cannot exclude contamination of a
library by a minority of a second plant's material; it must not be cited as excluding contamination.
Usage: contamination_vs_swap_check.py <gtcheck.txt>   (prints values; exits non-zero if the stated pattern fails)"""
import sys
d = {}
for l in open(sys.argv[1]):
    if not l.startswith("DCv2\t"): continue
    c = l.rstrip("\n").split("\t"); n, m = float(c[5]), float(c[6])
    d[(c[1], c[2])] = d[(c[2], c[1])] = 1 - m / n
def disc(s, xs): return [round(d[(s, x)], 3) for x in xs]
res = {
 "BL3_registered": disc("BL3", ["BL1", "BL2"]), "BL3_newcluster": disc("BL3", ["BL4", "BL5", "BL6"]),
 "KL9_registered": disc("KL9", ["KL4", "KL14"]), "KL9_newcluster": disc("KL9", ["KL2", "KL12"]),
 "sameplant_ref":  disc("BL7", ["BL8", "BL9"]) + disc("KL3", ["KL8", "KL13"]),
 "KL7_to_KL9_registered_tree": disc("KL7", ["KL4", "KL14"]), "KL7_to_own_registered_mates": disc("KL7", ["KL2", "KL12"]),
 "BL3_mates_to_BL3_newcluster": disc("BL1", ["BL4", "BL5", "BL6"]) + disc("BL2", ["BL4", "BL5", "BL6"]),
}
for k, v in res.items(): print(f"{k}\t{v}")
ok = (min(res["BL3_registered"]) > 0.2 and max(res["BL3_newcluster"]) < 0.03 and
      min(res["KL9_registered"]) > 0.2 and max(res["KL9_newcluster"]) < 0.03)
recip_kl7 = max(res["KL7_to_KL9_registered_tree"]) < 0.03 and min(res["KL7_to_own_registered_mates"]) > 0.2
oneway_bl3 = min(res["BL3_mates_to_BL3_newcluster"]) > 0.2
print(f"KL7_KL9_RECIPROCAL\t{recip_kl7}"); print(f"BL3_ONE_DIRECTIONAL\t{oneway_bl3}")
ok = ok and recip_kl7 and oneway_bl3
print("PATTERN_OK" if ok else "PATTERN_FAIL"); sys.exit(0 if ok else 1)
