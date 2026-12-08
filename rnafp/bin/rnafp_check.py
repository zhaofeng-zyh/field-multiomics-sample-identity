#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rnafp check -- concordance -> identity check -> conflict report

Input: rnafp geno outputs (gtcheck.txt / per_sample_stats.txt) + a metadata table of claimed identities
Output: per_sample_qc.tsv, conflicts.tsv, report.md

Decision logic (all tunable; defaults in --help):
  1. Only pairs sharing >= --min-sites sites enter the decision -- prevents spurious best matches that are "100% concordant" on a handful of sites
  2. concordance = matching genotypes / comparable sites
  3. connected-component clustering at --cluster-th gives "fingerprint clusters" = one individual / one clone
  4. THE PRIMARY CRITERION IS CLUSTER-LEVEL, NOT PER-SAMPLE BEST MATCH. An internal re-run (2026-07-25) found that if
     sample X is mislabelled, a correctly labelled sample Y from the same plant can be flagged too because its
     nearest neighbour is X -- a cascading false positive. Hence: first find each claimed unit's "main cluster"
     (the cluster holding most of its samples), then classify each sample:
       OK        in its unit's main cluster (even if its best match is a mislabelled sample, that is not this sample's problem)
       SWAP      in another cluster, and that cluster's majority unit has a sample falling into this unit's main cluster (reciprocal exchange; strongest evidence)
       MISMATCH  in another cluster, not reciprocal
       ORPHAN    no qualifying match (a genuinely distinct individual, or a foreign sample)
       LOWQC     call-rate or comparable sites insufficient; no call is made (never guessed)
Note: the tool only reports evidence and classes; it never edits data. Any identity correction must be reviewed by a person and recorded in the frozen sample table.
"""
import argparse, csv, collections, os, sys

def parse_gtcheck(path):
    conc, nsite = {}, {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("DCv2"): continue
            p = line.rstrip("\n").split("\t")
            try:
                a, b = p[1], p[2]
                comp, match = int(p[5]), int(p[6])
            except (IndexError, ValueError):
                continue
            c = match / comp if comp > 0 else 0.0
            conc[(a, b)] = c; conc[(b, a)] = c
            nsite[(a, b)] = comp; nsite[(b, a)] = comp
    return conc, nsite

def parse_callrate(path):
    cr = {}
    if not path or not os.path.exists(path): return cr
    for line in open(path):
        if not line.startswith("PSC"): continue
        p = line.split("\t")
        try:
            s = p[2]; nref, nalt, nhet, nmiss = int(p[3]), int(p[4]), int(p[5]), int(p[13])
        except (IndexError, ValueError):
            continue
        tot = nref + nalt + nhet + nmiss
        cr[s] = (tot - nmiss) / tot if tot else 0.0
    return cr

def main():
    ap = argparse.ArgumentParser(description="rnafp check")
    ap.add_argument("--out", required=True, help="rnafp output directory")
    ap.add_argument("--meta", required=True, help="metadata CSV (sample ID and claimed identity unit)")
    ap.add_argument("--id-col", required=True, help="sample-ID column (must match BAM names)")
    ap.add_argument("--unit-col", required=True, help="claimed identity-unit column (e.g. field tree / plant / cultivar)")
    ap.add_argument("--min-sites", type=int, default=1000, help="minimum shared sites for a call (default 1000)")
    ap.add_argument("--cluster-th", type=float, default=0.88, help="same-individual concordance threshold (default 0.88)")
    ap.add_argument("--min-callrate", type=float, default=0.5, help="call-rate below which a sample is LOWQC (default 0.5)")
    a = ap.parse_args()

    G = os.path.join(a.out, "geno")
    conc, nsite = parse_gtcheck(os.path.join(G, "gtcheck.txt"))
    if not conc: sys.exit("[rnafp] gtcheck.txt is empty or malformed")
    stats_path = os.path.join(G, "per_sample_stats.txt")
    if not os.path.exists(stats_path): sys.exit(f"[rnafp] missing {stats_path}; call-rate QC is required")
    callrate = parse_callrate(stats_path)
    samples = sorted({k[0] for k in conc})

    unit = {}
    with open(a.meta, encoding="utf-8-sig", newline="") as fh:
        rd = csv.DictReader(fh)
        for col in (a.id_col, a.unit_col):
            if col not in (rd.fieldnames or []): sys.exit(f"[rnafp] metadata lacks column {col}")
        for row in rd:
            sid = (row[a.id_col] or "").strip()
            if not sid: sys.exit("[rnafp] metadata has a row with an empty sample ID")
            if sid in unit: sys.exit(f"[rnafp] duplicate sample ID in metadata: {sid}")
            unit[sid] = (row[a.unit_col] or "").strip()
    no_id = [s for s in samples if not unit.get(s, "")]
    if no_id: print(f"[rnafp] WARNING: {len(no_id)} genotyped sample(s) have no claimed unit in the metadata; they are classed NOID and not judged: {', '.join(no_id)}", file=sys.stderr)

    # connected-component clustering
    def ncomp_of(s): return max([nsite.get((s, t), 0) for t in samples if t != s] or [0])
    def cr_of(s): return callrate.get(s, float("nan"))
    qc_ok = {s for s in samples if cr_of(s) == cr_of(s) and cr_of(s) >= a.min_callrate and ncomp_of(s) >= a.min_sites}
    valid = [s for s in samples if s in qc_ok]
    parent = {s: s for s in valid}
    def find(x):
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for (x, y), c in conc.items():
        if x in qc_ok and y in qc_ok and c >= a.cluster_th and nsite.get((x, y), 0) >= a.min_sites:
            parent[find(x)] = find(y)
    groups = collections.defaultdict(list)
    for s in valid: groups[find(s)].append(s)
    clid = {s: i + 1 for i, (_, g) in enumerate(sorted(groups.items())) for s in g}

    def best2(s):
        o = [(t, conc[(s, t)]) for t in valid
             if t != s and (s, t) in conc and nsite.get((s, t), 0) >= a.min_sites]
        o.sort(key=lambda z: -z[1])
        while len(o) < 2: o.append(("", 0.0))
        return o[0], o[1]

    # ---- primary criterion is CLUSTER-LEVEL (2026-07-25: per-sample "best match" also flags innocent neighbours) ----
    # If sample X is on the wrong tree, a correctly labelled sample Y of the same plant may have X as nearest
    #      neighbour and be flagged as well -- a CASCADING FALSE POSITIVE, not Y's fault.
    # Remedy: ask whether the samples of a claimed unit fall in the same fingerprint cluster.
    #      Same cluster as most of its unit = consistent; another cluster = genuine conflict.
    unit_clusters = collections.defaultdict(collections.Counter)
    for s in valid:
        u = unit.get(s, "")
        if u: unit_clusters[u][clid[s]] += 1
    unit_main = {u: c.most_common(1)[0][0] for u, c in unit_clusters.items()}
    # majority claimed unit of each cluster (to test reciprocity)
    cl_units = collections.defaultdict(collections.Counter)
    for s in valid:
        u = unit.get(s, "")
        if u: cl_units[clid[s]][u] += 1
    cl_main = {c: n.most_common(1)[0][0] for c, n in cl_units.items()}

    best_of = {}
    for s in samples:
        (b1, c1), _ = best2(s)
        best_of[s] = b1

    rows, conflicts = [], []
    for s in samples:
        (b1, c1), (b2, c2) = best2(s)
        cr = callrate.get(s, float("nan"))
        ncomp = max([nsite.get((s, t), 0) for t in samples if t != s] or [0])
        u_self, u_best = unit.get(s, ""), unit.get(b1, "")
        my_cl = clid.get(s, "")
        home_cl = unit_main.get(u_self)
        if not u_self:
            verdict = "NOID"
        elif s not in qc_ok:
            verdict = "LOWQC"
        elif not b1 or c1 < a.cluster_th:
            verdict = "ORPHAN"
        elif home_cl is not None and my_cl == home_cl:
            # same cluster as most of its unit -> consistent, even if the best match is a mislabelled sample.
            verdict = "OK"
        else:
            # genuine conflict: the sample is in another cluster; if that cluster's majority unit has a sample in this unit's cluster -> swap
            other_u = cl_main.get(my_cl, "")
            recip = any(unit.get(t, "") == other_u and clid.get(t) == home_cl for t in valid)
            verdict = "SWAP" if recip else "MISMATCH"
        rows.append(dict(sample=s, claimed_unit=u_self, cluster=my_cl,
                         unit_main_cluster=home_cl if home_cl is not None else "",
                         call_rate=f"{cr:.3f}" if cr == cr else "NA",
                         max_shared_sites=ncomp,
                         best_match=b1, best_unit=u_best, best_conc=f"{c1:.4f}",
                         second_match=b2, second_conc=f"{c2:.4f}",
                         margin=f"{c1 - c2:.4f}", verdict=verdict))
        if verdict in ("SWAP", "MISMATCH", "ORPHAN"): conflicts.append(rows[-1])

    # unit x cluster cross-table: units spanning clusters need manual review
    split_units = {u: dict(c) for u, c in unit_clusters.items() if len(c) > 1}

    os.makedirs(a.out, exist_ok=True)
    flds = list(rows[0].keys())
    for name, data in (("per_sample_qc.tsv", rows), ("conflicts.tsv", conflicts)):
        with open(os.path.join(a.out, name), "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=flds, delimiter="\t"); w.writeheader(); w.writerows(data)

    cnt = collections.Counter(r["verdict"] for r in rows)
    with open(os.path.join(a.out, "report.md"), "w", encoding="utf-8") as fh:
        fh.write("# rnafp identity-check report\n\n")
        fh.write(f"- samples **{len(rows)}**; fingerprint clusters **{len(set(clid.values()))}**\n")
        fh.write(f"- thresholds: concordance >= {a.cluster_th}, shared sites >= {a.min_sites}, call-rate >= {a.min_callrate}\n\n")
        fh.write("| class | samples | meaning |\n|---|---|---|\n")
        for k, d in (("OK","in the same fingerprint cluster as most samples of its claimed unit"),
                     ("SWAP","in another cluster, which in turn has a sample in this unit's cluster (reciprocal; strongest evidence)"),
                     ("MISMATCH","in another cluster, not reciprocal"),
                     ("ORPHAN","no qualifying match"),
                     ("LOWQC","call-rate or shared sites insufficient; no call made"),
                     ("NOID","no claimed identity in the metadata; not judged")):
            fh.write(f"| {k} | {cnt.get(k,0)} | {d} |\n")
        if split_units:
            fh.write("\n## Claimed units spanning clusters (primary criterion)\n\n")
            fh.write("Samples of one claimed unit should fall in one fingerprint cluster. Units spanning clusters need manual review.\n\n")
            fh.write("| claimed unit | clusters (cluster: samples) |\n|---|---|\n")
            for u, cc in sorted(split_units.items()):
                fh.write(f"| {u} | " + ", ".join(f"cluster {k}: {v}" for k, v in sorted(cc.items())) + " |\n")
        else:
            fh.write("\nEvery claimed unit falls within a single fingerprint cluster.\n")
        if conflicts:
            fh.write("\n## Samples for manual review\n\n| sample | claimed unit | best match | unit of best match | concordance | margin | class |\n|---|---|---|---|---|---|---|\n")
            for r in conflicts:
                fh.write(f"| {r['sample']} | {r['claimed_unit']} | {r['best_match']} | {r['best_unit']} | {r['best_conc']} | {r['margin']} | {r['verdict']} |\n")
        else:
            fh.write("\nNo conflicts found.\n")
        fh.write("\n> The tool reports evidence and classes only and **never edits data**. Any identity correction must be reviewed by a person and recorded in the frozen sample table.\n")
    print(f"[rnafp] done: {len(rows)} samples, {len(split_units)} units spanning clusters, {len(conflicts)} conflicting samples -> {a.out}/report.md")
    for k in ("OK","SWAP","MISMATCH","ORPHAN","LOWQC","NOID"): print(f"  {k}: {cnt.get(k,0)}")

if __name__ == "__main__":
    main()
