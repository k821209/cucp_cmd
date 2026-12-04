#!/usr/bin/env python3
"""Score query samples against the reference panel, from ONE BLAST run.

Identity-by-State here is matches divided by the number of positions covered in
both members of a pair, over the **canonical position set**: the positions
called in every reference accession of the panel. Reference-reference pairs and
query-reference pairs therefore share one denominator, which is what makes a
query's identity comparable to the intra- and inter-specific distributions the
threshold is read from.

Two requirements follow, and both are why this script reads the BLAST JSON
rather than `cucp_blast.py`'s `variant_matrix.csv`:

1. **The full anchor frame is needed.** `variant_matrix.csv` holds only
   positions that are polymorphic across the run's columns, so a mismatch count
   taken from it lands on a subset while the denominator is the whole canonical
   set. The two must be counted on the same positions.
2. **A per-sample value must not depend on its run-mates.** That file also
   drops any position not called in *every* column, so one sample's gap removes
   a position for every other sample in the run.

`cucp_blast.py` now writes `genotype_matrix_full.csv` for exactly this reason;
this script accepts the BLAST JSON so a run predating that file can still be
scored.

Usage
-----
    python score_queries.py --blast-json <run>/work/blast_results.txt_1.json \
                            --out scored.csv

The BLAST JSON must come from a run containing BOTH the reference panel and the
queries, so that reference calls and query calls are produced by one search.
"""

import argparse
import re
import sys

import pandas as pd

import cucp_canonical as C

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--blast-json", required=True,
                    help="cucp_blast.py's work/blast_results.txt_1.json for a run "
                         "containing BOTH the reference panel and the queries")
    ap.add_argument("--out", required=True, help="output CSV")
    ap.add_argument("--min-alignment-length", type=int,
                    default=C.MIN_ALIGNMENT_LENGTH,
                    help=f"minimum HSP length kept (default {C.MIN_ALIGNMENT_LENGTH}, "
                         "the value the manuscript's matrix was built with)")
    ap.add_argument("--reference-fasta", dest="reference_fasta",
                    help="the reference panel used for this run; supplies the "
                         "authoritative list of reference columns. Needed only "
                         "when no column_roles.json sits beside the input.")
    ap.add_argument("--compare",
                    help="published table to diff against (stable_s4_FINAL_24.csv)")
    args = ap.parse_args()

    matrix = C.matrix_from_blast_json(args.blast_json,
                                     min_alignment_length=args.min_alignment_length)

    panel = None
    if args.reference_fasta:
        panel = C.reference_panel_names(args.reference_fasta)
    else:
        roles, roles_path = C.load_column_roles(args.blast_json)
        if roles:
            panel = roles.get("reference")
            print(f"reference panel        {len(panel)} records from {roles_path}")
        else:
            print("  warning: panel membership is being guessed from column labels; "
                  "pass --reference-fasta")
    refs, other = C.split_columns(matrix, panel)
    canon = C.canonical_positions(matrix, refs)
    sub = matrix.loc[canon]

    intra, inter, multi = C.reference_pairs(sub, refs)
    threshold, floors = C.derive_threshold(intra, multi, refs)

    queries = C.query_columns(other)
    if not queries:
        sys.exit("no query columns in this BLAST JSON")

    res = C.assign_queries(sub, refs, queries, threshold)
    res = res.sort_values("sample").reset_index(drop=True)
    res.to_csv(args.out, index=False)

    print(f"reference panel        {len(refs)} accessions")
    print(f"canonical positions    {len(canon)}")
    print(f"threshold (derived)    {threshold:.10f}")
    print(f"queries scored         {len(queries)}")
    counts = res.tier.value_counts().to_dict()
    print("tiers                  " + "  ".join(
        f"Tier-{t} {counts.get(t, 0)}" for t in (1, 2, 3)))
    print(f"wrote                  {args.out}")

    if args.compare:
        norm = lambda s: re.sub(r"[ _]+", "_", str(s)).strip("_")
        pub = pd.read_csv(args.compare)
        pub["k"] = pub["sample"].map(norm)
        pub["tier"] = [1 if (r.ibs1 >= threshold and r.gap >= C.MIN_CONFIDENCE_GAP)
                       else (2 if r.ibs1 >= threshold else 3)
                       for r in pub.itertuples()]
        new = res.copy()
        new["k"] = new["sample"].map(norm)
        m = pub.merge(new, on="k", suffixes=("_p", "_n"))
        if len(m) != len(pub):
            print(f"\nWARNING: matched {len(m)}/{len(pub)} published rows by name")
        same_sp = int((m.top1_sp_p == m.top1_sp_n).sum())
        same_acc = int((m.top1_gb_p.map(norm) == m.top1_gb_n.map(norm)).sum())
        print(f"\nvs {args.compare}")
        print(f"  species call identical   {same_sp}/{len(m)}")
        print(f"  top-1 accession identical {same_acc}/{len(m)}")
        moved = m[m.tier_p != m.tier_n]
        print(f"  tier changed              {len(moved)}/{len(m)}")
        for r in moved.itertuples():
            print(f"    {r.k}  Tier-{r.tier_p} -> Tier-{r.tier_n}  "
                  f"ibs1 {r.ibs1_p:.6f} -> {r.ibs1_n:.6f}  "
                  f"(threshold {threshold:.6f}, margin {r.ibs1_n - threshold:+.6f})")


if __name__ == "__main__":
    main()
