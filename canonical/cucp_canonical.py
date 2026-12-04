#!/usr/bin/env python3
"""
cucp_canonical.py — canonical-position IBS, thresholds and tiered assignment.

This is the analysis layer of CUCP. cucp_blast.py produces a genotype matrix by
aligning every sequence to the C. australis anchor; this script turns that
matrix into the numbers the manuscript reports.

The two layers are separate because they run at different times. cucp_blast.py
runs once per query. Everything here is derived ONCE from the reference panel
and thereafter applied as fixed constants: the canonical position set, the
assignment threshold, and the tier boundaries.

Pipeline
--------
1. canonical position set — positions where EVERY reference accession has a
   non-missing call. Fixing it from the panel alone is what makes IBS values
   comparable across runs: the denominator no longer depends on which queries
   happen to be present.
2. pairwise IBS among reference accessions of the multi-accession species,
   split into intra- and inter-specific.
3. threshold — per-species bimodality floor. Within each well-sampled species
   (>= MIN_ACCESSIONS_FOR_THRESHOLD accessions) the sorted intra-specific IBS
   values are scanned for the largest single step; the lowest value ABOVE that
   step is that species' core floor. The marker threshold is the lowest core
   floor across those species.
4. Leave-One-Out — each reference is held out and assigned by top-1 IBS to the
   remaining references.
5. query assignment — top-1 / top-2 / confidence gap / tier.

Usage
-----
    python cucp_canonical.py --matrix app_genotype_dataframe.csv --out results/
    python cucp_canonical.py --matrix ... --out ... --verify <dir-with-2026-06-02-outputs>

--verify checks every derived quantity against the preserved outputs and exits
non-zero on any mismatch.
"""

import argparse
import itertools
import json
import os
import re
import sys

import pandas as pd

# Cross-species mislabels excluded from the reference panel. Each is documented
# in Results: three accessions deposited as C. gronovii that group with
# C. campestris, and one deposited as C. japonica that groups with C. pentagona.
MISLABELLED = [
    # chloroplast panel: three deposited as C. gronovii that group with
    # C. campestris, and one deposited as C. japonica that groups with
    # C. pentagona.
    "AM711639.1", "MT872375.1", "OL752639.1", "OR771013.1",
    # trnL-F panel: three deposited as C. gronovii and one as C. saururi.
    "EF194415.1", "EF194416.1", "EF194417.1", "OQ630729",
]


def _bare(acc):
    """Accession without its version suffix; the panels are inconsistent."""
    return acc.split(".")[0]


_MISLABELLED_BARE = {_bare(x) for x in MISLABELLED}

# A species needs at least this many reference accessions before its
# intra-specific distribution is considered dense enough to read a floor from.
MIN_ACCESSIONS_FOR_THRESHOLD = 10

# Tier 1 additionally requires this much separation from the next-best species.
MIN_CONFIDENCE_GAP = 0.005

# Minimum BLAST HSP length kept when a genotype matrix is rebuilt from a BLAST
# JSON. The manuscript's matrix was built with 10; cucp_blast.py shipped with a
# hardcoded 100, which is the discrepancy the Dec-2026 editorial hold is about.
MIN_ALIGNMENT_LENGTH = 10

# A reference column, in the two header conventions the panels use:
#   "Cuscuta australis (MN866891.1)"   chloroplast panels, accession in parens
#   "Cuscuta_australis_EF194457.1"     the trnL-F panel, accession trailing
# PAREN_RE alone is what membership used to be inferred from, which is why the
# trnL-F panel came out as zero references and why a study sample whose FASTA
# header happened to read "Cuscuta gronovii ..." was absorbed into the panel.
# Membership now comes from the panel itself (see `reference_panel_names`);
# these patterns only split a name that is already known to be a reference.
PAREN_RE = re.compile(r"^Cuscuta[ _](?P<sp>[a-z]+)[ _]\((?P<acc>[^)]+)\)$")
# The trnL-F panel also carries infraspecific taxa — "Cuscuta gronovii var.
# gronovii", 72 records, nearly the whole C. gronovii sample. They group under
# the species epithet; dropping them would gut that species' distribution.
TRAIL_RE = re.compile(
    r"^Cuscuta[ _](?P<sp>[a-z]+)"
    r"(?:[ _](?:var|subsp|ssp|f)\.?[ _][a-z]+)?"
    r"[ _](?P<acc>[A-Z]{1,2}_?\d{5,}(?:\.\d+)?)$")
REF_RE = PAREN_RE   # kept for callers that only need the conservative form


def parse_reference_name(col):
    """(species, accession) for a reference column, or None."""
    m = PAREN_RE.match(col) or TRAIL_RE.match(col)
    return (m.group("sp"), m.group("acc")) if m else None


def format_sequence_name(header):
    """The column name cucp_blast.py gives a FASTA record. Kept identical to
    `cucp_blast.format_sequence_name`; the two must not drift."""
    parts = header.split()
    if len(parts) >= 3:
        return f"{'_'.join(parts[1:3])}_({parts[0]})"
    return "_".join(parts)


def reference_panel_names(fasta_path):
    """Column names of every record in a reference FASTA."""
    names = []
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                names.append(format_sequence_name(line[1:].strip()))
    return names


def load_column_roles(matrix_or_json_path):
    """`column_roles.json` written beside the matrix by cucp_blast.py, if any."""
    d = os.path.dirname(os.path.abspath(matrix_or_json_path))
    for cand in (os.path.join(d, "column_roles.json"),
                 os.path.join(os.path.dirname(d), "column_roles.json")):
        if os.path.exists(cand):
            with open(cand) as fh:
                return json.load(fh), cand
    return None, None

# Outgroup genera that sit in the reference FASTA to root the tree. They are
# neither reference accessions of the panel nor samples to be identified, so
# they must be dropped from the query list: scoring Nicotiana against a Cuscuta
# panel produces a well-formed row that means nothing.
OUTGROUP_RE = re.compile(r"^(Ipomoea|Nicotiana|Coffea|Persea)[ _]")


def query_columns(meta):
    """Sample columns to be identified.

    `split_columns` puts three different things in `meta`: the anchor's own
    column, the outgroups, and any reference accession excluded as a
    cross-species mislabel. None of them is a sample awaiting identification,
    and scoring them alongside real queries produces well-formed rows that mean
    something else — so they are dropped here. The excluded mislabels are
    reported separately by `mislabel_columns`, since their nearest reference is
    the evidence for excluding them.
    """
    return [c for c in meta
            if c != "query"
            and not OUTGROUP_RE.match(c)
            and not _is_mislabel(c)]


def _is_mislabel(col):
    p = parse_reference_name(col)
    return bool(p) and _bare(p[1]) in _MISLABELLED_BARE


def mislabel_columns(meta):
    """Reference accessions excluded from the panel as cross-species mislabels."""
    return [c for c in meta if _is_mislabel(c)]


def matrix_from_blast_json(path, min_alignment_length=MIN_ALIGNMENT_LENGTH):
    """Rebuild the UNFILTERED genotype matrix from cucp_blast.py's BLAST JSON.

    cucp_blast.py keeps only polymorphic, complete-case positions when it writes
    variant_matrix.csv, so the full anchor frame that canonical IBS needs is not
    saved. This reproduces its parsing exactly (cucp_blast.py:289-313) and keeps
    every position, including the monomorphic ones.
    """
    with open(path) as fh:
        blob = json.load(fh)

    reports = blob.get("BlastOutput2", blob)
    if isinstance(reports, dict):          # single query -> one report
        reports = [reports]
    variations = {}
    for rep in reports:
        search = rep["report"]["results"]["search"]
        for hit in search.get("hits", []):
            parts = hit["description"][0]["title"].split()
            name = (f"{'_'.join(parts[1:3])}_({parts[0]})"
                    if len(parts) >= 3 else "_".join(parts))
            for hsp in hit["hsps"]:
                if hsp["align_len"] < min_alignment_length:
                    continue
                pos = hsp["query_from"]
                for q, h in zip(hsp["qseq"], hsp["hseq"]):
                    if q != "-":
                        # cucp_blast.py stores the anchor base as "query" on a
                        # position's FIRST encounter and skips that hit's own
                        # base. When the anchor self-hits first its own column
                        # is left half empty, which inflates any IBS scored
                        # against it (pentagona-australis read 0.9962 over
                        # 19,861 positions instead of 0.9888 over 39,705).
                        # setdefault keeps the anchor column complete.
                        variations.setdefault(pos, {})["query"] = q.upper()
                        variations[pos].setdefault(
                            name, h.upper() if h != "-" else "-")
                        pos += 1

    df = pd.DataFrame.from_dict(variations, orient="index")
    df.index.name = "Query_Position"
    df = df.sort_index()
    return df[["query"] + [c for c in df.columns if c != "query"]]


def load_matrix(path):
    """Genotype matrix: rows = anchor positions, columns = samples."""
    return pd.read_csv(path, index_col=0)


def split_columns(df, panel=None):
    """Reference columns (in the panel, not mislabelled) vs everything else.

    `panel` is the authoritative list of reference column names — from
    `column_roles.json` or from the reference FASTA. Without it, membership
    falls back to recognising a GenBank-style label, which is a guess: a query
    assembly whose FASTA header reads "Cuscuta gronovii ..." is then counted as
    a reference, which enlarges the panel, changes the canonical set and can
    flip the sign of the barcoding gap. Pass the panel.
    """
    allowed = None if panel is None else set(panel)
    refs, meta = {}, []
    for col in df.columns:
        parsed = parse_reference_name(col)
        if allowed is None:
            is_ref = parsed is not None and PAREN_RE.match(col)
        else:
            is_ref = col in allowed
        if is_ref and parsed and _bare(parsed[1]) not in _MISLABELLED_BARE:
            refs[col] = parsed
        elif is_ref and not parsed:
            # In the panel but not a Cuscuta reference. Outgroups are there to
            # root the tree and are expected; anything else cannot be grouped
            # by species, so it cannot contribute to the distributions and the
            # reader should be told rather than left to infer it from a count.
            if not OUTGROUP_RE.match(col):
                print(f"  note: panel member {col!r} does not parse as "
                      f"'Cuscuta <species> <accession>' and is excluded "
                      f"from the reference distributions")
            meta.append(col)
        else:
            meta.append(col)
    return refs, meta


def canonical_positions(df, ref_cols):
    """Positions at which every reference has a non-missing call."""
    cols = list(ref_cols)
    if not cols:
        # `df[[]].notna().all(axis=1)` is vacuously True everywhere, so an
        # unrecognised panel used to report a 100%-complete canonical set and
        # then fail further downstream with an unrelated message.
        raise SystemExit(
            "no reference columns were identified, so there is no canonical "
            "position set to build. Pass --reference-fasta with the panel used "
            "for this run (or run from a directory containing the "
            "column_roles.json that cucp_blast.py writes).")
    return df.index[df[cols].notna().all(axis=1)]


def ibs(a, b):
    """Matches / positions covered in BOTH. Missing is skipped, never scored
    as a mismatch, so a partial query is not penalised for what it lacks."""
    both = a.notna() & b.notna()
    n = int(both.sum())
    if n == 0:
        return None, 0
    return int((a[both] == b[both]).sum()), n


def reference_pairs(sub, refs):
    """Every pairwise IBS among references of multi-accession species."""
    by_sp = {}
    for col, (sp, acc) in refs.items():
        by_sp.setdefault(sp, []).append(col)
    multi = {sp: cols for sp, cols in by_sp.items() if len(cols) >= 2}

    intra, inter = [], []
    cols = [c for sp in multi for c in multi[sp]]
    for a, b in itertools.combinations(sorted(cols), 2):
        sa, sb = refs[a][0], refs[b][0]
        matches, n = ibs(sub[a], sub[b])
        row = {"a": a, "b": b, "matches": matches, "n": n, "ibs": matches / n}
        if sa == sb:
            intra.append({"sp": sa, **row})
        else:
            inter.append({"sp1": sa, "sp2": sb, **row})
    return pd.DataFrame(intra), pd.DataFrame(inter), multi


def species_core_floor(values):
    """Lowest IBS above the widest single step in the sorted distribution.

    Returns (floor, gap_width). A species whose values are all identical has no
    step and yields that single value with gap 0.
    """
    v = sorted(values)
    if len(v) < 2:
        return v[0], 0.0
    steps = [(v[i + 1] - v[i], i) for i in range(len(v) - 1)]
    width, idx = max(steps)
    return v[idx + 1], width


def derive_threshold(intra, multi, refs):
    """Lowest core floor across the well-sampled species."""
    floors = {}
    for sp, cols in multi.items():
        if len(cols) < MIN_ACCESSIONS_FOR_THRESHOLD:
            continue
        vals = intra.loc[intra.sp == sp, "ibs"].tolist()
        floor, width = species_core_floor(vals)
        floors[sp] = {"floor": floor, "gap_width": width, "n_pairs": len(vals),
                      "n_accessions": len(cols)}
    if not floors:
        raise SystemExit("no species has enough accessions to derive a threshold")
    threshold = min(f["floor"] for f in floors.values())
    return threshold, floors


def leave_one_out(sub, refs, multi):
    """Hold out each reference of a multi-accession species; assign by top-1.

    Only accessions of multi-accession species can be held out (a species with
    one reference has nothing to be matched back to), but the competing
    DIFFERENT-species hit is sought across the WHOLE reference panel. Searching
    only within the multi-accession subset understates the competition: holding
    out C. europaea then returns C. japonica at 0.8854 instead of its real
    nearest neighbour C. approximata at 0.9811, and the mean confidence gap
    inflates from 0.0266 to 0.0431.
    """
    rows = []
    cols = [c for sp in multi for c in multi[sp]]
    for held in cols:
        true_sp = refs[held][0]
        best_same = best_diff = None
        for other in refs:
            if other == held:
                continue
            matches, n = ibs(sub[held], sub[other])
            val = matches / n
            if refs[other][0] == true_sp:
                if best_same is None or val > best_same[0]:
                    best_same = (val, other)
            else:
                if best_diff is None or val > best_diff[0]:
                    best_diff = (val, other)
        rows.append({
            "held_out": held, "true_species": true_sp,
            "best_same_species_ibs": best_same[0], "best_same_species_hit": best_same[1],
            "best_other_species_ibs": best_diff[0], "best_other_species_hit": best_diff[1],
            "confidence_gap": best_same[0] - best_diff[0],
            "correct": best_same[0] > best_diff[0],
        })
    return pd.DataFrame(rows)


def assign_queries(sub, refs, query_cols, threshold):
    """top-1 / top-2 / gap / tier for each query."""
    rows = []
    for q in query_cols:
        scored = []
        for col, (sp, acc) in refs.items():
            matches, n = ibs(sub[q], sub[col])
            if n:
                scored.append((matches / n, col, sp))
        scored.sort(key=lambda t: -t[0])
        (i1, c1, s1) = scored[0]
        # next()'s default is evaluated eagerly, so a bare scored[1] raises on
        # a query that overlaps a single reference. And when every scored
        # reference shares the top-1's species there is no between-species
        # competitor at all: report that rather than quietly substituting a
        # same-species neighbour, which would make `gap` mean something else.
        nxt = next((t for t in scored[1:] if t[2] != s1), None)
        if nxt is None:
            rows.append({"sample": q, "top1_gb": c1, "top1_sp": s1, "ibs1": i1,
                         "top2_gb": None, "top2_sp": None, "ibs2": None,
                         "gap": None, "passes": bool(i1 >= threshold),
                         "tier": 1 if i1 >= threshold else 3})
            continue
        gap = i1 - nxt[0]
        if i1 >= threshold and gap >= MIN_CONFIDENCE_GAP:
            tier = 1
        elif i1 >= threshold:
            tier = 2
        else:
            tier = 3
        rows.append({"sample": q, "top1_gb": c1, "top1_sp": s1, "ibs1": i1,
                     "top2_gb": nxt[1], "top2_sp": nxt[2], "ibs2": nxt[0],
                     "gap": gap, "passes": bool(i1 >= threshold), "tier": tier})
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--matrix", help="genotype matrix CSV (full anchor frame)")
    src.add_argument("--blast-json", dest="blast_json",
                     help="cucp_blast.py BLAST JSON; rebuilds the full frame")
    p.add_argument("--query-blast-json", dest="query_json",
                   help="a second BLAST JSON holding the queries, when they were "
                        "searched separately. The canonical set and all "
                        "reference-reference IBS then come from the first run "
                        "and queries are scored at those fixed positions. Not "
                        "required: a single run containing both the panel and "
                        "the queries yields the same canonical set, the same "
                        "threshold and the same per-query values.")
    p.add_argument("--reference-fasta", dest="reference_fasta",
                   help="the reference panel used for this run; supplies the "
                        "authoritative list of reference columns. Needed only "
                        "when no column_roles.json (written by cucp_blast.py) "
                        "sits beside the input. Without either, panel "
                        "membership is guessed from column labels and a query "
                        "can be mistaken for a reference.")
    p.add_argument("--out", required=True, help="output directory")
    p.add_argument("--verify", help="directory holding the published outputs to check against")
    a = p.parse_args()

    os.makedirs(a.out, exist_ok=True)
    source = a.matrix or a.blast_json
    df = load_matrix(a.matrix) if a.matrix else matrix_from_blast_json(a.blast_json)

    panel = None
    if a.reference_fasta:
        panel = reference_panel_names(a.reference_fasta)
        print(f"reference panel  {len(panel)} records from {a.reference_fasta}")
    else:
        roles, roles_path = load_column_roles(source)
        if roles:
            panel = roles.get("reference")
            print(f"reference panel  {len(panel)} records from {roles_path}")
        else:
            print("  warning: no --reference-fasta given and no column_roles.json "
                  "beside the input.\n           Panel membership is being GUESSED "
                  "from column labels; a query whose\n           FASTA header reads "
                  "like a GenBank record will be counted as a reference.")
    refs, meta = split_columns(df, panel)
    print(f"matrix        {df.shape[0]} positions x {df.shape[1]} columns")
    n_excluded = len(mislabel_columns(df.columns))
    print(f"references    {len(refs)}  "
          f"(excluded {n_excluded} of {len(MISLABELLED)} known mislabels, "
          f"the rest are not in this panel)")

    canon = canonical_positions(df, refs)
    sub = df.loc[canon]
    print(f"canonical set {len(canon)} positions "
          f"({len(canon) / df.shape[0] * 100:.1f}% of the anchor frame)")

    intra, inter, multi = reference_pairs(sub, refs)
    print(f"reference pairs  intra {len(intra)}  inter {len(inter)}  "
          f"across {len(multi)} multi-accession species")
    print(f"  intra {intra.ibs.min():.4f}-{intra.ibs.max():.4f}   "
          f"inter {inter.ibs.min():.4f}-{inter.ibs.max():.4f}   "
          f"classical gap {intra.ibs.min() - inter.ibs.max():+.4f}")

    threshold, floors = derive_threshold(intra, multi, refs)
    for sp, f in floors.items():
        print(f"  floor {sp:12s} {f['floor']:.4f}  (step {f['gap_width']:.4f}, "
              f"n={f['n_accessions']} accessions, {f['n_pairs']} pairs)")
    print(f"threshold     {threshold:.4f}")

    loo = leave_one_out(sub, refs, multi)
    print(f"LOO           {int(loo.correct.sum())}/{len(loo)} correct "
          f"(every accession of the {len(multi)} multi-accession species; a "
          f"published figure computed over a\n              subset of species "
          f"is not comparable with this one)")

    query_cols = query_columns(meta)
    if a.query_json:
        # Two BLAST runs, deliberately. The canonical set and every
        # reference-reference quantity above come from the REFERENCE-ONLY run,
        # where each reference is complete by construction. Queries are scored
        # in a second run that contains references AND queries, restricted to
        # those already-fixed canonical positions. Running one combined BLAST
        # for both purposes was once thought to shrink the canonical set; it
        # because coverage changes with the database, which is why the two
        # stages are kept apart.
        comb = matrix_from_blast_json(a.query_json)
        crefs, cmeta = split_columns(comb)
        query_cols = query_columns(cmeta)
        pos = comb.index.intersection(canon)
        if len(pos) != len(canon):
            print(f"  note: {len(canon) - len(pos)} canonical positions absent "
                  f"from the query run; scoring over {len(pos)}")
        sub, refs = comb.loc[pos], crefs
        print(f"queries        {len(query_cols)} scored at {len(pos)} canonical positions")

    out = {"canonical_positions": int(len(canon)),
           "anchor_positions": int(df.shape[0]),
           "n_references": len(refs), "threshold": threshold,
           "floors": floors,
           "loo_correct": int(loo.correct.sum()), "loo_total": int(len(loo))}

    if query_cols:
        assigned = assign_queries(sub, refs, query_cols, threshold)
        assigned.to_csv(os.path.join(a.out, "query_assignments.csv"), index=False)
        print(f"queries       {len(assigned)}  "
              f"(Tier1 {(assigned.tier==1).sum()}, Tier2 {(assigned.tier==2).sum()}, "
              f"Tier3 {(assigned.tier==3).sum()})")

    mislabels = [c for c in mislabel_columns(sub.columns) if c in sub.columns]
    if mislabels:
        scored = assign_queries(sub, refs, mislabels, threshold)
        scored.to_csv(os.path.join(a.out, "excluded_mislabels.csv"), index=False)
        print(f"excluded mislabels present in this run: {len(scored)} "
              f"(re-scored against the panel, not counted as queries)")
        for r in scored.itertuples():
            print(f"    {r.sample:34s} deposited-as vs nearest: "
                  f"{r.top1_sp} ({r.ibs1:.4f})")

    intra.to_csv(os.path.join(a.out, "intra_pairs.csv"), index=False)
    inter.to_csv(os.path.join(a.out, "inter_pairs.csv"), index=False)
    loo.to_csv(os.path.join(a.out, "loo.csv"), index=False)
    json.dump({"n_accessions": len(refs), "n_positions": int(len(canon)),
               "positions": [int(x) for x in canon]},
              open(os.path.join(a.out, "canonical_position_set.json"), "w"))
    json.dump(out, open(os.path.join(a.out, "summary.json"), "w"), indent=2)

    if a.verify:
        sys.exit(verify(a.verify, canon, intra, inter, threshold, loo,
                        len(refs)))


def verify(ref_dir, canon, intra, inter, threshold, loo, n_references):
    """Check every derived quantity against the published outputs."""
    print("\n--- verification against published outputs ---")
    bad = 0

    def check(label, got, want, tol=None):
        nonlocal bad
        ok = (abs(got - want) <= tol) if tol else (got == want)
        print(f"  {'PASS' if ok else 'FAIL'}  {label:34s} got {got}  want {want}")
        if not ok:
            bad += 1

    pub = json.load(open(os.path.join(ref_dir, "canonical_position_set_FINAL.json")))
    check("canonical positions", len(canon), pub["n_positions"])
    check("reference accessions", n_references, pub["n_accessions"])

    pi = pd.read_csv(os.path.join(ref_dir, "canonical_intra_pairs.csv"))
    pe = pd.read_csv(os.path.join(ref_dir, "canonical_inter_pairs.csv"))
    check("intra pair count", len(intra), len(pi))
    check("inter pair count", len(inter), len(pe))
    check("intra min IBS", round(intra.ibs.min(), 6), round(pi.ibs.min(), 6), 1e-6)
    check("intra max IBS", round(intra.ibs.max(), 6), round(pi.ibs.max(), 6), 1e-6)
    check("inter min IBS", round(inter.ibs.min(), 6), round(pe.ibs.min(), 6), 1e-6)
    check("inter max IBS", round(inter.ibs.max(), 6), round(pe.ibs.max(), 6), 1e-6)
    check("threshold", round(threshold, 4),
          round(pub.get("threshold", 0.9970), 4), 1e-9)
    check("LOO correct", int(loo.correct.sum()), len(loo))

    # pair-by-pair, not just the extremes
    key = lambda d: {tuple(sorted((r.a, r.b))): r.ibs for r in d.itertuples()}
    mine, theirs = key(intra), key(pi)
    shared = set(mine) & set(theirs)
    worst = max((abs(mine[k] - theirs[k]) for k in shared), default=0)
    check("intra pairs matched", len(shared), len(theirs))
    check("intra worst abs diff", round(worst, 9), 0.0, 1e-9)

    print(f"--- {'ALL CHECKS PASSED' if bad == 0 else f'{bad} CHECK(S) FAILED'} ---")
    return 1 if bad else 0


if __name__ == "__main__":
    main()
