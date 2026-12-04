"""Parsing-semantics tests for cucp_blast.py's genotype matrix.

These lock down the three behaviours that decide whether this tool's matrix is
the same object as the one the CUCP manuscript's numbers were computed on. Each
of the first three failed at least once in the history of this file, and each
failed SILENTLY — a well-formed matrix with different contents.

Run with:  python -m pytest tests/ -v
"""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import cucp_blast


def blast_json(hits, query_len=40):
    """A minimal BLAST single-file JSON of the shape cucp_blast.py consumes."""
    return json.dumps({
        "BlastOutput2": {
            "report": {
                "results": {
                    "search": {
                        "query_title": "anchor",
                        "query_len": query_len,
                        "hits": hits,
                    }
                }
            }
        }
    })


def hit(accession, genus, species, hsps):
    return {
        "description": [{"title": f"{accession} {genus} {species} chloroplast, complete genome"}],
        "hsps": hsps,
    }


def hsp(query_from, qseq, hseq):
    return {"align_len": len(qseq), "query_from": query_from,
            "qseq": qseq, "hseq": hseq}


ANCHOR = "ACGT" * 10          # 40 bp


def run(hits, **kw):
    out = cucp_blast.process_blast_results(
        blast_json(hits), ANCHOR, ["s1"], run_iqtree=False, **kw)
    assert out["status"] == "success", out
    return out


# --------------------------------------------------------------------------
# 1. min_alignment_length
# --------------------------------------------------------------------------

def test_default_min_alignment_length_is_the_manuscript_value():
    """The manuscript's matrix was built with 10. A tool defaulting to 100
    drops short HSPs the paper kept and quietly produces a different matrix."""
    assert cucp_blast.DEFAULT_MIN_ALIGNMENT_LENGTH == 10


def test_short_hsp_is_kept_at_the_default(tmp_path):
    """A 12-bp HSP must contribute. Under the old hardcoded 100 it did not."""
    import pandas as pd
    a = hsp(1, "ACGTACGTACGT", "ACGTACGTACGA")   # 12 bp, differs at position 12
    b = hsp(1, "ACGTACGTACGT", "ACGTACGTACGT")   # 12 bp, matches the anchor
    run([hit("X1.1", "Cuscuta", "alpha", [a]),
         hit("X2.1", "Cuscuta", "beta", [b])], output_dir=tmp_path)
    df = pd.read_csv(tmp_path / "genotype_matrix_full.csv", index_col=0)
    assert df.loc[12, "Cuscuta_alpha_(X1.1)"] == "A"
    assert df.loc[12, "Cuscuta_beta_(X2.1)"] == "T"
    var = pd.read_csv(tmp_path / "variant_matrix.csv", index_col=0)
    assert 12 in var.index, "the 12-bp HSP must reach the variant matrix"


def test_min_alignment_length_is_honoured_when_raised(tmp_path):
    """Raising the cut must drop the same HSP again, so the knob is real and
    the 10 default is a choice rather than an accident."""
    import pandas as pd
    a = hsp(1, "ACGTACGTACGT", "ACGTACGTACGA")
    b = hsp(1, "ACGTACGTACGT", "ACGTACGTACGT")
    cucp_blast.process_blast_results(
        blast_json([hit("X1.1", "Cuscuta", "alpha", [a]),
                    hit("X2.1", "Cuscuta", "beta", [b])]),
        ANCHOR, ["s1"], run_iqtree=False, output_dir=tmp_path,
        min_alignment_length=100)
    df = pd.read_csv(tmp_path / "genotype_matrix_full.csv", index_col=0)
    assert "Cuscuta_alpha_(X1.1)" not in df.columns, \
        "a 12-bp HSP must be dropped entirely when the cut is 100"
    assert df["query"].notna().all(), \
        "the full matrix is written even when nothing survives the filter"


# --------------------------------------------------------------------------
# 2. HSP precedence: FIRST-seen
# --------------------------------------------------------------------------

def test_first_hsp_wins_at_an_overlapping_position(tmp_path):
    """Two HSPs of one subject covering position 1. The manuscript's released
    tool defends first-seen; last-wins changes reported identities in the
    fourth decimal and moves borderline samples across the tier threshold."""
    import pandas as pd
    first = hsp(1, "ACGTACGTACGT", "CCGTACGTACGT")   # position 1 -> C
    second = hsp(1, "ACGTACGTACGT", "GCGTACGTACGT")  # position 1 -> G if last wins
    run([hit("X1.1", "Cuscuta", "alpha", [first, second]),
         hit("X2.1", "Cuscuta", "beta", [hsp(1, "ACGTACGTACGT", "TCGTACGTACGT")])],
        output_dir=tmp_path)
    df = pd.read_csv(tmp_path / "genotype_matrix_full.csv", index_col=0)
    assert df.loc[1, "Cuscuta_alpha_(X1.1)"] == "C", \
        "the FIRST HSP to cover a position must win"


def test_anchor_column_is_complete(tmp_path):
    """The anchor's own 'query' column must carry a base at every covered
    position. A half-filled anchor column inflated one reference pair's
    identity to 0.9962 over 19,861 positions instead of 0.9888 over 39,705.

    Asserting `df["query"].notna().all()` is NOT a test of this: the parser
    pre-allocates one row per anchor base, so that assertion holds even on a
    run with no hits at all. The regression was a SUBJECT column going half
    empty while the frame stayed intact, so the subject columns are what this
    checks — and it checks them against the anchor length, which is the
    invariant that was violated."""
    import pandas as pd
    full = hsp(1, ANCHOR, ANCHOR[:-1] + "A")
    other = hsp(1, ANCHOR, ANCHOR[:-1] + "C")
    run([hit("X1.1", "Cuscuta", "alpha", [full]),
         hit("X2.1", "Cuscuta", "beta", [other])], output_dir=tmp_path)
    df = pd.read_csv(tmp_path / "genotype_matrix_full.csv", index_col=0)
    assert len(df) == len(ANCHOR)
    assert df["query"].notna().all()
    for col in ("Cuscuta_alpha_(X1.1)", "Cuscuta_beta_(X2.1)"):
        called = int(df[col].notna().sum())
        assert called == len(ANCHOR), (
            f"{col} covered by a full-length HSP has {called} of "
            f"{len(ANCHOR)} calls")


def test_no_hits_does_not_look_like_a_complete_matrix(tmp_path):
    """Guards the test above. With zero hits the anchor column is still
    complete, because it is pre-allocated — so a suite that only checks the
    anchor would pass on a run that genotyped nothing."""
    import pandas as pd
    cucp_blast.process_blast_results(blast_json([]), ANCHOR, ["s1"],
                                     run_iqtree=False, output_dir=tmp_path)
    df = pd.read_csv(tmp_path / "genotype_matrix_full.csv", index_col=0)
    assert df["query"].notna().all()           # pre-allocated, says nothing
    assert list(df.columns) == ["query"]       # and nothing was genotyped


# --------------------------------------------------------------------------
# 3. the unfiltered matrix is written
# --------------------------------------------------------------------------

def test_full_matrix_is_written_and_keeps_monomorphic_positions(tmp_path):
    """variant_matrix.csv keeps only polymorphic complete-case positions, so an
    identity computed over a FIXED position set cannot be built from it: the
    numerator lands on the retained subset while the denominator is the whole
    set. That mismatch is what made the manuscript's published per-sample
    identities 36% of their size on the set they were measured on."""
    import pandas as pd
    one_diff = hsp(1, ANCHOR, ANCHOR[:-1] + "A")   # differs only at position 40
    same = hsp(1, ANCHOR, ANCHOR)
    run([hit("X1.1", "Cuscuta", "alpha", [one_diff]),
         hit("X2.1", "Cuscuta", "beta", [same])], output_dir=tmp_path)

    full = pd.read_csv(tmp_path / "genotype_matrix_full.csv", index_col=0)
    var = pd.read_csv(tmp_path / "variant_matrix.csv", index_col=0)

    assert len(full) == len(ANCHOR), "full matrix must span the anchor frame"
    assert len(var) < len(full), "variant matrix is the filtered subset"
    assert len(var) == 1, "only position 40 is polymorphic here"


# --------------------------------------------------------------------------
# 4. opt-in: cell-for-cell reproduction of the manuscript's matrix
# --------------------------------------------------------------------------

REPRO_JSON = Path(__file__).resolve().parent / "data" / "reference_panel_blast.json"
REPRO_MATRIX = Path(__file__).resolve().parent / "data" / "authoritative_matrix.csv"
REPRO_ANCHOR = Path(__file__).resolve().parent / "data" / "query_anchor_MN866891.fa"


@pytest.mark.skipif(not (REPRO_JSON.exists() and REPRO_MATRIX.exists()
                         and REPRO_ANCHOR.exists()),
                    reason="reference-panel fixtures not present "
                           "(see tests/data/README.md for where to fetch them)")
def test_reproduces_the_manuscript_reference_matrix():
    """With the archived reference-panel BLAST JSON in place, this tool's parse
    must equal the matrix the manuscript's reference-side numbers rest on, cell
    for cell. This is the claim the code release makes; it should be checkable
    rather than asserted.

    The target is `authoritative_matrix.csv` — the reference panel parsed with
    first-seen HSP precedence and min_alignment_length=10, which is what this
    tool does and what the manuscript's numbers were brought onto. It is NOT
    the superseded 2025 matrix (`app_genotype_dataframe.csv`): that one was
    built by a notebook taking the LAST HSP to cover a position, and differs
    from this tool in 11,571 of 4,358,531 cells (0.27%). Reproducing the
    superseded matrix would mean the released tool had the old semantics;
    see tests/data/README.md."""
    import pandas as pd
    anchor = "".join(l.strip() for l in REPRO_ANCHOR.open()
                     if not l.startswith(">"))
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        out = cucp_blast.process_blast_results(
            REPRO_JSON.read_text(), anchor, ["anchor"], run_iqtree=False,
            output_dir=td)
        assert out["status"] == "success"
        produced = pd.read_csv(Path(td) / "genotype_matrix_full.csv", index_col=0)
    published = pd.read_csv(REPRO_MATRIX, index_col=0)

    # The archived matrix was written with spaces in the sample names
    # ("Cuscuta australis (MN866891.1)"); this tool writes underscores. The
    # convention differs, the identity of the column does not.
    import re as _re
    norm = lambda c: _re.sub(r"[ _]+", "_", str(c)).strip("_")
    published.columns = [norm(c) for c in published.columns]
    produced.columns = [norm(c) for c in produced.columns]

    assert set(published.columns) == set(produced.columns), (
        f"column sets differ: only in published "
        f"{sorted(set(published.columns) - set(produced.columns))}; "
        f"only in produced "
        f"{sorted(set(produced.columns) - set(published.columns))}")
    idx = published.index.intersection(produced.index)
    assert len(idx) == len(published.index), (
        f"produced matrix covers {len(idx)} of the published "
        f"{len(published.index)} positions")

    # Compare EVERY cell, including the ones missing on one side. Restricting
    # to `a.notna() & b.notna()` skips 13% of the frame and, with it, every
    # disagreement about which positions were called at all — which is exactly
    # the shape of the regression this test exists to catch. A matrix with 60%
    # of a column blanked passes the both-non-null form.
    total = mismatched = missing_only = 0
    worst = {}
    for c in published.columns:
        a, b = published.loc[idx, c], produced.loc[idx, c]
        total += len(idx)
        both = a.notna() & b.notna()
        value_diff = int((a[both] != b[both]).sum())
        null_diff = int((a.isna() != b.isna()).sum())
        mismatched += value_diff
        missing_only += null_diff
        if value_diff or null_diff:
            worst[c] = (value_diff, null_diff)
    assert mismatched == 0 and missing_only == 0, (
        f"{mismatched} differing calls and {missing_only} differing "
        f"missing/called states out of {total} cells; worst columns "
        f"{sorted(worst.items(), key=lambda kv: -sum(kv[1]))[:5]}")
    print(f"\nreproduced the published reference matrix: "
          f"{total} cells compared (values and missingness), 0 mismatched")
