# Test fixtures

The fast tests in `tests/test_genotype_parsing.py` need nothing from this
directory — they build small synthetic BLAST JSONs inline.

One test is **opt-in** and skips unless all three files below are present:
`test_reproduces_the_manuscript_reference_matrix`. It checks, cell for cell,
that this tool's genotype matrix equals the one the CUCP manuscript's
reference-side numbers rest on.

| file | what it is |
|---|---|
| `reference_panel_blast.json` | `blastn -outfmt 15` of the *C. australis* MN866891.1 anchor against the 58-sequence reference panel (54 *Cuscuta* + 4 outgroups) |
| `query_anchor_MN866891.fa` | the anchor, 85,263 bp |
| `authoritative_matrix.csv` | the expected genotype matrix, 85,263 positions x 59 columns |

All three are in the Zenodo archive for the manuscript. They are not committed
here: together they are about 40 MB, and the repository is the tool, not the
data.

With them in place the test reports **4,358,531 cells compared, 0 mismatched**.

## Which matrix is the target, and why it matters

`authoritative_matrix.csv` is the reference panel parsed with **first-seen** HSP
precedence and `--min-alignment-length 10`.

The Zenodo archive also contains `app_genotype_dataframe.csv`, a **superseded**
2025 matrix of the same panel. Do not use it as the expected value: it was
produced by a notebook that took the **last** HSP to cover a position, and it
differs from this tool in 11,571 of 4,358,531 cells (0.27%). A test that passed
against that file would be asserting that the released tool still has the old
semantics.
