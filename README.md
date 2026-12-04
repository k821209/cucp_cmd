# CUCP BLAST Command-Line Tool

A standalone command-line tool for running BLAST analysis and phylogenetic tree construction for Cuscuta (dodder) comparative phylogenomics.

## Data

The 24 chloroplast genome assemblies generated in the CUCP study are archived on
Zenodo, not stored in this repository, so there is a single authoritative copy:

**https://doi.org/10.5281/zenodo.20784694**

The archive (`CUCP_deposition_data.tar.gz`) contains:

| File | Contents |
|---|---|
| `CUCP_this_study_plastome_assemblies_24.fasta` | all 24 assemblies (50 scaffolds); headers carry sample / KAS-id / length / provenance |
| `PSU001_Cuscuta_rostrata_plastome.fasta` | standalone *C. rostrata* PSU001 (79,073 bp, single contig) |
| `MANIFEST.tsv` | per-sample accession, country, CUCP-identified species, scaffold count, total bp |

These are **uncurated GetOrganelle assemblies** (some multi-scaffold), not
gene-annotated GenBank records. Raw reads for the Korean field samples are in the
Korean BioData Station (https://kbds.re.kr/) under the KAS accessions listed in
the manuscript's Supplementary Table S1.

The curated reference panels used by `cucp_blast.py` ARE tracked here, in `ref/`.

## Installation

```bash
# Create conda environment with all dependencies
conda create -n cucp python=3.11 -y
conda activate cucp

# Install BLAST+ and IQ-TREE from bioconda
conda install -c bioconda blast iqtree -y

# Install Python dependencies
pip install -r requirements.txt
```

## How It Works

1. **Merge sequences**: Reference and sample sequences are merged into a single FASTA file
2. **Create BLAST database**: A BLAST database is created from the merged sequences
3. **Run BLAST**: Align all sequences against the first sequence in the reference file
4. **Extract variants**: Genotype positions are mapped onto the first sequence of reference.fa (the anchor). Two rules decide what a position's genotype is:
   - An HSP shorter than `--min-alignment-length` (default **10 bp**) is skipped.
   - When several HSPs of the same subject cover one position, the **first** one encountered sets the call; later ones do not overwrite it.
   The full anchor-frame matrix is written to `genotype_matrix_full.csv`; the polymorphic, complete-case subset of it is written to `variant_matrix.csv`.
5. **Build tree** (optional): IQ-TREE constructs a phylogenetic tree from the variant alignment

## Usage

### Single Sample Analysis

```bash
# With explicit sample name
python cucp_blast.py -r reference.fa -q query.fa -o results/ -n "Cuscuta_sample1"

# Name derived from filename (will use "query" as sample name)
python cucp_blast.py -r reference.fa -q query.fa -o results/
```

### Multiple Samples Analysis

```bash
# Multiple samples with explicit names
python cucp_blast.py -r reference.fa \
  -q sample1.fa sample2.fa sample3.fa \
  -o results/ \
  -n "Sample_A" "Sample_B" "Sample_C"

# Multiple samples with names derived from filenames
python cucp_blast.py -r reference.fa \
  -q sample1.fa sample2.fa sample3.fa \
  -o results/
# Names will be: sample1, sample2, sample3
```

### Multi-Sample FASTA (one file, multiple complete genomes)

Use `-m` / `--multi-sample` when a single FASTA file contains multiple complete cp genomes and each sequence should be treated as a separate sample. Sample names are automatically derived from FASTA headers (`Genus_species_(Accession)`).

```bash
# Each sequence in the file becomes its own sample
python cucp_blast.py -r reference.fa -q all_genomes.fa -o results/ -m

# With tree construction
python cucp_blast.py -r reference.fa -q all_genomes.fa -o results/ -m --run-iqtree
```

### With Phylogenetic Tree Construction

```bash
python cucp_blast.py -r reference.fa -q query.fa -o results/ --run-iqtree
```

### Full Options

```bash
python cucp_blast.py \
  --reference reference.fa \
  --query sample1.fa sample2.fa \
  --output results/ \
  --name "Sample_A" "Sample_B" \
  --multi-sample \
  --run-iqtree \
  --work-dir /tmp/work
```

## Arguments

| Argument | Short | Required | Description |
|----------|-------|----------|-------------|
| `--reference` | `-r` | Yes | Path to reference FASTA file (first sequence used as anchoring base) |
| `--query` | `-q` | Yes | Path to query FASTA file(s). Multiple files = multiple samples |
| `--output` | `-o` | Yes | Output directory for results |
| `--name` | `-n` | No | Sample name(s). Must match number of query files. If not provided, names are derived from filenames. Ignored in `--multi-sample` mode |
| `--multi-sample` | `-m` | No | Treat each sequence in a query FASTA as a separate sample (each sequence = one complete cp genome) |
| `--run-iqtree` | | No | Run IQ-TREE for phylogenetic tree construction |
| `--min-alignment-length` | | No | Minimum BLAST HSP length kept when reading genotypes. Default **10**, the value the CUCP manuscript's genotype matrix was built with |
| `--work-dir` | `-w` | No | Working directory for intermediate files |

### Input Modes

**Default mode** (without `-m`): Each query file can contain multiple sequences (contigs/scaffolds). All sequences within a single file are treated as belonging to the **same sample** and will be merged into one column in the output matrix.

```bash
# Multiple contigs from scaffold files → one sample
cat scaffold1.fa scaffold2.fa scaffold3.fa > my_sample.fa
python cucp_blast.py -r reference.fa -q my_sample.fa -o results/ -n "My_Sample"
```

**Multi-sample mode** (`-m`): Each sequence in the FASTA file is treated as a **separate sample** with its own complete cp genome. Sample names are derived from FASTA headers automatically.

```bash
# One file with 50 complete cp genomes → 50 separate samples
python cucp_blast.py -r reference.fa -q all_genomes.fa -o results/ -m
```

## Output Files

The tool generates the following output files:

**Generated by a run that finds variable positions:**
- `genotype_matrix_full.csv` - Genotype calls at **every** anchor position, unfiltered
- `column_roles.json` - which columns are panel references, which are samples, and which is the anchor
- `variant_matrix.csv` - The polymorphic, complete-case subset of the above
- `alignment.fasta` - Multiple sequence alignment in FASTA format
- `clustermap.png` - Identity-based hierarchical clustering heatmap

The first two are written before any filtering. The rest need at least one
position that survives the polymorphic, complete-case filter; a run that
filters down to nothing stops after the full matrix, and the closing summary
lists the files that were actually written.

### Which matrix to compute an identity from

Use `genotype_matrix_full.csv`, not `variant_matrix.csv`, whenever the
denominator is a **fixed set of positions**.

`variant_matrix.csv` keeps a position only if it is polymorphic *and* called in
every column of the run. Two consequences:

- Its positions are a **subset** of the anchor frame. Counting mismatches on
  that subset and dividing by the size of a larger fixed set understates every
  distance by the ratio of the two — for the *Cuscuta* reference panel, 14,358
  against 39,705, so distances come out at 36% of their size.
- Which positions survive depends on **which other samples shared the run**: a
  single sample with a gap at a position removes that position for everyone. A
  per-sample identity read off this file is therefore not a function of that
  sample alone.

Neither shows up as an error — the file is well formed and the numbers look
plausible — so the choice of matrix has to be made deliberately.

**With `--run-iqtree`:**
- `phylogenetic_tree.nwk` - Newick format tree file
- `phylogenetic_tree.png` - Tree visualization

## Examples

### Single Sample with CP Genome Reference

```bash
python cucp_blast.py \
  -r ref/ref_250905_nocassytha_noam711639.fa \
  -q my_sample.fa \
  -o output/ \
  -n "Cuscuta_japonica_Korea" \
  --run-iqtree
```

### Multiple Samples

```bash
python cucp_blast.py \
  -r ref/ref_250905_nocassytha_noam711639.fa \
  -q sample_korea.fa sample_japan.fa sample_china.fa \
  -o output/ \
  -n "C_japonica_Korea" "C_japonica_Japan" "C_chinensis_China" \
  --run-iqtree
```

### Multi-Sample FASTA (complete cp genomes in one file)

```bash
# Each sequence in the file is analyzed as a separate sample
python cucp_blast.py \
  -r ref/ref_250905_nocassytha_noam711639.fa \
  -q Cuscuta_cp_genomes.fa \
  -o output/ \
  -m --run-iqtree
```

### Batch Analysis (names from filenames)

```bash
# Analyze all .fa files in a directory
python cucp_blast.py \
  -r ref/ref_250905_nocassytha_noam711639.fa \
  -q samples/*.fa \
  -o batch_results/
```

## Reference Databases

Reference databases are located in the `ref/` directory.

### Included Reference

| File | Description |
|------|-------------|
| `ref/ref_250905_nocassytha_noam711639.fa` | CP genome reference (without Cassytha, recommended for most analyses) |

### Additional References (from CUCP web application)

Additional reference databases can be obtained from the main CUCP project (`blast/data/`):

| File | Description |
|------|-------------|
| `ref_250905_noam711639.fa` | CP genome reference (with Cassytha) |
| `ref_trnlf_250904_costea_2025.fa` | trnL-F reference database (Costea 2025 expanded) |

## Preparing a Custom Reference File

The **first sequence** in your reference file is used as the anchoring sequence for genotype position mapping. All other sequences will be aligned against this first sequence.

### Reference File Format

```
>Accession Genus species description
ATGCATGCATGC...
```

Example:
```
>AM711640.1 Cuscuta reflexa complete chloroplast genome
ATGCATGCATGC...
>MN866891.1 Cuscuta australis chloroplast complete genome
ATGCATGCATGC...
```

The tool parses headers and outputs sample names as `Genus_species_(Accession)`:
- `>AM711640.1 Cuscuta reflexa ...` → `Cuscuta_reflexa_(AM711640.1)`

### Guidelines

1. **First sequence = Anchoring sequence**: Place your best quality, complete sequence first. This sequence defines the coordinate system for all variant positions.

2. **Sequence requirements**:
   - All sequences should be the same genomic region (e.g., complete chloroplast genome or trnL-F region)
   - The anchoring sequence should be complete without gaps
   - Use consistent naming format: `>Accession Species_name additional_info`

3. **Example**: Creating a custom reference from NCBI sequences

```bash
# Download sequences and concatenate (anchoring sequence first)
cat anchoring_sequence.fa other_references.fa > my_reference.fa

# Verify the first sequence
head -2 my_reference.fa
```

4. **Recommended anchoring sequences**:
   - For CP genome analysis: Use a well-annotated complete chloroplast genome (e.g., *Cuscuta australis* MN866891.1)
   - For trnL-F analysis: Use a high-quality trnL-F sequence from a closely related species

## Expected results

A worked example you can run end to end, to check an installation against known
output. It needs one file that is not in this repository: the *Cuscuta rostrata*
PSU001 plastome, available as a standalone FASTA in the Zenodo archive
(doi:10.5281/zenodo.20784694). Everything else ships here.

```bash
# 1. sequences -> genotype matrix
#    The archive file is named PSU001_Cuscuta_rostrata_plastome.fasta; -n sets
#    the sample name, which otherwise defaults to the file stem.
python cucp_blast.py \
    -r ref/ref_260528_nocassytha_noam711639_with_genbank_id.fa \
    -q PSU001_Cuscuta_rostrata_plastome.fasta \
    -n Cuscuta_rostrata_PSU001 \
    -o output

# 2. reference panel: canonical set, distributions, threshold, leave-one-out
python canonical/cucp_canonical.py --matrix output/genotype_matrix_full.csv --out canonical_out

# 3. the query's species call and confidence tier
python canonical/score_queries.py --blast-json output/work/blast_results.txt_1.json --out scored.csv
```

Step 1 takes about 13 s on a laptop and reports `Query length: 85263`,
`Variant positions: 15323`, `Samples analyzed: 59`.

Step 2 prints:

```
reference panel  58 records from output/column_roles.json
matrix        85263 positions x 60 columns
references    54  (excluded 0 of 8 known mislabels, the rest are not in this panel)
canonical set 39705 positions (46.6% of the anchor frame)
reference pairs  intra 86  inter 167  across 5 multi-accession species
  intra 0.9762-1.0000   inter 0.8558-0.9703   classical gap +0.0059
  floor japonica     0.9970  (step 0.0055, n=13 accessions, 78 pairs)
threshold     0.9970
LOO           23/23 correct (every accession of the 5 multi-accession species; ...)
queries       1  (Tier1 0, Tier2 0, Tier3 1)
```

`column_roles.json` is written by step 1 and records which columns are panel
references and which are samples under test. Steps 2 and 3 read it
automatically. If you analyse a BLAST JSON that has no such file beside it,
pass `--reference-fasta` with the panel instead — otherwise panel membership
is guessed from column labels, and a query whose FASTA header happens to read
like a GenBank record is counted as a reference.

Step 3 writes `scored.csv`:

| sample | top-1 reference | species | IBS₁ | top-2 reference | IBS₂ | gap | tier |
|---|---|---|---:|---|---:|---:|---:|
| Cuscuta_rostrata_PSU001 | Cuscuta_gronovii_(PQ165172.1) | gronovii | 0.996852 | Cuscuta_cephalanthi_(PQ165169.1) | 0.991462 | 0.005390 | 3 |

*C. rostrata* has no reference in this panel, so its nearest match is its sister
species *C. gronovii*, just below the 0.9970 threshold. Tier 3 is the rule
behaving as intended: it withholds a high-confidence call rather than forcing
the query onto the nearest available species.

### What should match exactly, and what depends on your BLAST

These came out the same on both BLAST+ builds we have checked (2.5.0 and
2.16.0), and are the values to check an installation against:

- the canonical position set, **39,705** positions, and its share of the anchor
  frame, **46.6%**
- the derived threshold, **0.9970** (0.9970028964 at full precision)
- the leave-one-out result, **23/23**
- the intra-specific range, **0.9762–1.0000**

Per-query IBS values, confidence gaps and tiers were bit-identical across three
independent BLAST+ 2.16.0 runs whose databases held 1, 4 and 24 query sequences,
so they do not depend on what else is in the run. We have not re-scored the
queries under 2.5.0, so treat the per-query digits beyond the fourth decimal as
build-specific in the same way as the two figures below.

Two figures in the step-2 output do depend on which BLAST+ build you have. BLAST
is deterministic — the same version on the same input gives byte-identical
output, checked — but different versions return slightly different gapped
alignments, which moves the extremes of the reference-to-reference
distributions. On BLAST+ 2.16.0 the classical barcoding gap reads **+0.0059**
and the within-*C. japonica* empty interval **0.0055**; the CUCP paper reports
**+0.0060** and **0.0061**, computed on BLAST+ 2.5.0. The difference is 2,686 of
3,993,264 reference calls, or 0.067%. Nothing in the species-assignment
machinery is affected.

## Tests

```bash
python -m pytest tests/ -v
```

Seven fast tests build small synthetic BLAST JSONs and lock down the parsing
decisions that determine whether this tool's matrix is the same object as the
one the manuscript's numbers were computed on: the `--min-alignment-length`
default, that a short HSP is kept at that default and dropped when the cut is
raised, first-seen HSP precedence, a complete anchor column, and that the
unfiltered matrix is written even on a run where nothing survives the filter.

An eighth test is opt-in and checks the whole reference panel against the
archived expected matrix — every cell, comparing both the base called and
whether a base was called at all, since a disagreement about coverage is the
shape the regression it guards against actually took. With the fixtures in
place it reports **5,030,517 cells compared (values and missingness), 0
mismatched**. Those fixtures are about 40 MB and are not public yet; see
`tests/data/README.md`. The test skips without them, and the "Expected
results" section above is the end-to-end check that needs only this
repository plus one file from the Zenodo archive.
