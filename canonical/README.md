# Canonical analysis — reproducing the manuscript's numbers

`cucp_blast.py` in the parent directory turns sequences into a genotype matrix.
These two scripts are the analysis performed on that matrix in the CUCP
manuscript: the canonical position set, the identity distributions, the
threshold, the leave-one-out check, and the per-query species call with its
confidence tier.

Nothing here carries a hardcoded threshold. The threshold is **derived** from
the reference panel every run, so a panel that gains or loses accessions yields
its own threshold rather than inheriting the manuscript's.

## The steps

1. **Canonical position set** — positions called in every reference accession
   of the panel. For the 54-accession *Cuscuta* panel this is 39,705 positions,
   46.6% of the 85,263-bp *C. australis* MN866891.1 anchor frame.
2. **Pairwise Identity-by-State** among reference accessions of the
   multi-accession species, split into intra- and inter-specific.
3. **Threshold** — within each species with at least 10 reference accessions,
   the sorted intra-specific identities are scanned for the largest single step;
   the lowest value above that step is that species' core floor. The threshold
   is the lowest core floor across those species. On the manuscript's panel:
   0.9970.
4. **Leave-one-out** — each reference of a multi-accession species is held out
   and re-assigned by top-1 identity against the whole remaining panel.
5. **Query assignment** — top-1 and top-2 (best different species), the
   confidence gap between them, and a tier:
   - **Tier 1** — identity at or above the threshold *and* confidence gap at
     least 0.005.
   - **Tier 2** — clears the threshold, but the gap is under 0.005 or the
     nearest reference is a different species.
   - **Tier 3** — below the threshold. No species-level call. A query whose
     species is absent from the panel is expected to land here.

## Running them

```bash
# reference-panel analysis: canonical set, distributions, threshold, LOO
python cucp_canonical.py --blast-json <run>/work/blast_results.txt_1.json \
                         --out results/

# or from a genotype matrix already on disk
python cucp_canonical.py --matrix genotype_matrix_full.csv --out results/

# per-query species calls and tiers
python score_queries.py --blast-json <run>/work/blast_results.txt_1.json \
                        --out scored.csv
```

Pass `--matrix genotype_matrix_full.csv`, not `variant_matrix.csv` — see
"Which matrix to compute an identity from" in the parent README for why the
filtered file cannot carry a fixed-denominator identity.

`--min-alignment-length` defaults to 10 in both scripts, matching
`cucp_blast.py`.
