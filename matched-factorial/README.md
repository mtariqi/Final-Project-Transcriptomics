# Matched factorial extension

This experiment extends [v1.1.0](https://doi.org/10.5281/zenodo.25878420). It uses the Bottomly counts and phenotype table in [data/raw](../data/raw/). The pilot reuses blocks 1 and 2. The 960 production fits already include them.

## Verify saved results

From this directory run python3 verify.py with pandas, NumPy, SciPy and Matplotlib installed. This reproduces Figure 5 in the Figures directory, recomputed.csv and cell_means.csv. It compares all 960 saved evaluations against their factorial grid, rank, retained gene counts and discovery arithmetic. It checks all summary statistics against paired_contrasts.csv. It cannot verify gene identities or replay the original warnings. See audit.txt for the recorded run.

## Refit in a fresh copy

Use a fresh checkout of this repository. From matched-factorial, rename results to results_saved to preserve the original results. Install the versions in results/matched_factorial_v2/production/session.txt. Run from the copy in Bash.

```bash
set -e
cp ../data/raw/bottomly_{count_table,phenodata}.txt .
mkdir -p data/processed
Rscript -e 'y=read.delim("bottomly_count_table.txt",row.names=1,check.names=FALSE);p=read.table("bottomly_phenodata.txt",header=TRUE,row.names=1);stopifnot(identical(colnames(y),rownames(p)));saveRDS(list(counts=as.matrix(y[rowSums(y)>=10,]),pheno=p),"data/processed/bottomly_filtered.rds")'
s=scripts/matched_factorial
Rscript "$s/00_prepare_bottomly.R"
a=data/matched_factorial/bottomly_counts.tsv
b=data/matched_factorial/bottomly_metadata.csv
Rscript "$s/01_matched_factorial_v2.R" "$a" "$b" production > production.log 2>&1
Rscript "$s/02_summarize_factorial_v2.R" production
Rscript "$s/05_four_cell_simulation_audit.R" "$a" "$b"
```

The included production_checked folder is a separate reconstruction using 06_production_audit.R with the same two arguments as script 05. It uses edgeR 4.4.2 and a private TMM helper. The production run used edgeR 5.0.0. The two-block pilot overlaps production and is counted once. Archive the extension separately with a persistent identifier before final submission.

## Interpretation and checks

Within each block, four matrices share the 3,000-gene panel, 300 treatment targets, signed log2 effects of magnitude 0.8, batch coefficients, library factors and Gaussian draws. Latent correlation has magnitude 0 or 0.5 with random signs. The interaction is the change in the allocation contrast from 0 to 0.5. Each interval uses 30 paired contrasts and a t critical value with 29 degrees of freedom. CSV estimates are proportions. The plot uses percentage points.

The original two-block audit recorded 88 TMM warnings with finite positive factors. In a separate reconstruction, restricting each TMM comparison to positive pairs while holding library totals and reference fixed reproduced all 120 sets of factors within 1e-12. Production used default TMM for edgeR and voom. DESeq2 retained native normalization. This check does not identify every original warning or verify gene-level calls.

[Cell means](cell_means.csv) · [Arithmetic audit](audit.txt) · [Normalization diagnostics](production_checked/normalization_diagnostics.csv) · [Production software](results/matched_factorial_v2/production/session.txt)
