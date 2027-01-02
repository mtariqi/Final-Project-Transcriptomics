<div align="center">

# Beyond Independence
### Re-evaluating RNA-seq Differential Expression Methods

**Simulation realism · False-discovery control · Batch confounding · Reproducible bioinformatics**

[![R](https://img.shields.io/badge/R-4.6.2-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![Bioconductor](https://img.shields.io/badge/Bioconductor-3.24-168A91)](https://bioconductor.org/)
[![Python](https://img.shields.io/badge/Python-3.14.4-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Ubuntu](https://img.shields.io/badge/Ubuntu-26.04-E95420?logo=ubuntu&logoColor=white)](https://ubuntu.com/)
[![Recorded audit](https://img.shields.io/badge/Recorded_audit-PASS-228833)](tables/reviewer_validation/final_audit/audit_summary.csv)
[![Evaluations](https://img.shields.io/badge/Production_evaluations-4152-123047)](reports/submission/FINAL_RESEARCH_SUMMARY.md)
[![Original study](https://img.shields.io/badge/Original_study-Li_et_al._2022-555555)](https://doi.org/10.1371/journal.pone.0264246)
[![Zenodo](https://zenodo.org/badge/DOI/10.5281/zenodo.25878420.svg)](https://zenodo.org/records/25878420)

**Original BINF-6430 course project:** Md Tariqul Islam and Magali Eisik  
**Research extension:** The draft manuscript has a separate contributor list pending author approval.  

Northeastern University · BINF-6430 Transcriptomics · Fall 2026

</div>

> **What the benchmark shows.** Batch imbalance helped rank S2 datasets by extreme-event risk. The 15% ridge alert flagged only rank-deficient designs and missed every full-rank event. The probability estimates require independent validation.
>
> [Matched factorial results](#matched-factorial-experiment) · [Run the risk analysis](#reproduce-the-risk-extension) · [Check the repository](#repository-checks) · [Browse the 17 original figures](#figures) · [Release checklist](RELEASE_CHECKLIST.md)

The badges describe recorded environments and audit results. The risk extension has its own R environment and audit.

## Contents
- [Overview](#overview)
- [Objectives](#objectives)
- [Data and design](#data-and-design)
- [Methods](#methods)
- [Benchmark results](#benchmark-results)
- [Matched factorial experiment](#matched-factorial-experiment)
- [S2 risk extension](#s2-risk-extension)
- [Reproduce the risk extension](#reproduce-the-risk-extension)
- [Reproduce the full benchmark](#reproduce-the-full-benchmark)
- [Figures](#figures)
- [Limitations](#limitations)
- [Provenance and citation](#provenance-and-citation)

## Overview
This project reproduces selected findings from Li et al. (2022) using Bottomly mouse-striatum RNA-seq data and extends the benchmark to independent negative-binomial simulations (S1), empirical binomial-thinning simulations (S2), batch adjustment and simulation-defined extreme false-discovery events. Historical HPC reproduction is distinct from the four-method local extension.

| Simulated datasets | Primary method evaluations | Additional batch-adjusted evaluations | Reported metric checks | Required audit failures |
|---:|---:|---:|---:|---:|
| 750 | 3,000 | 1,152 | 53,976 | 0 |

**Main finding:** No single method dominates FDR, power and discrimination. Experimental design and simulation assumptions materially influence interpretation. The event labels describe performance within these simulations.

## Objectives
The seven retrospective expectations were: (H1) approximate reproduction of published discovery counts; (H2) greater power with more replication; (H3) challenging error behavior under empirical simulation; (H4) real-data precision changes with batch adjustment; (H5) association of baseline and batch imbalance with FDP; (H6) consistent improvement of FDR and power after adjustment; and (H7) reduction in extreme FDP events. H6 was not supported, and H7 differed by unit of analysis. None was preregistered.

## Data and design
The reference matrix contained 11,870 genes and 21 samples (10 C57BL/6J, 11 DBA/2J). Three batches each contained seven samples:

| Strain | Batch 4 | Batch 6 | Batch 7 | Total |
|---|---:|---:|---:|---:|
| B6 | 3 | 4 | 3 | 10 |
| D2 | 4 | 3 | 4 | 11 |

| Simulator | Samples per group | Injected DE fraction | Scenarios | Replicates/scenario | Datasets |
|---|---|---|---:|---:|---:|
| S1: independent NB | 3, 6, 12 | 5%, 10%, 25% | 9 | 50 | 450 |
| S2: empirical thinning | 3, 5 | 5%, 10%, 25% | 6 | 50 | 300 |

S1 sampled 10,000 genes using D2-calibrated negative-binomial means, dispersion and effective library sizes, with injected log2 fold changes of ±1. S2 sampled distinct D2 libraries without replacement within each dataset, assigned them randomly to balanced groups without batch stratification and introduced normally distributed effects (SD 0.8) by binomial thinning. S2 preserves aspects of empirical dependence but does not eliminate pre-existing group differences. **Injected labels are not exhaustive biological truth.**

## Methods
Four differential-expression approaches were evaluated: DESeq2 (median-ratio normalization, NB Wald test), edgeR GLM-LRT (TMM, NB likelihood ratio), edgeR QL (TMM, quasi-likelihood F-test) and limma-voom (TMM, precision-weighted moderated linear modeling). The common gene filter was total count ≥10; discoveries used BH-adjusted p ≤0.05. Unadjusted design: `~ group`; adjusted sensitivity design: `~ batch + group` when full rank.

For each evaluation, `FDP = FP / max(TP + FP, 1)`. Empirical FDR is the mean FDP across simulated datasets. Overall TPR includes injected genes removed by filtering; conditional TPR does not. AUROC was calculated using available finite gene-level scores. Monte Carlo intervals are conditional on the simulation generator and reference pool and are not multiplicity-adjusted.

### Analysis architecture

```mermaid
flowchart TD
    A[Bottomly counts and metadata] --> B[Validate design and gene identifiers]
    B --> C[Real-data DE and precision diagnostics]
    B --> D[Calibrate S1 and S2]
    D --> E[Generate 750 datasets]
    E --> F[Common gene filter and four DE methods]
    F --> G[3000 primary evaluations]
    G --> H[Monte Carlo summaries and realism diagnostics]
    E --> I[S2 design rank audit]
    I --> J[288 eligible datasets]
    I --> K[12 rank-deficient exclusions]
    J --> L[1152 batch-adjusted evaluations]
    H --> M[Paired sensitivity and publication integration]
    L --> M
    C --> M
    M --> N[Checkpoint and metric audit]
    H --> P[300 S2 datasets with unadjusted outcomes]
    P --> Q[Nested validation and held-out predictions]
    Q --> R[Separate risk audit]
    N --> O[Publication checksums and submission archive]
```

## Benchmark results
### Real-data batch adjustment
| Method | Unadjusted | Adjusted | Shared | Increase |
|---|---:|---:|---:|---:|
| DESeq2 | 1,311 | 1,943 | 1,305 | 48.21% |
| edgeR GLM-LRT | 1,307 | 2,088 | 1,307 | 59.76% |
| edgeR QL | 1,145 | 1,908 | 1,144 | 66.64% |
| limma-voom | 1,017 | 1,785 | 1,016 | 75.52% |

More discoveries do not establish improved biological accuracy. Precision diagnostics suggest lower residual variance and standard errors after adjustment.

### Primary simulation benchmark
Equal weighting across 15 scenarios; 750 datasets per method. Parentheses indicate approximate 95% Monte Carlo intervals for FDR and overall power.

| Method | Empirical FDR | Overall power | AUROC |
|---|---:|---:|---:|
| DESeq2 | 7.08% (6.31–7.84) | 51.98% (51.77–52.18) | 0.8757 |
| edgeR GLM-LRT | 8.84% (8.10–9.57) | **55.07%** (54.83–55.31) | **0.8857** |
| edgeR QL | 5.46% (4.81–6.11) | 50.97% (50.71–51.23) | 0.8840 |
| limma-voom | **4.72%** (4.07–5.36) | 49.20% (48.94–49.46) | 0.8789 |

The edgeR QL and limma-voom intervals include the nominal 5% FDR level; this is not proof of universal FDR control. The pooled estimand weights S1 at 60% and S2 at 40% because there are nine and six scenarios respectively.

[Full benchmark table](tables/publication/Table_03_benchmark_performance.csv)

### Extreme FDP and paired batch sensitivity

S1: 0/450 datasets had any method FDP >0.50. S2: 22/300 did, and 11/300 had all four methods above 0.50. The maximum reported FDP was 0.158 in S1 and 0.908 in S2. Twelve S2 datasets had rank-deficient adjusted designs; the 288 eligible datasets contributed 1,152 adjusted evaluations.

| Method | Adjusted minus unadjusted FDR (pp) | Overall power (pp) | AUROC change |
|---|---:|---:|---:|
| DESeq2 | −0.22 | −2.86 | −0.00993 |
| edgeR GLM-LRT | +3.37 | +2.24 | −0.00531 |
| edgeR QL | +2.28 | +2.08 | −0.00658 |
| limma-voom | +2.78 | +2.96 | −0.00400 |

Changes are equal-scenario means of paired differences. FDR and power changes use percentage points (pp). [Paired estimates and Monte Carlo intervals](tables/reviewer_validation/S2_batch_sensitivity/production/pooled_equal_scenario_paired_differences.csv)

In the paired eligible subset, method-level extreme evaluations declined from 31 to 17, while datasets with at least one extreme method declined from 10 to 9. Method evaluations within a dataset are correlated.

<details>
<summary>Eligibility by scenario and extreme-event transitions</summary>

### 4. Paired batch-adjustment sensitivity

Of 300 S2 datasets, 288 were eligible and 12 were rank deficient. The latter were excluded from paired adjusted comparisons, not from the original benchmark.

| n per group | DE fraction | Eligible | Excluded |
|---:|---:|---:|---:|
| 3 | 5% | 44 | 6 |
| 3 | 10% | 48 | 2 |
| 3 | 25% | 46 | 4 |
| 5 | 5% | 50 | 0 |
| 5 | 10% | 50 | 0 |
| 5 | 25% | 50 | 0 |
| Total | | 288 | 12 |

Equal weighting across six eligible scenarios; changes are adjusted minus unadjusted. FDR and power are percentage points (pp).

| Method | ΔFDR (95% MC interval), pp | ΔOverall power (95% MC interval), pp | ΔAUROC |
|---|---:|---:|---:|
| DESeq2 | −0.22 (−1.94, 1.49) | −2.86 (−3.68, −2.03) | −0.00993 |
| edgeR GLM-LRT | +3.37 (1.74, 5.00) | +2.24 (1.21, 3.27) | −0.00531 |
| edgeR QL | +2.28 (0.76, 3.80) | +2.08 (1.01, 3.14) | −0.00658 |
| limma-voom | +2.78 (1.20, 4.36) | +2.96 (1.87, 4.05) | −0.00400 |

The DESeq2 FDR change is inconclusive. All four pooled AUROC changes have nominal intervals below zero, subject to method-specific available-score definitions. The largest scenario-level FDR increase is approximately 8.01 pp for edgeR GLM-LRT at n=3 and 5% DE.

[Paired estimates](tables/publication/final_integration/Table_02_paired_batch_sensitivity.csv) · [Eligibility](tables/publication/final_integration/Table_03_design_eligibility.csv)

### 5. Extreme FDP transitions among eligible datasets

| Unit | Before | After |
|---|---:|---:|
| DESeq2 evaluations with FDP >50% | 10 | 3 |
| edgeR GLM-LRT | 10 | 9 |
| edgeR QL | 5 | 2 |
| limma-voom | 6 | 3 |
| Total method-level events | 31 | 17 |
| Datasets with any extreme method | 10 | 9 |
| Datasets with all four extreme | 5 | 2 |

Seven dataset-level events resolved, six appeared, three persisted and 272 remained non-extreme. Method-level events within a dataset are correlated. The 31-to-17 reduction is descriptive and must not be interpreted as 14 independent datasets rescued.

[Paired extreme-event table](tables/publication/final_integration/Table_04_extreme_FDP_events.csv)

</details>

## Matched factorial experiment

**How much does batch allocation matter when sample size and effect sizes stay fixed?** In 30 matched blocks we crossed two levels of signed gene dependence with balanced (3:3 in each group) and imbalanced (5:1 versus 1:5) allocation. All designs supported adjustment. The 120 datasets contributed 960 fits, separate from the 4,152 evaluations archived in v1.1.0.

| Method | Mean FDP, unadjusted | Mean FDP, adjusted | Power, adjusted |
|---|---:|---:|---:|
| DESeq2 | +65.49 | +0.32 | −19.52 |
| edgeR LRT | +62.68 | −0.41 | −23.23 |
| edgeR QL | +49.24 | −0.31 | −26.51 |
| limma-voom | +50.14 | −0.47 | −25.62 |

Entries are **imbalanced minus balanced** differences in percentage points, averaged over dependence levels. After adjustment, all four pointwise 95% Monte Carlo intervals for the mean false discovery proportion (FDP) contrast included zero. Power remained lower under imbalance. The dependence results are specific to a signed single-factor model and cannot explain the original S1–S2 comparison on their own.

![Matched contrasts for FDP and power by adjustment status](matched-factorial/Figures/Figure_5.png)

[Reproduce the experiment](matched-factorial/) · [960 evaluations](matched-factorial/results/matched_factorial_v2/production/evaluations.csv) · [48 paired contrasts](matched-factorial/results/matched_factorial_v2/production/paired_contrasts.csv) · [Vector figure](matched-factorial/Figures/Figure_5.pdf)

## S2 risk extension

One S2 dataset was one observation. The binary outcome was whether any of the four unadjusted methods exceeded FDP 0.50. Candidate predictors were samples per group, batch total variation (TV), and additive-design full rank. A depth-two probability regression tree was compared with tuned ridge logistic regression and training-fold prevalence under ten repeats of stratified five-fold cross-validation. Four stratified inner folds selected tree complexity by Brier loss and the ridge penalty by binomial deviance (`lambda.1se`). TV is half the sum of absolute differences in batch proportions between groups. The oracle sensitivity used non-injected truth labels and **must not be used as a deployable predictor**.

| Model | AUROC | Average precision | Brier ↓ |
|---|---:|---:|---:|
| Training-fold prevalence | 0.474 | 0.070 | 0.0680 |
| Probability tree | 0.864 | 0.255 | 0.0539 |
| Tuned ridge | 0.945 | 0.733 | 0.0330 |
| TV-only ridge | 0.954 | 0.775 | 0.0342 |
| Oracle sensitivity | 0.970 | 0.833 | 0.0283 |

The ridge Brier score was 51.5% lower than the prevalence baseline. Repeated CV estimates reuse datasets and do not constitute independent external validation.

| Exploratory ridge band | Extreme events / datasets | Mean predicted risk |
|---|---:|---:|
| <5% | 0/205 | 3.1% |
| 5% to <15% | 10/83 | 7.7% |
| ≥15% | 12/12 | 77.0% |

**Crucial limitation:** The ≥15% alert identified exactly the 12 rank-deficient designs and missed all ten extreme events in full-rank designs. The 12/12 result describes this sample and cannot establish certainty in new datasets. High AUROC does not mean 94.5% classification accuracy.

The scores above average ten repeat-specific estimates. The baseline varies across training folds, so pooled AUROC can differ from 0.5. Alert bands use each dataset’s average held-out prediction. The ridge calibration intercept and slope were 7.34 and 3.85. With only ten full-rank events, inner ridge fits in that sensitivity analysis had six positive cases and generated sparse-class warnings.

[Performance](risk-analysis/results/risk/summary.csv) · [Predictions](risk-analysis/results/risk/primary_heldout.csv) · [Calibration](risk-analysis/results/risk/calibration.csv) · [Allocation matrix](risk-analysis/results/risk/matrix.csv) · [Alerts](risk-analysis/results/risk/alerts.csv) · [Method comparisons](risk-analysis/results/risk/method_means.csv)

## Reproduce the risk extension

Start in a new directory. This workflow uses the archived method metrics and simulation diagnostics. It does not require fitting the original differential-expression models.

```bash
git clone https://github.com/mtariqi/RNAseq-Risk-Benchmarking.git
cd RNAseq-Risk-Benchmarking
git switch --detach v1.1.0
cd risk-analysis
sha256sum -c SHA256SUMS
Rscript -e 'install.packages(c("rpart","glmnet"), repos="https://cloud.r-project.org")'
Rscript scripts/07_risk_analysis.R
Rscript scripts/audit.R
```

Check the distributed files before rerunning. The script overwrites files under `results/risk/` in this working copy. Regenerated PDFs can differ in metadata. The install command uses current packages. The recorded run used R 4.5.0, rpart 4.1.24 and glmnet 4.1-8.

[Analysis](risk-analysis/scripts/07_risk_analysis.R) · [R audit](risk-analysis/scripts/audit.R) · [Audit log](risk-analysis/audit.log) · [Session](risk-analysis/results/risk/sessionInfo.txt) · [Risk figures PDF](risk-analysis/results/risk/figures.pdf)

## Repository checks

Run these checks in a fresh checkout of `main` before regenerating any results. The Python utility requires Python 3.9 or later and is part of the documentation update after v1.1.0. It uses the standard library and writes its report outside the checkout.

```bash
python3 audit_repository.py . --output ../repository_audit.json
(cd risk-analysis && Rscript scripts/audit.R)
```

[Python checks](audit_repository.py) cover local README links, figure files, repeated predictions and risk checksums. The R audit recomputes scores and calibration from saved predictions. The original [benchmark audit](tables/reviewer_validation/final_audit/audit_summary.csv) covers 53,976 metric checks separately.

## Reproduce the full benchmark

Use a separate checkout. The original archive excludes raw simulations and model checkpoints. Steps 3–7 require Bottomly inputs and local configuration. Step 2 documents the earlier course workflow. Step 8 records historical packaging.

### Step 1 — Clone and configure

Start from the parent directory of a fresh working copy. Use the tagged snapshot for analysis and the default branch for the updated documentation.

```bash
git clone https://github.com/mtariqi/RNAseq-Risk-Benchmarking.git
cd RNAseq-Risk-Benchmarking
git switch --detach v1.1.0
```

Recorded production environment: Ubuntu 26.04, R 4.6.2, Bioconductor 3.24, Python 3.14.4. Core R packages: DESeq2 1.54.1, edgeR 5.0.0, limma 4.0.0, BiocParallel 1.48.0, statmod 1.5.2, ggplot2 4.0.5, dplyr 1.2.1, tidyr 1.3.2, patchwork 1.3.2. Python integration requires pandas, numpy and matplotlib.

Inspect [local configuration](config/local.Rprofile), [installer](scripts/00_install_local_environment.R) and [activation script](scripts/00_activate_local_environment.sh) before running. Adapt machine-specific library paths and ensure the Bottomly inputs are available. The environment inventory is not a portable dependency lockfile.

```bash
source scripts/00_activate_local_environment.sh
Rscript scripts/00_install_local_environment.R
python3 -c 'import pandas, numpy, matplotlib'
mkdir -p logs
set -o pipefail
```

### Step 2 — Historical reproduction (HPC workflow)

| Stage | Script |
|---|---|
| Load reference data | [01_load_data.R](scripts/01_load_data.R) |
| Reproduce published results | [02_reproduce_paper.R](scripts/02_reproduce_paper.R) |
| DE method definitions and testing | [03_de_methods.R](scripts/03_de_methods.R), [03b_test_methods.R](scripts/03b_test_methods.R) |
| Simulate independent and empirical counts | [04_simulate_S1.R](scripts/04_simulate_S1.R), [04b_simulate_S2.R](scripts/04b_simulate_S2.R) |
| Run benchmark | [05_run_methods.R](scripts/05_run_methods.R) |
| Real-data comparison | [06_real_data.R](scripts/06_real_data.R) |
| Evaluate results | [07_evaluate.R](scripts/07_evaluate.R) |

Historical scripts and Slurm wrappers may contain Explorer HPC-specific paths. Inspect and adapt them before execution. Do not overwrite historical outputs with local extensions. Script 16 is a historical reviewer audit utility, not the final production audit.

### Step 3 — Validate real data and calibrate simulations

Run from the repository root with the local environment activated. Inspect each script's input requirements before execution; stop if any stage fails.

```bash
Rscript scripts/17_validate_bottomly_design.R
Rscript scripts/18_batch_adjusted_DE.R
Rscript scripts/19_batch_effect_diagnostics.R
Rscript scripts/20_DESeq2_outlier_and_precision.R
Rscript scripts/21_simulation_inventory_and_validation.R
Rscript scripts/22_simulation_calibration.R
```

### Step 4 — Pilot and production simulations

```bash
Rscript scripts/23_generate_local_simulations.R pilot
Rscript scripts/24_benchmark_local_simulations.R pilot 2
Rscript scripts/23_generate_local_simulations.R production
Rscript scripts/24_benchmark_local_simulations.R production 4
```

Use fewer workers if memory is constrained. Pilot and production outputs are separate; pilot evaluations are not included in the 4,152 production count. Checkpoints support compatible reruns; do not edit fitting scripts after generating checkpoints without accounting for provenance checks.

### Step 5 — Statistical evaluation and diagnostics

```bash
Rscript scripts/25_monte_carlo_evaluation.R production
Rscript scripts/26_simulation_realism_diagnostics.R production
Rscript scripts/27_generate_publication_figures.R
```

### Step 6 — Paired batch sensitivity

```bash
Rscript scripts/27b_S2_batch_adjusted_sensitivity.R smoke 2
Rscript scripts/27b_S2_batch_adjusted_sensitivity.R production 4
```

The smoke test is optional for an already validated environment; the production analysis requires the original production datasets and metrics. Review eligibility and failure tables before proceeding.

### Step 7 — Audit and integrate

```bash
Rscript scripts/28_final_reproducibility_audit.R
python3 scripts/29_final_publication_integration.py
```

The audit requires locally generated datasets and checkpoints. A clone containing only tracked summaries is insufficient. Script 28A is a diagnostic utility for historical audit discrepancies, not a mandatory production stage. Script 29 consolidates existing results without refitting.

### Step 8 — Package and verify

Script 30 was executed on `reviewer-revision-v2` at source commit `1c84894`; it explicitly checks the branch name. Do not run it unchanged on `main`. For a new archive, review and adapt its branch/provenance guard in a new development branch, then validate the new archive independently. Preserve the existing verified archive.

```bash
# Historical packaging command, executed on the revision branch:
python3 scripts/30_final_submission_package.py
# Verify the existing archive from its containing directory:
(cd .. && sha256sum -c BINF6430_Final_Submission_1c84894.zip.sha256)
```

## Figures

### Figure 1. Experimental design and batch identifiability

![Experimental design and batch identifiability](figures/manuscript/Figure_01.png)

Sample allocation, design rank and residual degrees of freedom.

### Figure 2. Real-data batch adjustment

![Real-data batch adjustment](figures/manuscript/Figure_02.png)

Discovery counts, overlap and fold-change concordance. More discoveries alone cannot establish greater biological accuracy.

### Figure 3. Comparative benchmark performance

![Comparative benchmark performance](figures/manuscript/Figure_03.png)

Pooled FDR, overall power, AUROC and runtime.

### Figure 4. Simulation realism

![Simulation realism](figures/manuscript/Figure_04.png)

Library sizes, sparsity, residual dependence and injected effect sizes.

### Figure 5. Extreme false discovery events

![Extreme false discovery events](figures/manuscript/Figure_05.png)

FDP distributions, exceedance rates and cross-method concordance.

### Figure 6. Exploratory FDP associations

![Exploratory FDP associations](figures/manuscript/Figure_06.png)

Baseline expression and batch imbalance show associations with FDP. Causal effects remain unresolved.

### Figure 7. Paired effects of batch adjustment

![Paired effects of batch adjustment](figures/manuscript/Figure_07.png)

Adjusted minus unadjusted estimates for 288 eligible S2 datasets.

### Figure 8. Probability regression tree

![Probability regression tree](figures/manuscript/Figure_08.png)

Node proportions describe the 300 training datasets. They have no independent validation as probabilities. TV was the first split in 500 of 500 bootstrap fits.

### Figure 9. Observed risk by allocation

![Observed risk by allocation](figures/manuscript/Figure_09.png)

TV bands use boundaries of one-third and two-thirds. Among full-rank designs with five samples per group, 3/5 high-TV datasets had an event (95% Wilson interval 23.1–88.2%) versus 2/88 at moderate TV (0.6–7.9%).

### Figure 10. Discrimination and calibration

![Discrimination and calibration](figures/manuscript/Figure_10.png)

The curves use repeat-averaged predictions for each dataset. The performance table averages scores across repeats. The middle tree band contains one dataset.

## Supplementary figures

<details>
<summary>SF1. Scenario-specific empirical FDR</summary>

![Scenario-specific empirical FDR](figures/manuscript/SF1.png)

</details>

<details>
<summary>SF2. Conditional detection power</summary>

![Conditional detection power](figures/manuscript/SF2.png)

</details>

<details>
<summary>SF3. Overall detection power</summary>

![Overall detection power](figures/manuscript/SF3.png)

</details>

<details>
<summary>SF4. Discrimination performance</summary>

![Discrimination performance](figures/manuscript/SF4.png)

</details>

<details>
<summary>SF5. Distribution of realized FDP</summary>

![Distribution of realized FDP](figures/manuscript/SF5.png)

</details>

<details>
<summary>SF6. FDR–power trade-off</summary>

![FDR–power trade-off](figures/manuscript/SF6.png)

</details>

<details>
<summary>SF7. Loss of injected genes during filtering</summary>

![Loss of injected genes during filtering](figures/manuscript/SF7.png)

</details>

<details>
<summary>Earlier production plots and PDF files (original numbering)</summary>

#### Archive plot 1. Experimental design and batch identifiability

[![Figure 1: Experimental design and batch identifiability](figures/publication/main/Figure_01_experimental_design.png)](figures/publication/main/Figure_01_experimental_design.pdf)

*Sample allocation, design rank and residual degrees of freedom.* [PDF](figures/publication/main/Figure_01_experimental_design.pdf)

#### Archive plot 2. Real-data batch adjustment

[![Figure 2: Real-data batch adjustment](figures/publication/main/Figure_02_batch_adjustment.png)](figures/publication/main/Figure_02_batch_adjustment.pdf)

*Discovery counts, overlap and fold-change concordance; discovery counts are not biological accuracy.* [PDF](figures/publication/main/Figure_02_batch_adjustment.pdf)

#### Archive plot 3. Comparative benchmark performance

[![Figure 3: Comparative benchmark performance](figures/publication/main/Figure_03_benchmark_performance.png)](figures/publication/main/Figure_03_benchmark_performance.pdf)

*Pooled FDR, overall power, AUROC and runtime.* [PDF](figures/publication/main/Figure_03_benchmark_performance.pdf)

#### Archive plot 4. Simulation realism

[![Figure 4: Simulation realism](figures/publication/main/Figure_04_simulation_realism.png)](figures/publication/main/Figure_04_simulation_realism.pdf)

*Library sizes, sparsity, residual dependence and injected effect sizes.* [PDF](figures/publication/main/Figure_04_simulation_realism.pdf)

#### Archive plot 5. Extreme false discovery events

[![Figure 5: Extreme false discovery events](figures/publication/main/Figure_05_extreme_FDP.png)](figures/publication/main/Figure_05_extreme_FDP.pdf)

*FDP distributions, exceedance rates and cross-method concordance.* [PDF](figures/publication/main/Figure_05_extreme_FDP.pdf)

#### Archive plot 6. Exploratory FDP associations

[![Figure 6: Exploratory FDP associations](figures/publication/main/Figure_06_FDP_associations.png)](figures/publication/main/Figure_06_FDP_associations.pdf)

*Baseline expression and batch imbalance; associations are not causal.* [PDF](figures/publication/main/Figure_06_FDP_associations.pdf)

#### Archive plot 7. Pooled benchmark estimates

[![Figure 7: Pooled benchmark estimates](figures/publication/final_integration/Figure_07_original_benchmark.png)](figures/publication/final_integration/Figure_07_original_benchmark.pdf)

*Equal-scenario means and approximate 95% Monte Carlo intervals.* [PDF](figures/publication/final_integration/Figure_07_original_benchmark.pdf)

#### Archive plot 8. Paired batch-adjustment effects

[![Figure 8: Paired batch-adjustment effects](figures/publication/final_integration/Figure_08_paired_batch_effects.png)](figures/publication/final_integration/Figure_08_paired_batch_effects.pdf)

*Adjusted minus unadjusted FDR, power and AUROC.* [PDF](figures/publication/final_integration/Figure_08_paired_batch_effects.pdf)

#### Archive plot 9. Scenario-specific FDR differences

[![Figure 9: Scenario-specific FDR differences](figures/publication/final_integration/Figure_09_scenario_FDR_heatmap.png)](figures/publication/final_integration/Figure_09_scenario_FDR_heatmap.pdf)

*Positive values indicate higher empirical FDR after adjustment.* [PDF](figures/publication/final_integration/Figure_09_scenario_FDR_heatmap.pdf)

#### Archive plot 10. Paired extreme FDP events

[![Figure 10: Paired extreme FDP events](figures/publication/final_integration/Figure_10_extreme_FDP_paired.png)](figures/publication/final_integration/Figure_10_extreme_FDP_paired.pdf)

*Method-level events among 288 eligible datasets.* [PDF](figures/publication/final_integration/Figure_10_extreme_FDP_paired.pdf)

</details>

## Limitations
- S1 and S2 differ in sample-size grids, effect distributions, data generation and dependence; correlation is not isolated causally.
- S2 injection labels do not capture pre-existing biological contrasts.
- The 22 extreme events limit stable risk calibration, particularly within full-rank subsets.
- Rank deficiency is an estimability constraint, not a calibrated risk probability.
- Simulation reference subsets reuse the D2 calibration pool.
- Method-specific score availability affects AUROC gene universes.
- Monte Carlo intervals are conditional, pointwise and not multiplicity-adjusted.
- Recorded audit checks do not constitute independent refitting or external biological validation.

## Provenance and citation
[Current repository](https://github.com/mtariqi/RNAseq-Risk-Benchmarking) · [GitHub release](https://github.com/mtariqi/RNAseq-Risk-Benchmarking/releases/tag/v1.1.0) · [Tagged source](https://github.com/mtariqi/RNAseq-Risk-Benchmarking/tree/5a623d79698d5bccb01f437a789227902bdc954c)

**Software citation**

Islam, M. T. (2027). *Beyond independence v1.1.0 — Risk-stratified RNA-seq benchmarking and predictive analysis* (Version 1.1.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25878420

The DOI metadata uses the repository name before the rename. Software creator credit follows that record. Course credit and manuscript authorship are separate.

**Original benchmark** · [Zenodo v1.0.1](https://doi.org/10.5281/zenodo.25218835) · [Submission provenance](reports/submission/submission_provenance.json) · [Original archive source](https://github.com/mtariqi/RNAseq-Risk-Benchmarking/tree/1c848947457d4d9d5b10c20fede9071284bbf6d7)

The original submission ZIP has SHA-256 `58c22cfa0b431fbf7f084f4c0c0d7711e8a5f43a7bb3c50a35ebcb2daa2ab4ba`. That checksum applies only to the historical submission ZIP.

Key scientific references: [Li et al. (2022)](https://doi.org/10.1371/journal.pone.0264246); [Bottomly et al. (2011)](https://doi.org/10.1371/journal.pone.0017820); [Love et al. (2014)](https://doi.org/10.1186/s13059-014-0550-8); [Law et al. (2014)](https://doi.org/10.1186/gb-2014-15-2-r29).
