# dynamicMR

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![R](https://img.shields.io/badge/R-%3E%3D4.1.0-blue)](https://www.r-project.org/)

**Dynamic eQTL-guided Mendelian randomization framework for context-specific causal gene discovery across cellular activation trajectories.**

## Overview

`dynamicMR` is an end-to-end R pipeline that integrates:

1. **Dynamic cis-eQTLs** across cell types and activation time points
2. **Two-sample Mendelian randomization** (Wald ratio)
3. **Colocalization** (PP.H4) for shared causal variant confirmation
4. **Weak-instrument diagnostics** (F-statistic)
5. **Dose-response meta-regression** to detect state-dependent effect modulation
6. **Publication-ready figures** (heatmap, forest plot, scatter)

## Installation

```r
# Install dependencies
install.packages(c("data.table", "ggplot2", "metafor"))

# Install from GitHub (after public release)
# devtools::install_github("yourusername/dynamicMR")
```

For now, source the functions directly:

```r
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
```

## Quick Start

### Option A: Command-line pipeline

```bash
Rscript scripts/dynamic_MR_pipeline.R \
  --mr    /path/to/mr_res_dynamic.Rdata \
  --coloc /path/to/coloc_res.csv \
  --out   results/ \
  --gene  HSD17B12
```

### Option B: Interactive R session

```r
library(data.table)
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)

# Load your data
load("mr_res_dynamic.Rdata")
setDT(mr_res_dynamic)
coloc <- fread("coloc_res.csv")

# Genome-wide significant genes + coloc
sig <- genomewide_summary(mr_res_dynamic, coloc, outcome_name = "Stroke")
print(sig)

# Deep-dive: HSD17B12
hsd <- mr_res_dynamic[gene.exposure == "HSD17B12" & outcome == "Stroke", ]
hsd[, merge_key := paste(exposure, gene.exposure, sep = "|")]
coloc[, merge_key := paste(Cell, Gene, sep = "|")]
hsd <- merge(hsd, coloc[, .(merge_key, PP.H4 = H4)], by = "merge_key", all.x = TRUE)

# Instrument strength
hsd <- instrument_strength(hsd)
cat("All F > 10:", all(hsd$F_stat > 10, na.rm = TRUE), "\n")

# Dose-response meta-regression
dr <- dose_response(hsd)
print(dr$summary)
```

## Key Functions

| Function | Description |
|---|---|
| `parse_celltime()` | Split exposure strings into Cell + Time |
| `genomewide_summary()` | Identify FDR-significant genes with coloc support |
| `instrument_strength()` | Compute F-statistics for each eQTL instrument |
| `dose_response()` | Meta-regression: eQTL beta → MR log(OR) |

## Input Data Format

### MR results (`mr_res_dynamic`)

| Column | Description |
|---|---|
| `exposure` | Cell-time identifier (e.g., `CD4_Memory_stim_16h`) |
| `gene.exposure` | Gene symbol |
| `outcome` | Disease/trait label |
| `b`, `se`, `pval` | MR effect, SE, p-value |
| `or`, `or_lci95`, `or_uci95` | Odds ratio and 95% CI |
| `qvalue` | FDR-adjusted p-value |

### Coloc results (`coloc_res.csv`)

| Column | Description |
|---|---|
| `Gene` | Gene symbol |
| `Cell` | Cell-time identifier (same as `exposure`) |
| `H4` | Posterior probability of colocalization (PP.H4) |

## Output

| File | Description |
|---|---|
| `genomewide_significant_genes.csv` | All FDR<0.05 genes with coloc summary |
| `<GENE>_full_results.csv` | Per-context MR + coloc for deep-dive gene |
| `<GENE>_dose_response.csv` | Meta-regression results |
| `Fig1_heatmap.pdf` | Genome-wide significance heatmap |
| `<GENE>_forest.pdf` | Forest plot for deep-dive gene |

## Application Example

In our stroke study (manuscript in preparation):

- **4,865 genes** × **45 CD4⁺ T-cell activation states**
- **14 genes** at FDR < 0.05
- **HSD17B12**: inverse dose-response between eQTL strength and MR effect (slope = −0.063, p = 5×10⁻⁴, R² = 100%)

## Citation

> waiting...

## License

MIT © [cyf]
