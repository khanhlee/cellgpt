# Cell type annotation in single-cell RNA-seq analysis using GPT models

Code and processed data for the paper:

> Zhang J., Le N.Q.K., Chua M.C.H. *Cell type annotation in single-cell RNA-seq analysis using GPT models.* npj Systems Biology and Applications.

---

## Repository structure

```
.
├── GPTCelltype2.0.R                 # gptcelltype() — source this to annotate your own data
├── code/
│   ├── core/                        # Internal annotation and scoring scripts
│   │   ├── get_gptanno.R            # End-to-end annotation workflow (internal use)
│   │   ├── match_score.R            # Score predicted annotations against reference labels
│   │   └── update_cl.R              # Update cell type ontology mapping table
│   ├── experiments/                 # Scripts that generated the processed data files
│   │   ├── strict_scoring.R         # Recompute strict exact-match (1/0) scores from graded scores
│   │   ├── noise_experiment.R       # Noise robustness experiment (Hou & Ji protocol)
│   │   └── repeated_query_TS.R      # Reproducibility experiment (20 runs × 3 temperatures)
│   ├── analysis/                    # Visualization and statistical analysis scripts
│   │   ├── compareperf.R            # Figs 4 & 5: method comparison heatmap
│   │   ├── analyze_noise.R          # Fig 6: noise robustness figure
│   │   ├── reproducibility_gpt.R    # Fig 7: GPT-4 reproducibility across temperatures
│   │   ├── reproducibility_pipeline_content.R  # Fig 8: pipeline content consistency
│   │   ├── reproducibility_pipeline_score.R     # Fig 9: pipeline score consistency
│   │   ├── top_methods_prompt_strategy.R  # Figs 1 and 2: factor analysis plots
│   │   ├── gptperf.R                # Fig 3: overall GPT-4 performance
│   │   └── statistical_significance.py  # Holm-corrected significance tests (Python)
│   └── TS_preprocessing/            # Tabula Sapiens reprocessing pipeline for §3.5.2 (Reproducibility of the reference processing pipeline)
├── data/                            # Processed data files (see descriptions below)
└── README.md
```

---

## Requirements

**R (>= 4.3)**

```r
install.packages(c("data.table", "ggplot2", "openai", "rols"))
BiocManager::install("org.Hs.eg.db")
```

**Python (>= 3.8)** — for statistical significance analysis only:

```bash
pip install pandas scipy statsmodels
```

Set your OpenAI API key before running any annotation scripts:

```bash
export OPENAI_API_KEY="your-key-here"
```

> **Note:** All scripts should be run from the **repository root** (the folder containing this README).

---

## Quick start — annotating your own data

```r
Sys.setenv(OPENAI_API_KEY = "sk-...")

source("GPTCelltype2.0.R")   # loads gptcelltype()

# Custom gene list
annotations <- gptcelltype(
  input      = list(cluster1 = c("CD3D", "CD4", "IL7R"),
                    cluster2 = c("CD14", "LYZ", "CST3")),
  tissuename = "human PBMC",
  model      = "gpt-4"
)

# Seurat FindAllMarkers() output
# library(Seurat)
# markers <- FindAllMarkers(seurat_obj)
# annotations <- gptcelltype(markers, tissuename = "human PBMC")
```

Five prompting strategies are available via `prompt_template`:

| Value | Description |
|---|---|
| `"basic"` (default) | Standard instruction prompt |
| `"repeated"` | Runs the basic prompt `n_repeats` times; returns the majority-vote label |
| `"cot"` | Chain-of-thought: prepends a biological reasoning example |
| `"role"` | Role-based: situates the model as an expert cell biologist |
| `"structured"` | Structured Task / Instructions / Input format |

See `GPTCelltype2.0.R` for full parameter documentation.

---

## Data files

All data files are in the `data/` directory.

### Annotation results

| File | Description | Figures |
|---|---|---|
| `data_different_factors.csv` | Graded scores (1/0.5/0): effect of gene set size, statistical test, and prompt strategy on GPT-4 annotation | Figs 1, 2, 3 |
| `data_different_anno_methods.csv` | Graded scores: GPT-3.5 / 4 / 4o / 5 vs SingleR / ScType across 10 datasets | Fig 4 (graded panel) |
| `data_different_anno_methods_strict.csv` | Strict scores: same | Fig 4 (strict panel, primary) |
| `optimal_parameters.csv` | Graded scores: GPT-4 and GPT-5 under basic and repeated prompting | Fig 5 (graded panel) |
| `optimal_parameters_strict.csv` | Strict scores: same | Fig 5 (strict panel, primary) |
| `repeated_gpt5.csv` | GPT-5 annotation results under the repeated prompting strategy across datasets; supports the model capacity × prompt strategy comparison | Fig 5 |

### Noise robustness experiment

| File | Description |
|---|---|
| `noise_scored.csv` | Scored annotations for the noise experiment (Skeletal muscle, Lung cancer, Vasculature; 0 / 25 / 50 / 75% noise added, 5 replicates each) |

### Model-level reproducibility

| File | Description |
|---|---|
| `repeated_query_TS_scored.csv` | Scored annotations from 20 repeated queries × 3 temperatures on the Tabula Sapiens dataset |
| `repeated_query_TS_summary.csv` | Summary statistics (Fleiss' κ and ICC(2,1) per temperature); numbers reported in the paper |

### Pipeline-level reproducibility

| File | Description |
|---|---|
| `pipeline_reproducibility_TS.csv` | Combined file for §3.5.2: GPT-4 / SingleR / ScType annotation results from both the original Hou & Ji pipeline and the fully reprocessed pipeline. |

### Reference tables (required by scoring scripts)

| File | Description |
|---|---|
| `compiled.csv` | Cell type name → Cell Ontology term mapping table |
| `relation.csv` | Hierarchical parent–child relationships between Cell Ontology terms |

### Statistical analysis

| File | Description |
|---|---|
| `statistical_significance_results.csv` | Holm-corrected pairwise p-values for all comparisons reported in the paper |

---

## Key design notes

- **Temperature**: All primary annotation queries use temperature = 1 (the default in the R `openai` package), consistent with Hou & Ji (2024).
- **Gene symbols**: Used as provided by each source dataset without cross-species ortholog conversion.
- **Scoring**: Graded scoring (1/0.5/0) assigns partial credit for hierarchically related labels; strict scoring (1/0) does not. Both are reported for cross-method comparisons (Figs 3 and 6).
- **Significance**: GPT-3.5 is the only model significantly weaker than higher-capacity models (Holm-corrected p < 0.05). Differences among GPT-4 / 4o / 5, and between LLMs and conventional methods, did not reach significance after correction.
- **Prompt strategies**: All five strategies are available via the `prompt_template` argument of `gptcelltype()` in `GPTCelltype2.0.R`.

---

## Reference

Hou W., Ji Z. (2024). Assessing GPT-4 for cell type annotation in single-cell RNA-seq analysis. *Nature Methods*, 21, 1462–1465.
