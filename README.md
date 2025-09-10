
---

````markdown
# WGCNA Pipeline (Single Script)

This repository provides a **single-script R pipeline** for Weighted Gene Co-Expression Network Analysis (WGCNA).  
It allows users to go from gene expression data to module detection, module-trait correlation, and Cytoscape network export in **one run**.

---

## Features

- Single R script (`run_WGCNA_pipeline.R`) runs the **entire WGCNA workflow**.
- Filter low-quality samples and genes automatically.
- Choose soft-thresholding power and module detection parameters interactively or use defaults.
- Visualize sample clustering, module dendrograms, module-trait heatmaps, and hub genes.
- Export module networks for **Cytoscape** visualization.

---

## Quick Start

### 1. Clone this repository

```bash
git clone https://github.com/yourusername/WGCNA_pipeline.git
cd WGCNA_pipeline
````

### 2. Install dependencies

```r
install.packages(c("WGCNA", "ggplot2", "backports"))
if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install(c("GO.db","impute","preprocessCore"))
```

### 3. Prepare input files

* `fpkm.txt`: Gene expression table (genes x samples), **first column = gene IDs**.
* `trait.txt` (optional): Trait/phenotype table (samples x traits), **row names = sample IDs**.

Place them in the working directory, or modify the `setwd()` path in the script.

### 4. Run the pipeline

```bash
Rscript run_WGCNA_pipeline.R
```

* The script will prompt for **softPower**, **minModuleSize**, and **module merging threshold**.
* Default values can be used by simply pressing `Enter`.

---

## Output

All results are saved in the `Out/` folder:

| Output file             | Description                  |
| ----------------------- | ---------------------------- |
| `dataInput.RData`       | Filtered expression data     |
| `sampleClustering.pdf`  | Dendrogram of samples        |
| `netcolor2gene.xls`     | Gene-module assignment table |
| `mergedModuleTree.pdf`  | Dendrogram of merged modules |
| `hubGeneHeatmap.pdf`    | Module eigengene heatmap     |
| `networkHeatmap.pdf`    | TOM-based network heatmap    |
| `Cytoscape-edges-*.txt` | Edges for Cytoscape          |
| `Cytoscape-nodes-*.txt` | Nodes for Cytoscape          |

---

## Notes

* The pipeline is **interactive** by default; parameters can be modified in the script for non-interactive runs.
* Multi-threading is enabled via WGCNA for faster computation.
* All plots and tables are **publication-ready** and can be customized in the script.
* Compatible with **R ≥ 4.0**.

---

## References

* Langfelder, P., & Horvath, S. (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics, 9*, 559.
* WGCNA official website: [https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/](https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/)

---

## License

This repository is released under the MIT License.

```

```
