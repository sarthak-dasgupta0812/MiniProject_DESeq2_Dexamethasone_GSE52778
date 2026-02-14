# MiniProject_DESeq2_Dexamethasone_GSE52778
RNA seq differential expression analysis of GSE52778 using DESeq2 in R. Integrated raw counts with metadata, performed normalization, dispersion estimation, and Wald testing to detect dexamethasone responsive genes. Generated MA plots, applied FDR correction, and exported validated log2 fold change results for downstream pathway analysis.


---

### Overview

This mini project implements a reproducible RNA seq differential expression pipeline using **GSE52778** from the **Gene Expression Omnibus**. The dataset investigates transcriptional changes in human airway epithelial cells following dexamethasone treatment.

---

## Technical Workflow

### 1. Data Integration

Raw count matrix and corresponding sample metadata were imported and validated to ensure correct sample alignment. A DESeq2 dataset was constructed using the design formula:

```
design = ~ dexamethasone
```

Pre filtering removed genes with total counts < 10 to improve statistical robustness.

---

### 2. Differential Expression Analysis

Using DESeq2, the pipeline performed:

* Library size normalization
* Dispersion estimation
* Negative Binomial modeling
* Wald hypothesis testing

Out of 22,369 genes analyzed:

* 1,884 upregulated and 1,502 downregulated genes at padj < 0.1
* 1,030 upregulated and 708 downregulated genes at padj < 0.01

False Discovery Rate control was applied to minimize false positives.

---

### 3. Visualization and Output

* Generated MA plots to visualize log2 fold change vs mean expression
* Interpreted log2 fold changes relative to untreated reference
* Exported full results table (log2FC, p value, padj) for downstream pathway enrichment and regulatory analysis

---

## Tools and Packages

* DESeq2
* tidyverse
* airway
* Bioconductor

---

## Outcome

This project demonstrates a statistically rigorous RNA seq workflow for identifying glucocorticoid responsive genes and provides a validated gene list for downstream functional and pathway analysis.
