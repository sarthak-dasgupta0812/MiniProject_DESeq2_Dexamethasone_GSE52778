# Loading the libraries
library(DESeq2)
library(tidyverse)
library(airway)

# reading in counts data
counts_data <- read.csv('counts_data.csv')
head(counts_data)

# reading sample info   - here colData is the  metadata
colData<-read.csv('sample_info.csv')

# making sure that the row names in Coldata matches the column names in the counts.data
# DESeq2 expects a one-to-one correspondence between samples in the count matrix
# and samples in the metadata (colData).
#
# Each COLUMN in counts_data represents one biological sample.
# Each ROW in colData represents one biological sample.
#
# If the sample names do not match, DESeq2 cannot determine which metadata
# (condition, treatment, batch, etc.) belongs to which column of counts.
# This ambiguity causes DESeq2 to throw an error to prevent incorrect analysis.
all(colnames(counts_data) %in% rownames(colData))

#Even if all sample names are present, the ORDER must also match.
# DESeq2 does NOT reorder samples automatically.
# It assumes that:
#   colnames(counts_data)[i] corresponds to rownames(colData)[i]
#
# If the order differs, DESeq2 would assign the wrong experimental condition
# to the wrong count column, leading to invalid normalization and false
# differential expression results.
#
# Therefore, DESeq2 enforces identical ordering to guarantee that each
# sample’s counts are paired with the correct metadata row.
# are they in the same order?
all(colnames(counts_data) == rownames(colData))



# now , we be constructing deseq 2 dataset
# to create the object we use the functon deseqDatasetfromMatrix
# Create a DESeq2 dataset by combining the raw count matrix and sample metadata
# The design formula tells DESeq2 which column of the metadata explains
# differences in gene expression across samples
# Here, gene expression is modeled as a function of dexamethasone treatment - treated and untreated
# This instructs DESeq2 to compare treated vs untreated samples for each gene

dds <- DESeqDataSetFromMatrix(countData = counts_data,  # raw gene-level read counts (genes x samples)
                              colData = colData,        # sample metadata describing each column of counts
                              design = ~ dexamethasone) # variable used to group samples and test expression changes

dds


# pre-filtering: removing rows with low gene counts
# keeping rows that have at least 10 reads total

keep <- rowSums(counts(dds))>=10  #rowSums() calculates the total number of reads for each gene , We keep only genes that have at least 10 reads in total
dds <- dds[keep,]   # Subset the DESeqDataSet to retain only genes that pass the filter
# Rows correspond to genes, so this removes low-count genes

dds

# setting the factor level
# using the Coldata - untreated part as the reference to scale the treated part
dds$dexamethasone <- relevel(dds$dexamethasone, ref = "untreated")
dds
# Set 'untreated' as the reference (baseline) level for the dexamethasone factor
# This ensures that differential expression results are interpreted as
# treated vs untreated - the treated is compared with the untreated
# The reference level defines the denominator in log2 fold change calculations

# before running the deseq function , if there are technical replicates then we should collapse the technicl replicates

# Run Deseq function  on the deseq object

dds<-DESeq(dds)
res<-results(dds)
res
#log2 fold change (MLE): dexamethasone treated vs untreated - all the vlaues that you see in the log2fold change are tresated as the treated is cmpared with the untreated
# log2 fold change - vaues for postive then upregulated genes in thev treated condition and negative downregulated genes in the treated condition
#Base mean - The average normalized expression of a gene across all samples, regardless of condition.It tells you how strongly a gene is expressed overall (low BaseMean = lowly expressed gene).
# Wald test p-value - The p-value from a statistical test that checks whether the gene’s log2 fold change is significantly different from zero.


# whenever we perofrm a statistical test - we need a p value of 0.05
# A raw p-value < 0.05 does NOT mean the gene is truly significant in RNA-seq
# It only means the gene looks significant in a single test
# Because thousands of genes are tested at once, ~5% would appear significant
# by chance alone if we used raw p-values
# DESeq2 corrects for this using adjusted p-values (padj)
# padj controls the False Discovery Rate (FDR)
# padj < 0.05 means that among the genes we call significant,
# only ~5% are expected to be false positives
# Always use padj (not pvalue) to define differentially expressed genes




# Explore the results
summary(res)
#out of 22369 with nonzero total read count
#adjusted p-value < 0.1
#LFC > 0 (up)       : 1884, 8.4%
#LFC < 0 (down)     : 1502, 6.7%
#outliers [1]       : 51, 0.23%
#low counts [2]     : 3903, 17%



res0.01 <- results(dds, alpha = 0.01)
summary(res0.01)  # Compute differential expression results using a stricter significance cutoff
# alpha = 0.01 means genes are considered significant only if their adjusted
# p-value (padj) is below 0.01, allowing at most 1% false discoveries

#out of 22369 with nonzero total read count
#adjusted p-value < 0.01
#LFC > 0 (up)       : 1030, 4.6%
#LFC < 0 (down)     : 708, 3.2%
#outliers [1]       : 51, 0.23%
#low counts [2]     : 5200, 23%



# contrasts
resultsNames(dds)

# MA plot
plotMA(res)
#X-axis (A = average expression): the gene’s mean normalized expression (baseMean), usually on a log scale.
#Y-axis (M = minus/ratio): the gene’s log2 fold change (treated vs untreated).
# An MA plot shows how gene expression changes (M) depend on expression strength (A), helping you spot significant shifts and noise at low counts.
# the blue dots are significant differentially expressed genes - they have an adjusted p value of less than 0.05
# the small triangles shape like structures at the top(upfold changes ) and bottom ( downfold change ) of the graph
# the highly normalised genes are in the range of 1e+05


#Saving the file
write.csv(as.data.frame(res),
          file = "DESeq2_results.csv",
          row.names = TRUE)

