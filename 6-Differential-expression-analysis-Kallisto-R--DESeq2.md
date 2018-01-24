# 6. Differential expression with kallisto/R/DESeq2 
## a. Trinity Transcript Quantification (https://github.com/trinityrnaseq/trinityrnaseq/wiki/Trinity-Transcript-Quantification
There are now several methods available for estimating transcript abundance in a genome-free manner, and these include alignment-based methods (aligning reads to the transcript assembly) and alignment-free methods (typically examining k-mer abundances in the reads and in the resulting assemblies).

In Trinity, it provides direct support for running the alignment-based quantification methods RSEM and eXpress, as well as the ultra-fast alignment-free method kallisto and 'wicked-fast' salmon.

The Trinity software **DOES NOT** come pre-packaged with any of these software tools, so be sure to download and install any that you wish to use. The tools should be available via your PATH setting (so, typing 'which kallisto' or 'which express' on the linux command line returns the path to where the tool is installed on your system).

### Estimating Transcript Abundance
Any of the abundance estimation methods will provide transcript-level estimates of the count of RNA-Seq fragments that were derived from each transcript, in addition to a normalized measure of transcript expression that takes into account the transcript length, the number of reads mapped to the transcript, and the the total number of reads that mapped to any transcript. Normalized expression metrics may be reported as 'fragments per kilobase transcript length per million fragments mapped' (FPKM) or 'transcripts per million transcripts' (TPM). The TPM metric is generally preferred to FPKM, given the property that all values will always sum up to 1 million (FPKM values will tend to not sum up to the same value across samples). 

**1. kallisto install(https://pachterlab.github.io/kallisto/download.html)**

**2. prep reference**

`% $TRINITY_HOME/util/align_and_estimate_abundance.pl --transcripts Trinity.fasta --est_method kallisto --trinity_mode --prep_reference --output_dir ./`

**3. align each library**

`% $TRINITY_HOME/util/align_and_estimate_abundance.pl --transcripts Trinity.fasta --seqType fq --left $fastq_file --right $fastq_file --est_method kallisto --trinity_mode --output_dir $NAME_OF_OUTPUT_DIR`

The format of the output is short, providing the key essential metrics:

      **target_id	      length   eff_length	est_counts	   tpm**

      TRINITY_DN10_c0_g1_i1	334	100.489	          13	         4186.62

**4. switch the columns and add a header to generate tx2gene file for following analysis**

`% awk '{ print  $2" " $1}' Trinity.fasta.gene_trans_map | sed '1 i\TXNAME\tGENEID' | sed 's/ /\t/g' > tx2gene.tsv`
### Build Transcript and Gene Expression Matrices
Using the transcript and gene-level abundance estimates for each of your samples, construct a matrix of counts and a matrix of normalized expression values using the following script:

`% $TRINITY_HOME/util/abundance_estimates_to_matrix.pl --est_method kallisto \`
`--gene_trans_map Trinity.fasta.gene_trans_map     --out_prefix kallisto \`
`--name_sample_by_basedir sampleA/abundance.tsv sampleB/abundance.tsv`

**Optional: Based on matrices, a few quality check analysis could be performed with scripts bundled with trinity. [Here are more info](https://github.com/trinityrnaseq/trinityrnaseq/wiki/QC-Samples-and-Biological-Replicates).**

## b. Differential expression analysis R/DESeq2 (https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html )
Since the differential expression analysis is more meaningful by using whole dataset, from this part,  we will start to analysis by using the Differential_expression_data.zip files(contain abundance.tsv files and tx2gene file) and R program.
###  Read in data

`% R`

`% library(tximport)`

`% library(readr)`

`% library("tximportData")`

`this assumes you are the directory containing the kallisto output`

`% dir <- "./"`

`% run <- c("$folder_contain_output", "$folder_contain_output", "$folder_contain_output")`

`% files <- file.path(dir, run, "abundance.tsv")`

`% names(files) <- run`

`% all(file.exists(files))`

`% tx2gene <- read_tsv("tx2gene.tsv")`

`% txi <- tximport(files, type = "kallisto", tx2gene = tx2gene, reader = read_tsv)`

### sample information and the design formula

`% library(tidyr)`

`% library(dplyr)`

`% library(cowplot)`

`% library(tibble)`

this derives the sample names from the count dataframe - safer than doing it manually

`% sampleTable <- as.data.frame(colnames(txi$counts))`

`% colnames(sampleTable) <- "library"`

`% sampleTable <- separate(sampleTable, library, into = c("treatment","replicate"), sep = "_", remove = FALSE, extra 
= "drop")`

`% rownames(sampleTable) <- sampleTable$library`

drop variables that won't be fitted

`% sampleTable <- dplyr::select(sampleTable, -library, -replicate)`

`% library(DESeq2)`

`% dds <- DESeqDataSetFromTximport(txi, sampleTable, ~ treatment)`

###  Data transformations and visualization

Count data transformations

`% rld <- rlog(dds, blind=FALSE)`

`% head(assay(rld), 3)`

More info about data transformation can be found [here](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#data-transformations-and-visualization).
### Data quality assessment by sample clustering and visualization

**1. Heatmap of the sample-to-sample distances**

A use of the transformed data is sample clustering. Here, we apply the dist function to the transpose of the transformed count matrix to get sample-to-sample distances.

`% sampleDists <- dist(t(assay(rld)))`

`% library("RColorBrewer")`

`% sampleDistMatrix <- as.matrix(sampleDists)`


`% colnames(sampleDistMatrix) <- NULL`

`% colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)`

library(pheatmap)

`% pheatmap(sampleDistMatrix,  clustering_distance_rows=sampleDists, clustering_distance_cols=sampleDists,  col=colors)`

**Question:**
* _What is the sample-to-sample distances of the example data? (inspect and produce the heatmap)_

**2. Principal component plot of the samples**


Related to the distance matrix is the PCA plot, which shows the samples in the 2D plane spanned by their first two principal components. This type of plot is useful for visualizing the overall effect of experimental covariates and batch effects.

`% plotPCA(rld, intgroup=c("treatment"))`

It is also possible to customize the PCA plot using the ggplot function.

`% pcaData <- plotPCA(rld, returnData=TRUE,intgroup="treatment")`

`% percentVar <- round(100 * attr(pcaData, "percentVar"))`

`% ggplot(pcaData, aes(PC1, PC2, shape=treatment)) +`
  `geom_point(size=3) +`
  `xlab(paste0("PC1: ",percentVar[1],"% variance")) +`
  `ylab(paste0("PC2: ",percentVar[2],"% variance")) + `
  coord_fixed()

**Exercise:**

* _Produce the PCA plot for your example data_

### Differential expression analysis
The standard differential expression analysis steps are wrapped into a single function, DESeq. The estimation steps performed by this function are described [here](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#theory), in the manual page for ?DESeq and in the Methods section of the DESeq2 publication (Love, Huber, and Anders 2014).

Results tables are generated using the function results, which extracts a results table with log2 fold changes, p values and adjusted p values. With no additional arguments to results, the log2 fold change and Wald test p value will be for the last variable in the design formula, and if this is a factor, the comparison will be the last level of this variable over the first level. However, the order of the variables of the design do not matter so long as the user specifies the comparison using the name or contrast arguments of results (described later and in ?results).

`% dds <- DESeq(dds)`

`% res <- results(dds)`

### Exploring and exporting results

**1. MA-plot**

In DESeq2, the function plotMA shows the log2 fold changes attributable to a given variable over the mean of normalized counts for all the samples in the DESeqDataSet. Points will be colored red if the adjusted p value is less than 0.1. Points which fall out of the window are plotted as open triangles pointing either up or down.

`% plotMA(res, ylim=c(-2,2))`

It is more useful visualize the MA-plot for the shrunken log2 fold changes, which remove the noise associated with log2 fold changes from low count genes without requiring arbitrary filtering thresholds.

`% resLFC <- lfcShrink(dds, coef=2)`

`% plotMA(resLFC, ylim=c(-2,2))`

**Exercise:**
* _Produce the MA-plot for the example data._


**2. Plot counts**

It can also be useful to examine the counts of reads for a single gene across the groups. A simple function for making this plot is plotCounts, which normalizes counts by sequencing depth and adds a pseudocount of 1/2 to allow for log scale plotting. The counts are grouped by the variables in intgroup, where more than one variable can be specified. Here we specify the gene which had the smallest p value from the results table created above. You can select the gene to plot by rowname or by numeric index.

`% plotCounts(dds, gene=which.min(res$padj), intgroup="treatment")`

**Exercise:** 

* _Plot the 5 most significantly changed genes in your example data._

**3. Write results out**

`% ResSig<- subset(res, padj<0.05 & abs(log2FoldChange)>1)`

`% ResUpRe<- subset(res, padj<0.05 & log2FoldChange>1)`

`% ResDownRe<- subset(res, padj<0.05 & log2FoldChange<-1)`

`% Write.csv(ResSig, “ResSig.csv”)`

**Question:** 
* _How many genes are upregulated and downregulated?_
