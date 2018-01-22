Getting to grips with next generation sequence data to construct transcriptomes and quantify gene expression

# Contents

**•	Dependencies**

**•	Fastq file intro & Quality Control**

**•	De novo assembly with Trinity**

**•	Evaluating the quality of the assembly**

**•	Annotation with Trinotate**

**•	Differential expression with kallisto/R/DESeq2**
# Background to data
The data we are going to look at today is RNA-seq data, which means that we have used RNA and not DNA as the starting material to be sequenced. This is because we want to know which genes are being expressed in the organism (in this case, from the social termite, **[Neotermes castaneum](http://entnemdept.ufl.edu/creatures/urban/termites/neotermes.html)**). 

The full list of genes that are expressed by an organism/tissue/cell at any given time is called a transcriptome. Unfortunately, the **transcriptome** does not just emerge from the sequencing machine, and a series of algorithms are required in order to convert a large number of short (~75bp long) sequence reads into a reliable **qualitative** and **quantitatve** representation of gene expression.

The six libraries used in this tutorial are sourced from termites that have been exposed to a nestmate that has undergone immune challenge (injection with a cocktail of heat-killed microbes) or an equivalent nestmate that has received a control (sham) injection. 

The research question we want to know is whether being exposed to an immune-challenged nestmate can lead to indirect changes in gene expression in close-kin of social insect colonies.

For each treatment (challenge/control) we have 3 libraries, representing **biological replicates**. Each library comes as a pair, representing **paired-end **libraries. These are the forward and reverse strands that are sequenced for each read, and MATCHEABLE across the library pairs.