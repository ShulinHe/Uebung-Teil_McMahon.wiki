# 3. De novo assembly with Trinity (https://github.com/trinityrnaseq/trinityrnaseq/wiki)
To examine the transcriptome of a new organism (in this case the termite _Neotermes castaneum_), we do something called de novo transcriptome assembly. Normally, in the case of a model-species with a sequenced and well-annotated genome, we would simply use the genome as a reference, against which our mRNA reads can be mapped. But since we are working with a non-model organism that does not currently have a reference genome, we need to use as much data as possible to reconstruct our transcriptome entirely from scratch. We therefore use all libraries available to us (**all 6**) produce the assembly.

Trinity, developed at the Broad Institute and the Hebrew University of Jerusalem, represents a novel method for the efficient and robust de novo reconstruction of transcriptomes from RNA-seq data. Trinity combines three independent software modules: Inchworm, Chrysalis, and Butterfly, applied sequentially to process large volumes of RNA-seq reads. Trinity partitions the sequence data into many individual de Bruijn graphs, each representing the transcriptional complexity at a given gene or locus, and then processes each graph independently to extract full-length splicing isoforms and to tease apart transcripts derived from paralogous genes (more information [here](https://github.com/trinityrnaseq/trinityrnaseq/wiki)).

[Installing Trinity](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Installing-Trinity)

_(Problems with libtbb-so-2 http://www.metagenomics.wiki/tools/bowtie2/install/libtbb-so-2)_

After installing Trinity, the first thing we need to consider when assembling de novo transcriptomes is that we want to exclude unreliable reads/read portions. For example, we need to trim the biased/low quality portions of reads using the software Trimmomatic. Thankfully, when we call Trinity, we can incorporate read-trimming automatically into assembly. We can also incorporate a couple of other options (such as read normalization).

The various options that are available for the Trimmomatic software are described on the [Trimmomatic software website](http://www.usadellab.org/cms/?page=trimmomatic). The Trimmomatic software is bundled as a trinity plugin for convenience. (code in trinity: ILLUMINACLIP:$TRIMMOMATIC_DIR/adapters/TruSeq3-PE.fa:2:30:10 SLIDINGWINDOW:4:5 LEADING:5 TRAILING:5 MINLEN:25" [detail](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Running-Trinity#trimmomatic))

Since we are using only a small dataset for this course, the following assembly process only uses 4 GB of RAM (--max_memory 4G) and 4 cpus (--CPU 4). Automatic read-trimming (to remove adapters and so forth) is specified by trims (--trimmomatic). Read normalization (e.g. to remove read duplicates) can also be incorporated into the trinity command (--normalize_reads). Record all running messages in a log file (a VERY good idea) can also be specified (&> log00.txt). Since there are potentially a lot of reads, Trinity first normalizes each set of reads (if it instead normalized all at once it might run out of RAM) before finally combining the remainder and normalizing a final time (--normalize_by_read_set):

`% $TRINITY_HOME/Trinity --seqType fq --max_memory 4G --left $file1_1,$file2_1 --right $file1_2,$file2_2 --CPU 4 --trimmomatic --normalize_reads --normalize_by_read_set --output trinity &> log00.txt`

`% $TRINITY_HOME/Trinity --seqType fq --max_memory 4G --left Control_1_R1.fq,Control_2_R1.fq,Control_3_R1.fq,Treated_1_R1.fq,Treated_2_R1.fq,Treated_3_R1.fq --right Control_1_R2.fq,Control_2_R2.fq,Control_3_R2.fq,Treated_1_R2.fq,Treated_2_R2.fq,Treated_3_R2.fq --CPU 4 --trimmomatic --normalize_reads --normalize_by_read_set --output trinity &>log00.txt`

**Output of assembly fasta files:**

When Trinity completes (this will take a few minutes), it will create a 'Trinity.fasta' output file in your output directory.

The FASTA sequence header for each of the transcripts contains the identifier for the transcript (eg. 'TRINITY_DN506_c0_g1_i1'), the length of the transcript, and then some information about how the path was reconstructed by the software by traversing nodes within the graph.

\>TRINITY_DN506_c0_g1_i1 len=171 path=[149:0-170] [-1, 149, -2]

TGAGTATGGTTTTGCCGGTTTGGCTGTTGGTGCAGCTTTGAAGGGCCTAAAGCCAATTGT
TGAATTCATGTCATTCAACTTCTCCATGCAAGCCATTGACCATGTCGTTAACTCGGCAGC
AAAGACACATTATATGTCTGGTGGTACCCAAAAATGTCAAATCGTGTTCAG


\>TRINITY_DN512_c0_g1_i1 len=168 path=[291:0-167] [-1, 291, -2]

ATATCAGCATTAGACAAAAGATTGTAAAGGATGGCATTAGGTGGTCGAAGTTTCAGGTCT

It is often the case that multiple isoforms will be reconstructed for the same 'gene'. Here, the 'gene' identifier corresponds to the prefix of the transcript identifier, such as 'TRINITY_DN506_c0_g1', and the different isoforms for that 'gene' will contain different isoform numbers in the suffix of the identifier (eg. TRINITY_DN506_c0_g1_i1 and TRINITY_DN506_c0_g1_i2 would be two different isoform sequences reconstructed for the single gene TRINITY_DN506_c0_g1). It is useful to perform certain downstream analyses, such as differential expression, at both the 'gene' and at the 'isoform' level, as we'll do later below.

**Question:**
* _After trimming and normalization, how many reads have been used in the final assembly (in percent)?_

**Exercise:**
* _Print a summary of the major headline statistics for your assembly_

# 4. Evaluating the quality of the assembly
There are several ways to quantitatively as well as qualitatively assess the overall quality of the assembly. Many of these are outlined on the [Trinity wiki](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Transcriptome-Assembly-Quality-Assessment).

## a. Assembly Statistics
You can count the number of assembled transcripts by using 'grep' to retrieve only the FASTA header lines and piping that output into 'wc' (word count utility) with the '-l' parameter to just count the number of lines.

`% grep '>' $trinity_out_dir/Trinity.fasta | wc -l`

It's useful to know how many transcript contigs were assembled, but it's not very informative. The deeper you sequence, the more transcript contigs you will be able to reconstruct. It's not unusual to assemble over a million transcript contigs with very deep data sets and complex transcriptomes, but as you 'll see below, a fraction of the transcripts generally best represent the input RNA-Seq reads.

**Question:**
* _How many total isoforms are represented in the assembly fasta files?_
* _How many “genes” are represented in the assembly fasta files?_

### ****Examine assembly stats****

Capture some basic statistics about the Trinity assembly:

`% $TRINITY_HOME/util/TrinityStats.pl $Trinity_out_dir/Trinity.fasta`

which should generate data as follows. Note your numbers may vary slightly, as the assembly results are not deterministic.

>\###############################

\## Counts of transcripts, etc.

\################################

Total trinity 'genes':	683

Total trinity transcripts:	687

Percent GC: 44.39

\########################################

Stats based on ALL transcript contigs:

\########################################

Contig N10: 742

Contig N20: 525

Contig N30: 423

Contig N40: 346

Contig N50: 300

Median contig length: 216

Average contig: 279.85

Total assembled bases: 192257

\#####################################################

\## Stats based on ONLY LONGEST ISOFORM per 'GENE':

\#####################################################

Contig N10: 728

Contig N20: 524

Contig N30: 420

Contig N40: 343

Contig N50: 296

Median contig length: 215

Average contig: 278.14

Total assembled bases: 189969

The total number of reconstructed transcripts should match up identically to what we counted earlier with our simple 'grep | wc' command. The total number of 'genes' is also reported - and simply involves counting up the number of unique transcript identifier prefixes (without the _i isoform numbers). When the 'gene' and 'transcript' identifiers differ, it's due to transcripts being reported as alternative isoforms for the same gene. In our tiny example data set, we reconstruct only a small number of alternative isoforms, though tackling an insect or mammal transcriptome would be expected to yield many alternative isoforms.

You'll also see 'Contig N50' values reported. The 'N50 statistic indicates that at least half of the assembled bases are in contigs of at least that contig length'.

Most of this is not quantitatively useful, and the values are only reported for historical reasons - it's simply what everyone used to do in the early days of transcriptome assembly. The N50 statistic in RNA-Seq assembly can be easily biased in the following ways:

•Overzealous reconstruction of long alternatively spliced isoforms: If an assembler tends to generate many different 'versions' of splicing for a gene, such as in a combinatorial way, and those isoforms tend to have long sequence lengths, the N50 value will be skewed towards a higher value.

•Highly sensitive reconstruction of lowly expressed isoforms: If an assembler is able to reconstruct transcript contigs for those transcirpts that are very lowly expressed, these contigs will tend to be short and numerous, biasing the N50 value towards lower values. As one sequences deeper, there will be more evidence (reads) available to enable reconstruction of these short lowly expressed transcripts, and so deeper sequencing can also provide a downward skew of the N50 value.

**Question:**
* _What is the average contig length and median contig length of your assembly? (Constructred from only the longest isoforms of each “gene”.)_

## b. Representation of reads
A high quality transcriptome assembly is expected to have strong representation of the reads input to the assembler. By aligning the RNA-Seq reads back to the transcriptome assembly, we can quantify read representation. Use the Bowtie2 aligner to align the reads to the Trinity assembly, and in doing so, take notice of the read representation statistics reported by the bowtie2 aligner.

First build a bowtie2 index for the Trinity assembly, required before running the alignment:

`%  bowtie2-build $Trinity_out_dir/Trinity.fasta Trinity_out_dir/Trinity.fasta`

Now, align the reads to the assembly:

`%   bowtie2 --local --no-unal -x $Trinity_out_dir/Trinity.fasta -q -1 $left_fastq_files_seperated_by_comma -2 $right_fastq_files_seperated_by_comma   | samtools view -Sb - | samtools sort -o - - > bowtie2.bam`

`bowtie2 --local --no-unal -x trinity/Trinity.fasta -q -1 Control_1_R1.fq,Control_2_R1.fq,Control_3_R1.fq,Treated_1_R1.fq,Treated_2_R1.fq,Treated_3_R1.fq -2 Control_1_R2.fq,Control_2_R2.fq,Control_3_R2.fq,Treated_1_R2.fq,Treated_2_R2.fq,Treated_3_R2.fq |samtools view -Sb |samtools sort -o -- >bowtie2.bam`

Generally, in a high quality assembly, you would expect to see at least ~70% aligned and at least ~70% of the reads to exist as proper pairs. 

**Question:**
* _What is the percent of reads that could be aligned back to the assembly?_

(Our tiny read set used here in this workshop does not provide us with a high quality assembly, as only ~30% of aligned reads are mapped as proper pairs - which is usually the sign of a fractured assembly. In this case, deeper sequencing and assembly of more reads would be expected to lead to major improvements here.)

**Optional: Using IGV to examine read support for assembled transcripts.**

Every assembled transcript is only as valid as the reads that support it. If you ever want to examine the read support for one of your favorite transcripts, you could do this using the IGV browser. [more info are here](https://github.com/trinityrnaseq/trinityrnaseq/wiki/RNA-Seq-Read-Representation-by-Trinity-Assembly)

## c. Benchmarking Universal Single-Copy Orthologs (http://busco.ezlab.org/)
BUSCOs are not particularly meaningful, but they do give an indication as to whether different assemblies (from the same organism) are comparable, at least in terms of completeness. Of course for an RNAseq assembly we don't necessarily expect all conserved single copy orthologs to be expressed in the sampled tissues/stage, but it is nonetheless a good “benchmark”.

Retrieve BUSCO:

`% git clone https://gitlab.com/ezlab/busco`

install BUSCO:

`% python setup.py install –user`

install dependents: NCBI BLAST +  HMMER (HMMER v3.1b2)+ search database(example data from termite, so we use arthropoda database [http://busco.ezlab.org/v2/datasets/arthropoda_odb9.tar.gz ])

edit configuration file:

`% cp config.ini.default config.ini`

run BUSCO

`% python /path/to/BUSCO_v1.22/BUSCO_v1.22.py -o busco -i Trinity.fasta -l\ /path/to/BUSCO_v1.22/arthropoda -m tran`

The short version of the results you can retrieve from “short.summary.txt”:

\# BUSCO version is: 3.0.0

\#  The  lineage  dataset  is:  sample  dataset  BUSCO  2.0  (Creation  date: 07.10.2016, number of species: 23, number of BUSCOs: 10)

\# To reproduce this run: python scripts/run_BUSCO.py -i sample_data/target.fa -o TEST -l sample_data/example -m genome -c 1 -f

\# Summarized benchmarking in BUSCO notation for file sample_data/target.fa

\# BUSCO was run in mode: transcriptom

   C:80.0%[S:80.0%,D:0.0%],F:0.0%,M:20.0%,n:10

   8 Complete BUSCOs (C)

   8 Complete and single-copy BUSCOs (S)

   0 Complete and duplicated BUSCOs (D)

   0 Fragmented BUSCOs (F)

   2 Missing BUSCOs (M)

10 Total BUSCO groups searched

**Questions:**
* _What is the BUSCO result for your assembly?_
* _What is the reason for an assembly showing a high percent of duplicated BUSCOs?_