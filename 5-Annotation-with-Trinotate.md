# 5. Annotation with Trinotate (http://trinotate.github.io/) 
Trinotate is a comprehensive annotation suite designed for automatic functional annotation of transcriptomes, particularly de novo assembled transcriptomes, from model or non-model organisms. Trinotate makes use of a number of different well referenced methods for functional annotation including homology search to known sequence data (BLAST+/SwissProt), protein domain identification (HMMER/PFAM), protein signal peptide and transmembrane domain prediction (signalP/tmHMM), and leveraging various annotation databases (eggNOG/GO/Kegg databases). All functional annotation data derived from the analysis of transcripts is integrated into a SQLite database which allows fast efficient searching for terms with specific qualities related to a desired scientific hypothesis or a means to create a whole annotation report for a transcriptome.

Details in how to install programs and dependencies can be found [here](http://trinotate.github.io/). In this practical, in order to save time, we just need to install the following programs:

Trinotate, TransDecoder, NCBI BLAST+, HMMER/PFAM, tmhmm v2
## a. Bioinformatics analyses to gather evidence for potential biological functions
### Identification of likely protein-coding regions in transcripts
TransDecoder is a tool built to identify likely coding regions within transcript sequences. It identifies long open reading frames (ORFs) within transcripts and scores them according to their sequence composition. Those ORFs that encode sequences with compositional properties (codon frequencies) consistent with coding transcripts are reported. Here is more info about [TransDecoder](https://github.com/TransDecoder/TransDecoder/wiki).

Copy and Install transdecoder program.

`% git clone https://github.com/TransDecoder/TransDecoder.git`

`% make`

Running TransDecoder is a two-step process. First run the TransDecoder step that identifies all long ORFs.

`% $TRANSDECODER_HOME/TransDecoder.LongOrfs -t Trinity.fasta`

Now, run the step that predicts which ORFs are likely to be coding.

`% $TRANSDECODER_HOME/TransDecoder.Predict -t Trinity.fasta`

You'll now find a number of output files containing 'transdecoder' in their name:

`%  ls -1 |grep transdecoder`

The file we care about the most here is the 'Trinity.fasta.transdecoder.pep' file, which contains the protein sequences corresponding to the predicted coding regions within the transcripts.

Go ahead and take a look at this file:

`%   less Trinity.fasta.transdecoder.pep`

There are a few items to take notice of in the above peptide file. The header lines includes the protein identifier composed of the original transcripts along with '|m.(number)'. The 'type' attribute indicates whether the protein is 'complete', containing a start and a stop codon; '5prime_partial', meaning it's missing a start codon and presumably part of the N-terminus; '3prime_partial', meaning it's missing the stop codon and presumably part of the C-terminus; or 'internal', meaning it's both 5prime-partial and 3prime-partial. You'll also see an indicator (+) or (-) to indicate which strand the coding region is found on, along with the coordinates of the ORF in that transcript sequence.
This .pep file will be used for various sequence homology and other bioinformatics analyses below.

**Questions:**
* _How many proteins are predicted for your assembly in total?_
* _How many predicted proteins are complete, 5prime partial, and 3prime partial?_

### Sequence database prep
Trinotate relies heavily on SwissProt and Pfam, and custom protein files are generated as described below to be specifically used with Trinotate. You can obtain the protein database files by running this Trinotate build process. This step will download several data resources including the latest version of swissprot, pfam, and other companion resources, create and populate a Trinotate boilerplate sqlite database (Trinotate.sqlite), and yield uniprot_sprot.pep file to be used with BLAST, and the Pfam-A.hmm.gz file to be used for Pfam searches. Run the build process like so:

` % TRINOTATE_HOME/admin/Build_Trinotate_Boilerplate_SQLite_db.pl  Trinotate `

and once it completes, it will provide to you:

         Trinotate.sqlite
 
         uniprot_sprot.pep
 
         Pfam-A.hmm.gz 

Prepare the protein database for blast searches by:

 `% makeblastdb -in uniprot_sprot.pep -dbtype prot `

Uncompress and prepare the Pfam database for use with hmmscan like so:

`% gunzip Pfam-A.hmm.gz`

`% hmmpress Pfam-A.hmm`

### Sequence homology searches
Blastx is a program that enables sequence searching against a vast database of publically  available nucleotide sequence data. HMMER is used for searching sequence databases for sequence homologs, and for making sequence alignments. It implements methods using probabilistic models called profile hidden Markov models (profile HMMs). 

Let's run blastx again to capture likely homolog information, and we'll use our E-value threshold to 1e-3.

`% blastx -db $uni_sprot_contain_folder/unisprot.pep -query $trinity_out_dir/Trinity.fasta -num_threads 2 – max_target_seqs 1 -outfmt 6 -evalue 1e-3  > swissprot.blastx.outfmt6`

next, let's look for sequence homologies by just searching our predicted protein sequences rather than using the entire transcript as a target:

`% blastp -query Trinity.fasta.transdecoder.pep  -db $uni_sprot_contain_folder/uni_sprot.pep -num_threads 2 `
`-max_target_seqs 1 -outfmt 6 -evalue 1e-3  > swissprot.blastp.outfmt6`

Using our predicted protein sequences, let's also run a HMMER search against the Pfam database, and identify conserved domains that might be indicative or suggestive of function:

`% hmmscan --cpu 2 --domtblout TrinotatePFAM.out  $Pfam_contain_folder/Pfam-A.hmm Trinity.fasta.transdecoder.pep`

Note, hmmscan might take a few minutes to run.

### Computational prediction of sequence features
The signalP and tmhmm software tools are very useful for predicting signal peptides (secretion signals) and transmembrane domains, respectively. Here we just run tmhmm for saving time.

Running tmHMM to predict transmembrane regions:

`% tmhmm --short < transdecoder.pep > tmhmm.out`

## b. Preparing and Generating a Trinotate Annotation Report
Generating a Trinotate annotation report involves first loading all of our bioinformatics computational results into a Trinotate SQLite database. The Trinotate software provides a boilerplate SQLite database called 'Trinotate.sqlite' that comes pre-populated with a lot of generic data about SWISSPROT records and Pfam domains (and is a pretty large file consuming several hundred MB). Below, we'll populate this database with all of our bioinformatics computes and our expression data.

### Preparing Trinotate (loading the database)
Copy the provided Trinotate.sqlite boilerplate database into your Trinotate working directory.

Load your Trinotate.sqlite database with your Trinity transcripts and predicted protein sequences:

`%  $TRINOTATE_HOME/Trinotate Trinotate.sqlite init -- gene_trans_map ../trinity_out_dir/Trinity.fasta.gene_trans_map `
`--transcript_fasta ../Trinity_out_dir/Trinity.fasta --transdecoder_pep Trinity.fasta.transdecoder.pep`

Load in the various outputs generated earlier:

`%  $TRINOTATE_HOME/Trinotate Trinotate.sqlite LOAD_swissprot_blastx swissprot.blastx.outfmt6`

`%  $TRINOTATE_HOME/Trinotate Trinotate.sqlite LOAD_swissprot_blastp swissprot.blastp.outfmt6`

`%  $TRINOTATE_HOME/Trinotate Trinotate.sqlite LOAD_pfam TrinotatePFAM.out`

`%  $TRINOTATE_HOME/Trinotate Trinotate.sqlite LOAD_tmhmm tmhmm.out`

### Generate the Trinotate Annotation Report

`% $TRINOTATE_HOME/Trinotate Trinotate.sqlite report > Trinotate.xls`

The above file can be very large. It's often useful to load it into a spreadsheet software tools such as MS-Excel. If you have a transcript identifier of interest, you can always just 'grep' to pull out the annotation for that transcript from this report.

**Questions:**
* _How many transcripts could be annotated by blastx? by blastp? by hmmsearch? and by tmhmm?_
* _How many transcripts could be annotated by at least one of the searching methods?_