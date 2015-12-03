Here I will outline the steps I took in our recent paper:

Transcriptome sequencing reveals population differentiation in gene expression linked to functional traits and environmental gradients in South African shrub _Protea repens_" by Akman Melis, Carlson Jane E., Holsinger K., Latimer Andrew M., published in New Phytologist, 2015:

Please read through this wiki page when you are going over the scripts provided in the rep. Please keep in mind that most of the analyses was done on a cluster, not on my laptop, so the scripts I provide here should be modified according to the job submission set up of your local/or mostly non-local cluster.

Let's start!

## Sample download and merging small files

Genome centers usually deliver your sequences via ftp. Follow the instructions you were given and use mget function to download your files to your server/PC or other means of data storage. 

`mget *.fastq`

These might be in 1 file or multiple to enable faster download process. In order to concatenated these files, I use "cat" comment. One easy way without writing a for loop function is to use "ls" within the folder where you have your samples and than copy that to a text file, put cat at the beginning and finish with "> combined.fastq.gz". Pretty standard.

`cat File1.fastq.gz File2.fastq.gz File3.fastq.gz ... > combined.fastq.gz`

## Quality control and trimming

I this paper I used CLC Genomics Workbench to check the quality of my data and do quality and adapter trimming followed by demultiplexing of my multiplexed libraries. This is a commercial workbench and if you are aiming for a free version of these things here is what you can do:

### Quality control

Use fastqc for quality control. See http://www.bioinformatics.babraham.ac.uk/projects/fastqc/

`fastqc combined.fastq.gz`

This will produce a few files for you to look at. If you are running your scripts on a cluster, you might need to download them to your local computer. You can do this with scp:

`scp username@clustername/folder/combined_fastqc yourLocalFolder`

Simply unzip the folder and open the html document with your favorite browser. Since this is your raw data it might not look perfect, you will have some weird things going on especially at the start (up to 10 bp) which possibly arises from the random hexamers you are using for cDNA synthesis. Never mind these, we will trim them later.

### Quality trimming

I use trimmomatic to trim adapter sequences and low quality reads. Let's first unzip the files. 

`gzip combined.fastq.gz`

and create the adapter file. This is basically a fasta file with your 2 adapter sequences. Looks like this:
adapters.fa:

`>adapter1
ATCGATCGATCGATCGATCGAT
>adapter 2
TCGATGCATGACTAGATCATAT`

Ok now let's trimm!

`java -jar trimmomatic-0.33.jar SE yourFolder/combined.fastq combined_trimmed.fastq ILLUMINACLIP:adapters.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36`

### Demultiplexing

In case you multiplexed your libraries (and I bet you did), fastx toolkit has a perl script to demultiplex them. See http://hannonlab.cshl.edu/fastx_toolkit/commandline.html#fastx_barcode_splitter_usage
Please read the instructions and create your barcode sequences. It might come handy to include some keywords in your naming for barcodes such as treatments, populations, sampling day etc. Do not forget to add the specific sample codes. It looks something like this:

`cat combined_trimmed.fastq | fastx_barcode_splitter.pl --bcfile barcodes.txt --bol --prefix Exp1 --suffix .fastq --mismatches 1`

Here you can change a few things such as --bol, --prefix, --mismatches. For more info on options, read the manual.

This will create several files with your barcode names and an additional unmatched file where the program could not find any barcode sequences. When the codes finishes running it will print the number of mapped reads for each barcode. Examine this to see if your samples were evenly sequenced.

Ok, so that was the free version, let's get back to the methods in the paper.

## De-novo assembly

We used Trinity for the de-novo assembly and CAP3 to merge the two assemblies created: First from the pop level dataset and second from a single individual sequenced deeper. Details can be found in the paper. Here are the scripts I used.

First I did a digital normalization since the amount of reads I had was too much for trinity to handle. I did the normalization to both of the datasets, here I am giving a general script:

`normalize_by_kmer_coverage.pl --seqType fa --left forward.fasta --right reverse.fasta --pairs_together --PARALLEL_STATS --JM 300G --max_cov 50 --JELLY_CPU 16 --output normalizated`

After normalization the data is ready to be used in de-novo assembly with this script:

`Trinity.pl --seqType fa --left forward.normalized.fa --right reverse_normalized.fa --JM 300G --CPU 16 --output assembly1`

The next step here is to do an abundance estimationa nd filter out the contigs that do not meet our criteria of re-mapping:

`align_and_estimate_abundance.pl --transcripts assembly1/Trinity.fasta --seqType fa --left forward.fasta --right reverse.fasta --est_method RSEM --aln_method bowtie2 --debug --output_dir RSEM --trinity_mode --prep_reference`

I created 2 de-novo assemblies by using these scripts and then combined them and used a custom script written by Sonal Singhal and Ke Bi that uses CAP3, blat and cd-hit-est. You can get this script at https://github.com/MVZSEQ/denovoTargetCapturePopGen/blob/master/4-FinalAssembly. After combining and getting rid of the redundancies, now we are ready to annotate our transcriptome assembly.

## Annotation

I used two approaches for annotation. First one, simply blasting the contigs to Arabidopsis EST, was to use the best annotated reference out there to infer functionality of these contigs.

We will first make a database using Arabidopsis ESTs that you can download at TAIR.

`makeblastdb -in TAIR10ArabidopsisESTs -input_type fasta -dbtype nucl -title TAIR10 -out TAIR10`

Now we can map our contigs to Arabidopsis ESTs with this comment: 

`blastn -query combined_assembly_final.fasta -db TAIR10 -word_size 11 -gapopen 5 -gapextend 2 -reward 2 -penalty -3 -template_type coding -template_length 18 -window_size 40 -outfmt "7 qseqid qlen sseqid slen evalue bitscore score length pident nident mismatch positive gapopen gaps" -out combinedtoATESTdb.csv`

This will give you a csv file that you can have a look and see which contigs correspond to which Arabidopsis orthologs. Some contigs will have more than 1 hit, in that case I choose the one with the lowest e-value. And you will also have multiple contigs blasting to the same Arabidopsis ortholog. That's kind of inevitable since your non-model de-novo transcriptome assemly will hold big gene groups that look alike, or you will still have some redundancies since you cannot have a perfect de-novo assembly without a reference genome. Even if you do, you will observe similar patterns.

Now let's try to test how comprehensive this assembly is. One thing we can do is to check how many of the ultra conserved orthologs you will get. You can simply check the presence of Arabidopsis orthologs in your dataset from this paper:
Kozik A, Matvienko M, Kozik I, Van Leeuwen H, Van Deynze A, Michelmore R 2008. Eukaryotic ultra conserved orthologs and estimation of gene capture In EST libraries. Plant and Animal Genomes Conference. P6.

Or another thing we can do is to check how many orthologous groups we get in the assembly by comparing it to several other plant species that are sequenced. To do that we will use this program called OrthoMcl, but first we need to translate our nucleotide sequences to amino acids. We wil use transdecoder for this, that is a prohram within the whole great Trinity package.

http://transdecoder.github.io/

We will use the below script to do that:

`trinity-plugins/transdecoder/TransDecoder  -t combined_assembly_final.fasta --reuse --workdir transdecoder/  -m 60 --CPU 16 --MPI`

This will create a bunch of files that are intuitive to understand by their names. We will be using the fasta file that is called combined_assembly_final.fasta.transdecoder.pep for the ortholous peptide clustering with OrthoMcl.

## OrthoMCL

We will use the protocols described here for the orthologous group clustering. This can be rather complicated since you will have to create a repisitory with mcl. Do not be intimitated by this all the steps are explained very clearly in their website. If you are to do this on a cluster, do not forget to get help from the admins. They will know what to do. The first 4 steps as explained here were done by our admin on the cluster so I am not going to go into detail since my knowledge will not be sufficient to get you do all these on a cluster and if you choose to run it on your laptop the steps are pretty self-explanatory.  

http://lge.ibi.unicamp.br/Ortho_MCL_UserGuide.txt

Now let's look at the parts where you analyze your own data starting at step 5: adjusting your peptide bearing fasta files. Here in this study I use 6 including my study species but you can always have more or less species.

`orthomclAdjustFasta Pre my_orthomcl_dir/peptides/Prepens.fa 1

orthomclAdjustFasta Ath my_orthomcl_dir/peptides/Athaliana.fa 1

orthomclAdjustFasta Mtr my_orthomcl_dir/peptides/Mtruncatula.fa 1

orthomclAdjustFasta Osa my_orthomcl_dir/peptides/Osativa.fa 1

orthomclAdjustFasta Ptr my_orthomcl_dir/peptides/Ptrichocarpa.fa 1

orthomclAdjustFasta Sly my_orthomcl_dir/peptides/Slycopersicum.fa 1`

This will create a folder called compliantFasta with the new fasta files in. Now step 6:filtering these fasta files
for length and presence of stop codons.

`orthomclFilterFasta my_orthomcl_dir/compliantFasta/ 30 60`

This will create two fasta files called goodProteins.fasta and poorProteins.fasta. We will be using the goodProteins.fasta file for BLASTing them to each other. step 7:All-v-all BLAST. First we need to create a database as we do whenever we wanted use blast.

`makeblastdb -in goodProteins.fasta -input_type fasta -dbtype prot -title all_goodpeptides -out all_goodpeptides`

`blastall -p blastp -i my_orthomcl_dir/compliantFasta/goodProteins.fasta -d  all_goodpeptides -m 8 -e 1e-10 -v 100000 -b 100000 -a 64 -o my_orthomcl_dir/blast/blastpallresults`

Now step 8 that uses the blast results and creates another file that can be used in the clustering by this script:

`orthomclBlastParser my_orthomcl_dir/blast/blastpallresults_uniq my_orthomcl_dir/compliantFasta/ >> my_orthomcl_dir/similarSequences.txt`



Step 9: Load blast to the database by:

`orthomclLoadBlast my_orthomcl_dir/orthomcl.config my_orthomcl_dir/similarSequences.txt`

Step 10: finding orthologous pairs by:

`orthomclPairs my_orthomcl_dir/orthomcl.config my_orthomcl_dir/Pairs.log cleanup=no`

This step will take the most time.

Step 11: Dump pairs by:

`orthomclDumpPairsFiles my_orthomcl_dir/orthomcl.config`

Step 12: Mcl clustering the orthologous groups by:

`mcl my_orthomcl_dir/mclInput --abc -I 1.5 -o my_orthomcl_dir/mclOutput`

Step 13: Finally the last step to form your orthologous groups by:

`orthomclMclToGroups OrtGr_ 1 < mclOutput > groups.txt`

This will give you a single file with the contigs or genes in each orthologous group. Have a a look at the file. Now we want to know how many of these orthologous groups are shared between our species. I used a custom code to do that that is in the rep called name2orthGr.py





I did not go into detail on this part (OrthoMcl) since it is clear on their website but I should admit that I had the most trouble trying to run all of these with mcl. So if you encounter problems, do not give up and send me an e-mail. Ok now the annotation is ready and we jnow that we have a good transcriptome since we get many ultra conserved orthologs and orthologous groups with all the species we compared our species to, we can start the differential expression analysis first by mapping our reads to the transcriptome.

##Mapping the reads to the transcriptome with BWA-mem

I use bwa-mem because it is fast and accurate. Have a look at the manual for details:
http://bio-bwa.sourceforge.net/bwa.shtml
Other people use bowtie or bwa and they all work fine. As any other mapping we will first create an index. These are the scripts for running bwa-mem:

`bwa index -p assembly -a is combined_assembly_final.fasta`

This creates the index.

`bwa mem -t 64 -p -P -a assembly sample1.fastq > sample1.sam`

Now this maps your individual sample1.fastq to the index assembly and produces the sam file that includes the mapping results. For more about sam files, please see:
http://samtools.sourceforge.net/

This is a very useful website with many codes that will be helpful to you now or later. Now by using these tools we will filter and sort this sam file.

`samtools view -bS -F 0x0100 sample1.sam | samtools sort -m 30000000000 - sample1_sorted`

By doing this we excluded the multiple alignments and also changed the sam file into a bam file, which is yet another file format that is readable by text editors. But do not open it with text editors, because they are usually large. But rather go to the terminal and have a look at it with "less" and "tail".

The next thing to do is to convert this bam file to a sam file: 

`samtools view -h sample1_sorted.bam > sample1_sorted.sam`

Now this file can be used to count the reads and produce our count data for differential gene expression analysis.

I used the custom script countexpression.py I got from Simple Fool's guide here:

https://github.com/DeWitP/SFG/tree/master/scripts

'countxpression.py 20 20 summarystats.txt sample1_sorted.sam'

Do this for all your samples and you will see that there will be a text file for each of your sam file. Then you can combine these with another script from the same site: ParseExpression2BigTable.py

Now to run this script, you need a file with your contig names.

'ParseExpression2BigTable.py contigNames.txt combinedReads.txt *.txt'

This will produce your dataset that you can start using in your DE analyses.

##DE analyses

I am not going to go into detail on the DE analysis, I will rather put the R script in the repository in a couple of days after cleaning the script and editing the comments. 

##WGCNA

Same for the WGCNA. The manual is pretty explanatory so have a look at that and my script (I will upload after cleaning and making the comments clear). 




 



