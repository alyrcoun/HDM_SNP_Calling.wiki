
# *Pseudoperonospora humuli* Genomic Analysis Pipeline

This document details the bioinformatics workflow executed on the ISAAC high-performance computing (HPC) cluster for processing whole-genome sequencing data of *Pseudoperonospora humuli* isolate **HDM31**. The goal of this pipeline is to trim raw reads, evaluate quality, align reads to the reference genome, call high-confidence single nucleotide polymorphisms (SNPs), construct an isolate-specific consensus FASTA, and validate diagnostic primer binding sites.

---

## 1. Directory Architecture

All analyses are executed within a structured, modular project directory to ensure reproducibility and clean output separation.

```text
/nfs/home/alyrcoun/hdm_isolate/
├── raw_data_hdm/                 # Raw paired-end FASTQ sequencing files
│   ├── HDM31_R1.fastq.gz
│   └── HDM31_R2.fastq.gz
├── wg_ref/                       # Reference genome sequence & indices
│   ├── P_humuli_ref.fasta
│   └── ncbi_dataset/             # Assembly metadata (GCA_003991265.1)
├── primers/                      # Diagnostic primer FASTA file (for downstream BLAST)
│   └── primers.fasta
└── hdm_analyses/                 # Main processing directory
    ├── 01_fastp/                 # Read trimming & adapter filtering
    ├── 02_fastqc/                # Quality control reports (raw & trimmed)
    ├── 03_bwamem2/               # Genome alignment (BAM file & indices)
    └── 04_consensus/             # Variant calling, consensus FASTA, & BLAST validation
```

## 2. Conda Environment & Session Management
All steps require tools installed within the `snps` Conda environment on ISAAC. To protect long-running jobs from network disruptions or SSH disconnections, each step is run inside GNU `screen`

```
# Activate required bioinformatics environment
conda activate snps

# Launch a new screen session
screen -S <session_name>

# Detach from an active screen session safely
# Keyboard shortcut: Press Ctrl + A, then D

# List active screen sessions
screen -ls

# Reattach to a detached screen session
screen -r <session_name>

# Force-reattach a session marked as 'Attached' after an SSH drop
screen -d -r <session_name>
```

## 3. Step-by-Step Bioinformatic Workflow
### Step 1: Read Quality Control & Trimming (`fastp` & `FastQC`)
Raw Illumina paired-end sequencing reads contain sequencing adapters, low-quality base calls at read ends, and potential PCR duplicates. `fastp` automatically performs adapter trimming, poly-G tail trimming, and sliding-window quality filtering (Phred Q >= 20). `FastQC` generates visual metrics (Phred quality score distribution, per-base GC content, and sequence duplication levels) pre- and post-trimming.
### Execution Commands
```
# Navigate to analyses root
cd /nfs/home/alyrcoun/hdm_isolate/hdm_analyses

# 1. Execute fastp trimming
mkdir -p 01_fastp && cd 01_fastp

fastp \
  -i /nfs/home/alyrcoun/hdm_isolate/raw_data_hdm/HDM31_R1.fastq.gz \
  -I /nfs/home/alyrcoun/hdm_isolate/raw_data_hdm/HDM31_R2.fastq.gz \
  -o HDM31_R1.trimmed.fastq.gz \
  -O HDM31_R2.trimmed.fastq.gz \
  --html HDM31.fastp.html \
  --json HDM31.fastp.json

# 2. Execute FastQC reports in a screen session
cd /nfs/home/alyrcoun/hdm_isolate/hdm_analyses
mkdir -p 02_fastqc && cd 02_fastqc

screen -S 01_fastqc
conda activate snps

fastqc -t 2 -o . /nfs/home/alyrcoun/hdm_isolate/raw_data_hdm/*.fastq.gz
fastqc -t 2 -o . ../01_fastp/*.trimmed.fastq.gz

# Detach: Press Ctrl + A, then D
```

## Step 2: Whole-Genome Read Alignment (`bwa-mem2` & `samtools`)
`bwa-mem2` leverages SIMD vectorization to align high-quality trimmed reads against the P. humuli reference genome. The resulting Sequence Alignment Map (SAM) stream is sorted by chromosomal coordinates and compressed into Binary Alignment Map (BAM) format using `samtools sort`.

To avoid pipe failures and storage errors when merging chunked sorting blocks, an explicit temporary scratch directory (`-T ./tmp_sort/hdm31_tmp`) is specified.

### Command-Line Flag Breakdown

`-t 2`: Uses 2 CPU threads for parallel alignment and sorting.

`-R "@RG\tID:HDM31\tSM:HDM31\tPL:ILLUMINA"`: Assigns Read Group header tags required by downstream variant callers.

`-T ./tmp_sort/hdm31_tmp`: Specifies an isolated temporary directory for intermediate sorting blocks to prevent merge file-handle corruptions.

`samtools index`: Creates spatial coordinate indices (.bai) enabling fast random access.

`samtools flagstat`: Generates alignment rate metrics and paired-read mapping percentages.

### Execution Commands
```
# Navigate to alignment directory
cd /nfs/home/alyrcoun/hdm_isolate/hdm_analyses/03_bwamem2

# Launch screen session
screen -S 02_align
conda activate snps

# Create temporary directory for sorting blocks
mkdir -p tmp_sort

# Run bwa-mem2 piped directly into samtools sort
bwa-mem2 mem \
  -t 2 \
  -R "@RG\tID:HDM31\tSM:HDM31\tPL:ILLUMINA" \
  P_humuli_ref.fasta \
  ../01_fastp/HDM31_R1.trimmed.fastq.gz \
  ../01_fastp/HDM31_R2.trimmed.fastq.gz \
| samtools sort -@ 2 -T ./tmp_sort/hdm31_tmp -o HDM31.sorted.bam -

# Index sorted BAM file
samtools index HDM31.sorted.bam

# Compute alignment metrics
samtools flagstat -@ 2 HDM31.sorted.bam > HDM31.flagstat.txt

# Clean up temporary directory
rm -rf tmp_sort

# Detach: Press Ctrl + A, then D
```

## Step 3: Variant Calling & Isolate Consensus Construction
`bcftools mpileup` scans the aligned BAM file, calculates genotype likelihoods across genomic positions, and passes raw pileup data to `bcftools call`. High-confidence SNPs are filtered using mapping quality (MQ >= 40) and read depth (DP >= 10) thresholds to eliminate false positives resulting from paralogs or misalignments. `bcftools consensus` then incorporates these verified isolate-specific variants into the reference backbone, creating a customized genome sequence (`HDM31_consensus.fasta`).
```
# Navigate to consensus directory
cd /nfs/home/alyrcoun/hdm_isolate/hdm_analyses
mkdir -p 04_consensus && cd 04_consensus

# Launch screen session
screen -S 03_consensus
conda activate snps

# 1. Generate raw genotype likelihoods and call variants
bcftools mpileup -Ou -q 5 -f ../03_bwamem2/P_humuli_ref.fasta ../03_bwamem2/HDM31.sorted.bam | \
bcftools call -m -v -Oz -o HDM31.raw.vcf.gz

bcftools index HDM31.raw.vcf.gz

# 2. Filter for high-confidence SNPs
bcftools filter -i 'TYPE="snp" & INFO/MQ>=40 & FORMAT/DP>=10' -Oz -o HDM31.filtered.vcf.gz HDM31.raw.vcf.gz
bcftools index HDM31.filtered.vcf.gz

# 3. Construct custom isolate consensus genome
bcftools consensus -f ../03_bwamem2/P_humuli_ref.fasta HDM31.filtered.vcf.gz > HDM31_consensus.fasta

# Detach: Press Ctrl + A, then D
```
## Step 4: Diagnostic Primer Validation
To evaluate whether established diagnostic PCR primers maintain 100% sequence identity against isolate HDM31, a local BLAST database is built from `HDM31_consensus.fasta`. The short primer sequences (`primers.fasta`) are queried against this database using the specialized `blastn-short` task parameters optimized for short oligos (< 30 bp).

### Output Column Format (`-outfmt 6`)
`qseqid`: Primer query name
`sseqid`: Target contig/scaffold ID in HDM31 consensus
`pident`: Percent sequence identity
`length`: Alignment length (bp)
`mismatch`: Number of mismatched bases
`gapopen`: Number of gap openings
`qstart / qend`: Primer start/end coordinates
`sstart / send`: Target genome binding coordinates
`evalue`: Expect value
`bitscore`: Bit score

```
cd /nfs/home/alyrcoun/hdm_isolate/hdm_analyses/04_consensus

# Launch screen session
screen -S 04_blast
conda activate snps

# 1. Format HDM31 consensus sequence as a local BLAST database
makeblastdb \
  -in HDM31_consensus.fasta \
  -dbtype nucl \
  -out HDM31_consensus_db

# 2. Align diagnostic primers against HDM31 consensus genome
blastn \
  -query /nfs/home/alyrcoun/hdm_isolate/primers/primers.fasta \
  -db HDM31_consensus_db \
  -task blastn-short \
  -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore" \
  -out HDM31_primer_blast_results.txt

# View primer binding results
cat HDM31_primer_blast_results.txt
```

