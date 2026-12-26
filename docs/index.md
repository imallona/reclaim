# REclaim

Repeat expression from bulk and single-cell RNA-seq.

## Install

Needs conda and Snakemake 8 or later.

```
git clone https://github.com/imallona/reclaim && cd reclaim
conda env create -f environment.yaml
conda activate reclaim
```

## Bulk

STAR and featureCounts, unique reads. About 56 GB of RAM.

```
reclaim quant --bulk --outdir out \
    --fastq ctrl_R1.fastq.gz ctrl_R2.fastq.gz kd_R1.fastq.gz kd_R2.fastq.gz
```

Mates pair by `_R1`/`_R2` or `_1`/`_2`. Other files are single-end.

```
reclaim quant --bulk --fastq ctrl.fastq.gz kd.fastq.gz --outdir out
```

## Low memory

salmon. About 12 GB of RAM.

```
reclaim quant --bulk --fastq *.fastq.gz --outdir out --low-memory
```

## 10x Chromium

STARsolo. Lanes of a sample are joined.

```
reclaim quant --chromium --outdir out --fastq \
    s1_S1_L001_R1_001.fastq.gz s1_S1_L001_R2_001.fastq.gz \
    s1_S1_L002_R1_001.fastq.gz s1_S1_L002_R2_001.fastq.gz
```

Read 1 is barcode and UMI. Version 2 chemistry needs a flag.

```
reclaim quant --chromium --chemistry 10xv2 --fastq *.fastq.gz --outdir out
```

## Smart-seq2

One cell per file or pair.

```
reclaim quant --smartseq2 --fastq cells/*.fastq.gz --outdir out
```

## Sample sheet

Use it when file names do not pair.

```
sample	fastq_1	fastq_2
ctrl	run7_a.fastq.gz	run7_b.fastq.gz
kd	run8_a.fastq.gz	run8_b.fastq.gz
```

Tab-separated. Chromium takes one row per lane.

```
reclaim quant --bulk --samples samples.tsv --outdir out
```

## Simulate

Reads from repeat loci, with true counts.

```
reclaim simulate --chromium --chromosomes chr10 --outdir sim
reclaim simulate --smartseq2 --cells 50 --mutation-rate 0.01 --outdir sim
```

The sample sheet is written for you.

```
reclaim quant --chromium --samples sim/samples.tsv --chromosomes chr10 --outdir sim_counts
```

## Quick check

One chromosome. Dry run first.

```
reclaim quant --bulk --fastq *.fastq.gz --outdir out --chromosomes chr10 --dry-run
```

## Other genomes

UCSC names: hg38, hg19, mm39, mm10, rn7, dm6, danRer11, ce11.

```
reclaim quant --bulk --fastq *.fastq.gz --outdir out --genome mm39
```

## Shared references

Indices are built once. Reuse them across runs.

```
reclaim quant --bulk --fastq *.fastq.gz --outdir out2 --references /data/reclaim_references
```

## Snakemake options

Arguments after `--` go to Snakemake.

```
reclaim quant --bulk --fastq *.fastq.gz --outdir out -- --rerun-incomplete
```
