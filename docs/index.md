# REclaim

Repeat expression from bulk and 10x Chromium RNA-seq.

## Install

Needs conda and Snakemake 8 or later.

```
git clone https://github.com/imallona/reclaim && cd reclaim
conda env create -f environment.yaml
conda activate reclaim
```

## Sample sheet

Tab-separated. Leave `fastq_2` empty for single-end reads.

```
sample	fastq_1	fastq_2
ctrl_1	ctrl_1_R1.fastq.gz	ctrl_1_R2.fastq.gz
kd_1	kd_1_R1.fastq.gz	kd_1_R2.fastq.gz
```

## Bulk

STAR and featureCounts, unique reads. About 56 GB of RAM.

```
reclaim quant --samples samples.tsv --technology bulk --outdir out --cores 8
```

## Bulk, low memory

salmon. About 12 GB of RAM.

```
reclaim quant --samples samples.tsv --technology bulk --outdir out --low-memory
```

## 10x Chromium

STARsolo. One row per lane.

```
sample	fastq_1	fastq_2
s1	s1_L001_R1.fastq.gz	s1_L001_R2.fastq.gz
s1	s1_L002_R1.fastq.gz	s1_L002_R2.fastq.gz
```

`fastq_1` is barcode and UMI. `fastq_2` is cDNA.

```
reclaim quant --samples samples.tsv --technology chromium --outdir out --cores 8
```

## Quick check

One chromosome. Dry run first.

```
reclaim quant --samples samples.tsv --technology bulk --outdir out \
    --chromosomes chr10 --dry-run
```

## Other genomes

UCSC names: hg38, hg19, mm39, mm10, rn7, dm6, danRer11, ce11.

```
reclaim quant --samples samples.tsv --technology bulk --outdir out --genome mm39
```

## Shared references

Indices are built once. Reuse them across runs.

```
reclaim quant --samples samples.tsv --technology bulk --outdir out2 \
    --references /data/reclaim_references
```

## Snakemake options

Arguments after `--` go to Snakemake.

```
reclaim quant --samples samples.tsv --technology bulk --outdir out \
    -- --rerun-incomplete --conda-prefix /data/conda_envs
```
