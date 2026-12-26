# Config files

Simulations and SRA downloads take a config.

```
cd workflow
snakemake --configfile configs/simulation_chromium.yaml --use-conda --cores 8
```

## Simulation

Reads from repeat loci, scored against the truth.

```yaml
pipeline_type: simulation
base: "../results/simulation_chromium"
indices_base: "../results/shared"
reference:
  assembly: hg38
  ensembl_release: "112"
  chromosomes: ["chr10"]
  genome_fasta: "../results/shared/refs/GRCh38.dna.primary_assembly.fa.gz"
  repeats_gtf: "../results/shared/refs/hg38_rmsk_TE.gtf.gz"
  genes_gtf: "../results/shared/refs/GRCh38.112.genes.gtf.gz"
simulation:
  technology: chromium
  n_cells: 100
  mutation_rate: 0.001
feature_sets: [repeats, genic_repeats, intergenic_repeats]
granularities: [gene_id, family_id]
aligners: [starsolo, kallisto, alevin, bowtie2]
resources:
  max_threads: 8
  max_mem_mb: 32000
```

Full examples are in `workflow/configs`.

## SRA runs, bulk

List runs instead of files.

```yaml
pipeline_type: bulk
real_data:
  library_layout: paired
dataset:
  samples:
    sample_a:
      srrs: [SRR000001]
aligners: [star]
```

## SRA runs, 10x Chromium

```yaml
pipeline_type: sc
real_data:
  technology: chromium
  chemistry: 10xv3
  cb_length: 16
  umi_length: 12
dataset:
  samples:
    GSM7230453:
      srrs: [SRR24314035, SRR24314036]
aligners: [starsolo]
```

## Local files in a config

```yaml
dataset:
  samples:
    sample_a:
      fastq_1: /data/a_R1.fastq.gz
      fastq_2: /data/a_R2.fastq.gz
```

Chromium takes one file per lane.

```yaml
dataset:
  samples:
    s1:
      cb_fastqs: [/data/s1_L001_R1.fastq.gz]
      cdna_fastqs: [/data/s1_L001_R2.fastq.gz]
```
