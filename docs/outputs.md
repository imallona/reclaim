# Outputs

## Bulk and Smart-seq2

One table per feature set and level.

```
out/counts/star_repeats_family_id_unique.tsv
out/counts/star_repeats_gene_id_unique.tsv
out/counts/star_genes_gene_id_unique.tsv
```

Rows are features. Columns are samples or cells.

| Level | Example |
|---|---|
| `class_id` | SINE |
| `family_id` | Alu |
| `gene_id` | AluSz6 |
| `locus` | AluSz6_dup1 |

Choose levels with `--granularities`.

```
reclaim quant --bulk --fastq *.fastq.gz --outdir out --granularities family_id class_id
```

## 10x Chromium

One matrix per sample and feature set.

```
out/starsolo/s1/unique_genes/Solo.out/Gene/raw/matrix.mtx
out/starsolo/s1/unique_genic_repeats/Solo.out/Gene/raw/matrix.mtx
out/starsolo/s1/unique_intergenic_repeats/Solo.out/Gene/raw/matrix.mtx
```

Multimapper counts sit next to them.

```
out/starsolo/s1/multi_genic_repeats/Solo.out/Gene/raw/UniqueAndMult-EM.mtx
```

## Run record

The config of the run is kept.

```
out/reclaim_config.yaml
out/logs/
out/benchmarks/
```

## Simulation

Reads, true counts and a sample sheet.

```
sim/simulations/chromium/R1.fastq.gz
sim/simulations/chromium/R2.fastq.gz
sim/simulations/chromium/ground_truth.tsv
sim/samples.tsv
```
