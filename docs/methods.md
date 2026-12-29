# Methods

## Reference

Genome and genes come from Ensembl. Repeats come from the UCSC RepeatMasker track. Repeats are split by gene overlap with bedtools.

| Level | Example |
|---|---|
| locus | AluSz6_dup1 |
| gene_id | AluSz6 |
| family_id | Alu |
| class_id | SINE |

## Counting

| Input | Default | Alternatives |
|---|---|---|
| Bulk, Smart-seq2 | STAR, featureCounts, unique reads | salmon, kallisto |
| 10x Chromium | STARsolo, unique reads | STARsolo EM, kallisto bus, salmon alevin, Bowtie 2 |

kallisto and salmon index repeat sequences as transcripts. Bowtie 2 aligns to one sequence per locus.

`sc_count_mode: tagcount` aligns once on genes. Repeats are then recounted from the BAM. Multimappers add 1/NH per alignment.

Whole human genome, peak memory:

| Step | GB |
|---|---|
| STAR index | 55 |
| STAR alignment | 30 |
| salmon index, quantification | 11.5 |

## Simulation

Each cell expresses a random set of loci. Locus counts are geometric, mean 5, at most 50. Reads are uniform subsequences with random substitutions. Loci under 50 bp or over 10% N are skipped.

Smart-seq2 gives one FASTQ per cell. Chromium gives one pair: 16 bp barcode, 12 bp UMI, cDNA.

## Evaluation

Counts are compared with the truth at each level. Metrics: Pearson, Spearman, log1p RMSE, precision, recall, F1, Jaccard, specificity. Time and memory come from Snakemake benchmarks.

## Differential expression benchmark

Real counts are resampled and known fold changes planted. Repeats are tested with edgeR quasi-likelihood F tests. Normalizations: none, TMM on repeats, TMM on genes, RUVg.
