# Methods

## Command line and config

`reclaim quant` counts repeats and genes from FASTQ files, and `reclaim simulate` writes simulated reads with their true counts. Both write `reclaim_config.yaml` in the output folder and run the Snakemake workflow. Bulk and Smart-seq2 reads go through STAR and featureCounts with unique reads, one sample or cell per file or pair. 10x Chromium reads go through STARsolo. `--low-memory` selects salmon for bulk and Smart-seq2.

On whole-genome human runs the STAR index build peaked at 55 GB of RAM and alignment at 30 GB. The salmon index and quantification of all repeats peaked at 11.5 GB.

The workflow has five modes, set by `pipeline_type` in a config: `simulation` (simulate, quantify with every aligner, score), `bulk`, `sc`, `noise_report` and `de_simulation`. Config keys:

- `base`: output directory. `indices_base`: references and indices, shared across runs.
- `reference.assembly`, `reference.ensembl_release`, `reference.chromosomes` (empty keeps the whole genome).
- `feature_sets`: `genes`, `repeats`, `genic_repeats`, `intergenic_repeats`. `granularities`: `locus`, `gene_id`, `family_id`, `class_id`.
- `dataset.samples`: per sample, SRA runs (`srrs`) or local files: `fastq_1` and `fastq_2` for bulk, `cb_fastqs` and `cdna_fastqs` (one per lane) for Chromium.
- `real_data.library_layout`: `paired` or `single`. `real_data.max_spots`: keeps the first spots of each SRA run. `real_data.cb_length`, `umi_length`: barcode and UMI lengths.
- `simulation`: `technology`, `n_cells`, `n_expressed_per_cell`, `read_length`, `mutation_rate`, `seed`.
- `aligners` and `aligner_params.<aligner>.multimapper_modes`.
- `sc_count_mode`: `per_featureset` or `tagcount`, see STARsolo below.
- `resources.max_threads`, `resources.max_mem_mb`: budget of the alignment rules. `--resources mem_mb=N` caps their concurrent sum.
- `report`: optional R Markdown file rendered on the count tables.
- `extra_modules`: Snakemake files included after the simulation modules.

## Reference

The genome and gene annotation come from Ensembl, and the RepeatMasker track from UCSC is converted to GTF. Chromosome names follow Ensembl, without the `chr` prefix. With `filter_genic`, bedtools splits the repeats into `genic_repeats` (overlapping a gene body) and `intergenic_repeats`, and lists the genes that overlap a repeat.

Counts are reported at four levels:

| Level | RepeatMasker field | Example |
|---|---|---|
| locus | transcript_id | AluSz6_dup1 |
| gene_id | gene_id | AluSz6 |
| family_id | family_id | Alu |
| class_id | class_id | SINE |

## Simulation

Reads are sampled from repeat loci of the RepeatMasker annotation. Each cell expresses a random set of loci, between 0.7 and 1.3 times `n_expressed_per_cell`. The count of a locus is geometric with mean 5, capped at 50. A read is a uniformly placed subsequence of the locus, and each base is substituted with probability `mutation_rate`. Loci shorter than 50 bp or with more than 10% N bases are not used.

Smart-seq2 writes one FASTQ per cell. Chromium writes one read pair: read 1 has a 16 bp barcode and a 12 bp UMI, read 2 the cDNA. `ground_truth.tsv` has one row per cell and expressed repeat, with its family and class.

## Quantifiers

### STAR and STARsolo

Bulk reads are aligned with STAR and counted with featureCounts. Single-cell reads use STARsolo, `soloType SmartSeq` or `CB_UMI_Simple`, with the repeat or gene annotation as `sjdbGTFfile`. `--soloMultiMappers` is `Unique` or `EM`; Smart-seq2 has no EM mode.

With `sc_count_mode: per_featureset` (default) STARsolo runs once per sample and feature set. With `tagcount` it runs once per sample on the gene annotation, and `sc_count_features.py` recounts the BAM against each repeat annotation. The recount keeps the barcodes STARsolo retained, collapses UMIs one mismatch apart as STARsolo does, and writes family and class matrices next to the gene_id one. In its `multi` mode a read with NH alignments adds 1/NH to each; this is not the EM of STARsolo. Smart-seq2 has no UMIs, so every read counts and only read 1 of a pair is used.

### kallisto and salmon

Both index the repeat sequences as a transcriptome. Bulk and Smart-seq2 run `kallisto quant` or `salmon quant` per sample or cell; single-end kallisto takes the fragment length and its standard deviation from `real_data.fragment_length` and `fragment_sd` (200 and 20). Chromium runs `kallisto bus` with bustools, or `salmon alevin`.

### Bowtie 2

Each repeat locus is a separate reference sequence. Reads are aligned with `bowtie2 -a` and counted per reference with `samtools idxstats`. For Chromium, `umi_tools` attaches barcodes and UMIs and removes duplicates before counting.

## Evaluation

Each quantifier's output is converted to a feature by cell table, and `evaluate.py` compares it with the truth aggregated to the same level. Metrics are Pearson and Spearman correlation, log1p RMSE, precision, recall, F1, Jaccard index and specificity. They are computed overall, per cell and per repeat class. Wall time, CPU time and peak memory come from the Snakemake benchmark files. `evaluation_report.Rmd` renders the report and writes its tables as CSV. `noise_sweep_report.Rmd` plots the metrics against the mutation rate across runs.

## Differential expression benchmark

`de_simulation` resamples gene and repeat counts of a real run over a grid of library sizes and plants known fold changes. Repeats are tested with edgeR quasi-likelihood F tests under four normalizations:

- none.
- TMM on the repeat counts.
- TMM on the gene counts, with library sizes and factors transferred to the repeats.
- RUVg with k factors, estimated on the least significant genes.

Power, false positive rate and recovered fold change are reported per method. A second scenario plants a large same-sign set of changes weighted toward LINE, SINE, LTR and Retroposon repeats.
