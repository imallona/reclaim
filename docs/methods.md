# Methods

## Overview

A single Snakefile drives five pipeline modes selected by `pipeline_type` in the config.

The simulation pipeline generates reads from repeat loci (SmartSeq2 or 10x Chromium), aligns them with four tools, and evaluates quantification accuracy against ground truth.

The bulk pipeline downloads FASTQs from SRA via fasterq-dump. Reads are aligned with STAR, kallisto, and salmon. Read layout is controlled by `real_data.library_layout`: `paired` (R1 + R2) or `single` (R1 only). Paired-end runs use `bulk_paired.snmk`. Single-end runs use `bulk_single.snmk`, which passes `--single --fragment-length --sd` to kallisto and `--unmatedReads` to salmon.

The sc pipeline downloads 10x Chromium FASTQs from SRA with `fasterq-dump --include-technical`. File numbering follows fasterq-dump conventions. File `_1` is the index read and is discarded. The CB+UMI and cDNA reads are selected via `sc_cbumi_index` and `sc_cdna_index` (defaults 2 and 3, matching 10x Chromium v2/v3). STARsolo (CB_UMI_Simple) and kallisto|bustools quantify genic and intergenic repeat annotations.

The de_simulation pipeline is a count-level power benchmark. It loads pre-computed gene and repeat count TSVs from a real run, fits NB parameters, and resamples count matrices over a 2D grid of gene and repeat library size scalers, planting a known fold change at a fixed feature set. It scores no-norm, TMM, and RUVg(k=1..k_max) for power and FPR.

## Command line and config

`reclaim quant` writes `reclaim_config.yaml` in the output folder and runs the bulk or sc pipeline on local FASTQ files. A sample of `dataset.samples` lists SRA runs (`srrs`) or local files: `fastq_1` and `fastq_2` for bulk, `cb_fastqs` and `cdna_fastqs` (one file per lane) for Chromium. The default aligner is STAR (bulk) or STARsolo (Chromium); `--low-memory` selects salmon for bulk. On whole-genome human runs the STAR index build peaked at 55 GB and alignment at 30 GB of RAM; the salmon index and quantification of all repeats peaked at 11.5 GB.

Config keys:

- `pipeline_type`: `simulation`, `bulk`, `sc`, `noise_report`, or `de_simulation`.
- `base`: output directory of the run. `indices_base`: directory of references and indices, shared across runs.
- `feature_sets`: `genes`, `repeats`, `genic_repeats`, `intergenic_repeats`. `granularities`: `locus`, `gene_id`, `family_id`, `class_id`.
- `reference.chromosomes`: restricts the reference; empty keeps the whole genome.
- `simulation.mutation_rate`: per-base substitution rate of simulated reads.
- `real_data.library_layout`: `paired` (default) or `single`. `real_data.max_spots`: keeps the first spots of each SRA run.
- `real_data.sc_cbumi_index`, `sc_cdna_index`: fasterq-dump file numbers of the barcode and cDNA reads (defaults 2 and 3). `cb_length`, `umi_length`: used by both STARsolo and kallisto bus.
- `resources.max_threads`, `resources.max_mem_mb`: budget of the alignment rules; pass `--resources mem_mb=N` to cap their concurrent sum.
- `report`: optional block rendering a user-supplied R Markdown file on the count tables.
- `extra_modules`: Snakemake files included after the simulation modules; each appends a function returning its targets to `extra_module_outputs`.

## Reference preparation

Genome sequence (GRCh38), gene annotation (Ensembl GTF), and repeat annotation (RepeatMasker, UCSC RMSK format converted to GTF via makeTEgtf) are downloaded or provided by the user. All shared reference files and aligner indices sit under a single `indices_base` directory. Multiple runs with different simulation parameters (e.g. noise sweeps) reuse the same indices without rebuilding.

Internal files use bare chromosome names without the `chr` prefix (Ensembl convention).  UCSC-sourced files with `chr`-prefixed chromosome names are stripped at decompression time.

When `filter_genic` is enabled, three annotation subsets are produced using bedtools intersect:

- `genic_repeats`: repeat loci overlapping at least one gene body
- `intergenic_repeats`: repeat loci with no overlap to any gene body
- `repeat_harboring_genes`: gene records overlapping at least one repeat locus

These subsets are saved as GTF files for downstream filtering and stratified evaluation.

## Simulation

Reads are generated directly from repeat element loci defined in a RepeatMasker GTF annotation. The genome FASTA is streamed one chromosome at a time. Only chromosomes with at least one sampled locus are loaded into memory, which avoids holding the full genome in RAM.

For each simulated cell a random subset of repeat loci is drawn without replacement. The number of expressed loci per cell varies around a user-specified mean (`n_expressed_per_cell`, default 1000). The per-cell count is sampled uniformly from [0.7x, 1.3x] of that mean. The count assigned to each expressed locus comes from a geometric distribution with mean 5, truncated at 50.

Each read is a subsequence sampled uniformly at random from the repeat locus sequence. Substitution errors are introduced independently at each base with probability `mutation_rate` (default 0.001). A noise sweep runs four mutation rates (0%, 1%, 5%, 10%).

In SmartSeq2 mode each cell is written to a separate gzipped FASTQ file alongside a STARsolo-compatible manifest.

In Chromium mode cell barcodes are drawn at random (16 bp, matching 10x v3). A single paired-end FASTQ pair is generated: read 1 carries the cell barcode and UMI (12 bp), read 2 carries the cDNA.

Ground truth is a long-format TSV with one row per expressed (cell, repeat) pair. `family_id` and `class_id` columns come from the GTF. Only loci whose genome sequence is usable (< 10% N bases, >= 50 bp) appear in the ground truth.

## Quantification granularity

All repeat-aware aligners produce count matrices at configurable aggregation levels:

| Level     | RepeatMasker field | Example value |
|-----------|--------------------|---------------|
| locus     | transcript_id      | AluSz6_dup1   |
| gene_id   | gene_id            | AluSz6        |
| family_id | family_id          | Alu           |
| class_id  | class_id           | SINE          |

The `granularities` config key specifies which levels to compute.  Ground truth is aggregated to the same level before evaluation so metrics are always computed at matching resolution.

## Aligners and quantifiers

### STARsolo

STAR 2.7+ runs in SmartSeq (`soloType SmartSeq`) or Chromium (`soloType CB_UMI_Simple`) mode. A custom `sjdbGTFfile` selects the repeat or gene annotation. Multimapper handling is controlled by `--soloMultiMappers`: `Unique` (only uniquely mapping reads contribute) or `EM` (multimapping reads distributed by the EM algorithm).

For sc Chromium specifically, the alignment+counting architecture is configurable via the top-level config flag `sc_count_mode`. The two modes differ in how the per-feature_set count matrices are produced from the same fastqs.

`sc_count_mode: per_featureset` (default). One STARsolo run per `(sample, feature_set)`; `--sjdbGTFfile` is the feature_set's own GTF; `--soloFeatures Gene` emits the count matrix natively. Multi mode uses STARsolo's iterative `EM` redistribution. Outputs land at `<base>/starsolo/<sample>/<mode>_<feature_set>/`.

`sc_count_mode: tagcount`. One STARsolo run per library, aligned with `genes.gtf` for splice junctions and gene counting. The resulting BAM (with `CB` and `UB` tags for Chromium, `CB` only for SmartSeq2) is then re-counted by `workflow/scripts/sc_count_features.py` against each repeat feature_set GTF. This avoids three independent STAR alignments per library, and splice junctions are inferred from the gene model only (not from repeat GTFs, which would otherwise inject spurious junctions). The recount is constrained to repeat feature_sets (`repeats`, `genic_repeats`, `intergenic_repeats`); at `(genes, gene_id)` STARsolo's own `Solo.out/Gene/{filtered,raw}/matrix.mtx` is canonical and re-counting there would duplicate work. Outputs land at `<base>/starsolo_tagcount/<sample>/<mode>_<feature_set>/`.

The same recount path serves both Chromium and SmartSeq2 simulations through two technology-specific modules. `starsolo_tagcount.snmk` handles Chromium: the BAM carries real UMIs in `UB`, the script runs with `--umi-dedup 1mm_all` (default) or `exact`, and the whitelist is the EmptyDrops_CR-passed `Solo.out/Gene/filtered/barcodes.tsv` for real-data sc, or `raw/barcodes.tsv` for simulations (which run `--soloCellFilter None`). `smartseq2_tagcount.snmk` handles SmartSeq2: STARsolo SmartSeq2 emits one BAM per library where each read carries `CB` from the manifest cell-id (no `UB`, no real UMIs); the script runs with `--umi-dedup none`, the whitelist is `raw/barcodes.tsv` (= manifest cell list).

Options of the recount script `sc_count_features.py`:

- Indexing level. The GTF is parsed at the broadest available feature_type (gene > transcript > exon). Gene-level indexing means a read sitting in an intron still counts toward its parent gene, mirroring STARsolo's `GeneFull` semantics. Repeat GTFs use exon-only entries (one exon per repeat locus) so the entire repeat span is covered by definition.
- Cell barcode whitelist. Restricting to the CBs that STARsolo's gene-counting pass already retained avoids the multi-million-row unfiltered all-CB matrix.
- UMI deduplication (`--umi-dedup`). `1mm_all` is the default and matches STARsolo's `--soloUMIdedup 1MM_All`: per `(CB, gene_id)`, UMIs within Hamming-1 of each other collapse via union-find before counting. `exact` counts distinct UB strings without collapsing and does not collapse sequencing errors in UMIs. `none` skips UMI bucketing entirely: each BAM record is keyed by a per-record synthetic UB (`(qname, ref_start)`) so every record contributes its weight (1.0 in unique mode, 1/NH in multi mode). This is the SmartSeq2 path. For paired-end SmartSeq2 BAMs, only R1 is counted (the script skips records with `is_paired` and `is_read2` set) so a fragment is not double-counted across its two ends. Without UMIs no duplicates are removed.
- Multimapper handling (`--multimapper`). `unique` skips `NH > 1` reads and is identical to STARsolo's `Unique`. `multi` includes `NH > 1` reads with weight `1/NH` per alignment record. This is non-iterative and linear-cost, unlike STARsolo's `--soloMultiMappers EM` which iterates a redistribution step. The two definitions differ systematically: EM concentrates weight on genes with strong unique-mapper support, `1/NH` spreads it uniformly across the candidate loci.
- Granularity outputs. When the GTF carries `family_id` and/or `class_id` attributes (the repeat GTFs do; Ensembl genes do not), the script emits per-granularity matrices alongside the gene_id matrix, at `Solo.out/Gene_family_id/raw/` and `Solo.out/Gene_class_id/raw/`. The rollup is post-UMI-dedup at the gene_id level.
- Parallelism. One worker per BAM contig; each worker holds its own pysam handle (handles are not fork-safe) and processes one chromosome.

### Kallisto

For SmartSeq2 (simulation) and bulk single-end, `kallisto quant` runs per sample against a repeat-sequence pseudo-transcriptome. Single-end bulk passes `--single --fragment-length --sd`. Fragment length and standard deviation are set via `real_data.fragment_length` and `real_data.fragment_sd` (defaults 200 and 20). Per-sample `abundance.tsv` files are merged and aggregated at the requested granularity.

For bulk paired-end, `kallisto quant` is run without `--single`, passing both R1 and R2.

For 10x Chromium, `kallisto bus` runs on the combined R1/R2 files. The resulting BUS file is sorted and corrected with bustools. Per-cell count matrices are produced with `bustools count`.

### Alevin (Salmon)

For SmartSeq2 and bulk paired-end, `salmon quant` runs per sample in quasi-mapping mode. `-1` and `-2` pass the two mates. `--minAssignedFrags 1` stops Salmon from exiting when few reads map.

For bulk single-end, `salmon quant` is run with `--unmatedReads` instead of `-1`/`-2`.

For 10x Chromium, `salmon alevin` is run in Chromium v3 mode using the repeat pseudo-transcriptome index.  Output is converted by `normalize_alevin_chromium.py`.

### Bowtie2: pseudo-genome approach

Bowtie2 is indexed against a pseudo-genome FASTA where each repeat locus is its own reference sequence, named `transcript_id::chrom:start-end(strand)`. Reads align with `bowtie2 -a` (all alignments). Per-locus counts come from `samtools idxstats`, which counts alignments per reference without coordinate lookup.

Bowtie2 does not use the `sc_count_features.py` tagcount path. Tagcount maps an alignment's `(chrom, ref_start)` to a feature interval in a real-genome GTF; a bowtie2 BAM has its references in pseudo-genome space (one contig per repeat locus). Bowtie2 keeps its own counting path: `samtools idxstats` for the repeat granularities and featureCounts (cell-chunked, GTF-chunked) for the genes feature_set in SmartSeq2.

For SmartSeq2, one BAM is produced per cell; featureCounts is then run on configurable cell chunks to limit peak memory.

For 10x Chromium, read 2 (cDNA) aligns to the repeat index. Cell barcode and UMI tags from read 1 are attached via `umi_tools extract`. UMI deduplication runs via `umi_tools dedup` before counting.

## Normalization

Each aligner's native output is converted to a common feature x cell TSV (rows = repeat features, columns = cell identifiers) by a per-aligner `normalize_*.py` script.  Only non-zero rows are written.  This format is the sole input to the evaluation step.

For 10x Chromium, kallisto and alevin normalization uses sparse accumulators. Only non-zero `{cell_index: count}` pairs are stored per feature group. Memory stays proportional to expressed pairs rather than O(features x cells).

The bowtie2 Chromium counting script streams the CB-tagged deduplicated BAM once via `samtools view`, accumulating `(barcode, feature)` counts in a sparse dict without per-cell BAM splitting.

### Repeat differential expression: TMM, gene_lib, and RUVg

Differential expression on the repeat count matrix is run with edgeR's quasi-likelihood (`glmQLFit` + `glmQLFTest`). Three normalization paths are available and compared in the count-level benchmark:

- TMM on repeats: `calcNormFactors(method = "TMM")` fit on the repeat matrix. Assumes most repeat subfamilies are not differentially expressed.
- gene_lib transfer: `calcNormFactors(method = "TMM")` fit on the gene matrix, then transferred to the repeat DGEList by setting `lib.size` and `norm.factors` from the gene fit. The repeat matrix never sees its own size factors. Used when many repeats co-move and the "most features not DE" assumption is suspect (the gene matrix still satisfies it). See `workflow/scripts/gene_lib_size_common.R::run_gene_lib_repeat_de`.
- RUVg(k): empirical controls picked from the gene matrix as the least-significant genes under a naive F-test on TMM-normalized gene counts; `RUVg(set, controls, k)` fits k unwanted-variation factors W; the repeat DE design becomes `~ W + group` (or `~ sample_block + W + group`). See `workflow/scripts/ruv_common.R`.

The count-level benchmark module exercises all three (plus a `none` path with `norm.factors = 1` as a lower bound) and exposes recovered logFC per planted feature so a bias slope can be computed per method.

### Coordinated-derepression scenario

The default count-level scenario plants a small, mixed-direction set of DE repeats. The coordinated-derepression scenario plants a large, same-sign set of DE repeats with class-weighted selection biased toward young polyA-competent retrotransposons (LINE, SINE, LTR, Retroposon). Recovered logFC is exported per (method, feature, replicate, grid cell) to `de_simulations_recovered_logfc.tsv.gz` and the report Rmd computes per-method bias slopes (recovered ~ planted) at the canonical depth cell.

## Evaluation

`evaluate.py` compares each aligner's count matrix against the simulation ground truth at three levels:

Global (one row per aligner x granularity): Pearson r, Spearman r, log1p RMSE, precision, recall, F1, Jaccard index, specificity.

Per cell: Pearson r and Spearman r computed separately for each cell across all repeat loci.

Per repeat class: All global metrics stratified by `class_id` (LINE, SINE, LTR, DNA transposon, satellite, etc.).

Compute resource metrics (wall time, CPU time, peak RSS, I/O) are read from Snakemake benchmark files and included in the summary table.

The `aggregate_global_metrics` rule concatenates all per-aligner global metric TSVs into a single `summary_global_metrics.tsv`.

An HTML report (`evaluation_report.html`) is rendered by `evaluation_report.Rmd` using `rmarkdown::render` with ggplot2 + patchwork. The report also writes CSV tables to `{eval_dir}/paper_csv/`: `global_metrics_long.csv` (tidy long format), `global_metrics_wide.csv`, `aligner_ranking_per_metric.csv` (rank per feature_set x granularity x metric, direction-aware), `best_aligner_per_metric.csv` (best, second, delta), `per_cell_metrics_summary.csv` (n, mean, median, sd, q25, q75 per aligner x granularity x feature_set), `per_class_metrics.csv`, and `resources_wide.csv`.

A separate noise sweep report (`noise_sweep_report.Rmd`) loads `summary_global_metrics.tsv` from each noise-level run and plots metric degradation as a function of mutation rate. It writes CSV tables to `{csv_outdir}/paper_csv/` (by default the directory of the HTML output): `noise_metrics_long.csv`, `noise_metrics_wide.csv` (columns per mutation rate), `noise_degradation_slopes.csv` (linear fit `value ~ mutation_rate` with slope, intercept, R^2, n_points per aligner x feature_set x granularity x metric), `noise_robustness_ranking.csv` (ranks aligners by shallowest slope for accuracy metrics), `per_cell_noise_summary.csv`, and `per_class_noise_metrics.csv`.
