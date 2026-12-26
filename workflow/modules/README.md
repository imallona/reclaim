# workflow/modules/

Each `.snmk` file is a self-contained Snakemake module included by the main `Snakefile`. Modules are conditionally included based on `config['pipeline_type']` and `config['aligners']`.

## Module index

| module | active when | purpose |
|---|---|---|
| `download_references.snmk` | always | Download genome FASTA, genes GTF, and RepeatMasker annotation from Ensembl/UCSC |
| `reference.snmk` | always | Build indices (STAR, Kallisto, Salmon, Bowtie2), extract repeat/gene FASTAs, genic/intergenic filtering |
| `data_acquisition.snmk` | `pipeline_type: simulation` | SRA download rule of the simulation pipeline |
| `download_sra.snmk` | `pipeline_type: bulk` or `sc` | SRA download for real-data bulk and sc pipelines; honours `real_data.sc_cbumi_index` / `sc_cdna_index` for 10x Chromium splitting |
| `simulations.snmk` | `pipeline_type: simulation` | Simulate SmartSeq2 per-cell FASTQs or Chromium R1/R2 from repeat loci |
| `starsolo.snmk` | `starsolo` in aligners, simulation pipeline | STARsolo alignment (SmartSeq2 manifest or Chromium CB_UMI_Simple) |
| `starsolo_sc.snmk` | `starsolo` in aligners, sc pipeline | STARsolo CB_UMI_Simple for real 10x Chromium data |
| `kallisto.snmk` | `kallisto` in aligners, simulation pipeline | Kallisto pseudoalignment (per-cell for SS2, `kallisto bus` + bustools for Chromium) |
| `kallisto_sc.snmk` | `kallisto` in aligners, sc pipeline | `kallisto bus` + bustools for real 10x Chromium data |
| `alevin.snmk` | `alevin` in aligners, simulation pipeline | Salmon quant (per-cell for SS2) or salmon alevin (Chromium) |
| `bowtie2.snmk` | `bowtie2` in aligners, simulation pipeline | Bowtie2 alignment to repeat pseudo-genome + `samtools idxstats` counting |
| `bulk_paired.snmk` | `pipeline_type: bulk`, `library_layout: paired` | STAR, kallisto, salmon for paired-end bulk RNA-seq |
| `bulk_single.snmk` | `pipeline_type: bulk`, `library_layout: single` | STAR, kallisto (--single), salmon (--unmatedReads) for single-end bulk RNA-seq |
| `normalize.snmk` | `pipeline_type: simulation` | Convert each aligner's native output to a common feature x cell TSV |
| `evaluation.snmk` | `pipeline_type: simulation` | Compare normalized counts against simulation ground truth; produce metric tables and HTML report |
| `noise_report.snmk` | `pipeline_type: noise_report` | Render the cross-mutation-rate noise sweep HTML report from existing evaluation dirs |
| `bam_index.snmk` | `sc_count_mode: tagcount` | Index the STARsolo sorted BAM |
| `starsolo_tagcount.snmk` | `sc_count_mode: tagcount`, Chromium | Recount the genes-aligned STARsolo BAM against each repeat feature set |
| `smartseq2_tagcount.snmk` | `sc_count_mode: tagcount`, SmartSeq2 simulation | Same recount without UMIs |
| `render_report.snmk` | `report` block in a bulk or sc config | Render a user-supplied R Markdown file on the count tables |
| `starsolo_log_summary.snmk` | `starsolo_log_summary: true` | Summarize STARsolo logs |
| `per_cell_mismatch.snmk` | `per_cell_mismatch: true` | Per-cell mismatch rates from the STARsolo BAM |
| `de_simulations.snmk` | `pipeline_type: de_simulation` | Count-level power benchmark for repeat DE: resamples gene/repeat counts over a 2D library-size grid, plants a known fold change, scores no-norm/TMM/RUVg, and renders the HTML report |
