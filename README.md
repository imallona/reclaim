<img src="docs/reclaim-logo.svg" alt="REclaim" height="20"/>

**Repetitive element quantification in bulk and single-cell RNA-seq.**

## TL;DR

```
git clone https://github.com/imallona/reclaim && cd reclaim
conda env create -f environment.yaml && conda activate reclaim

# bulk, STAR and featureCounts, unique reads (about 56 GB of RAM for a whole human genome)
reclaim quant --samples samples.tsv --technology bulk --outdir out --cores 8

# bulk with salmon, about 12 GB of RAM
reclaim quant --samples samples.tsv --technology bulk --outdir out --low-memory

# 10x Chromium, STARsolo
reclaim quant --samples samples.tsv --technology chromium --outdir out --cores 8

# a quick look: one chromosome, dry run first
reclaim quant --samples samples.tsv --technology bulk --outdir out --chromosomes chr10 --dry-run
```

`samples.tsv` is tab-separated with the columns `sample`, `fastq_1` and `fastq_2`. Bulk takes one row per sample and `fastq_2` is empty for single-end reads. For Chromium `fastq_1` holds the barcode and UMI read and `fastq_2` the cDNA read, one row per lane. Bulk count tables go to `out/counts`, per repeat family (Alu) and subfamily (AluSz6); Chromium matrices go to `out/starsolo`. `reclaim quant --help` lists the other options (`--genome`, `--references`, `--aligner`, `--chemistry`); arguments after `--` go to Snakemake.

REclaim (REpetitive Elements + claim) is a Snakemake workflow, and the command writes a config and runs it. Snakemake 8 or later and conda are the only requirements; references, indices and tools are downloaded and built on the first run. STAR with unique reads is the default because it was the most accurate and among the cheapest quantifiers in simulations with known repeat expression.

The same workflow simulates reads from repeat loci (Smart-seq2 or 10x Chromium), scores STARsolo, kallisto, salmon alevin and Bowtie 2 against the truth, and downloads public runs from SRA. These modes take a config file: `cd workflow && snakemake --configfile configs/simulation_chromium.yaml --use-conda --cores 8`, or `make help`. Methods and config keys are in [docs/methods.md](docs/methods.md), tests in [test/README.md](test/README.md), and the analyses of the accompanying note in [imallona/reclaim_analysis](https://github.com/imallona/reclaim_analysis) (private).

## Contact

izaskun dot mallona dot work at gmail.com

## License

GNU General Public License (GPL)
