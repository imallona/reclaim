<img src="docs/reclaim-logo.svg" alt="REclaim" height="20"/>

**Repetitive element quantification in bulk and single-cell RNA-seq.**

## TL;DR

```
git clone https://github.com/imallona/reclaim && cd reclaim
conda env create -f environment.yaml && conda activate reclaim

# bulk: STAR and featureCounts, unique reads
reclaim quant --bulk --fastq a_R1.fastq.gz a_R2.fastq.gz b_R1.fastq.gz b_R2.fastq.gz --outdir out

# bulk with salmon: about 12 GB of RAM instead of 56 GB
reclaim quant --bulk --fastq *.fastq.gz --outdir out --low-memory

# 10x Chromium: STARsolo
reclaim quant --chromium --fastq s1_S1_L001_R1_001.fastq.gz s1_S1_L001_R2_001.fastq.gz --outdir out

# Smart-seq2: one cell per file or pair
reclaim quant --smartseq2 --fastq cells/*.fastq.gz --outdir out

# simulated reads with known counts, then count them
reclaim simulate --chromium --chromosomes chr10 --outdir sim
reclaim quant --chromium --samples sim/samples.tsv --chromosomes chr10 --outdir sim_counts
```

Documentation: <https://imallona.github.io/reclaim/>.

REclaim (REpetitive Elements + claim) counts repeats and genes per family, subfamily or locus. Mates are paired by `_R1`/`_R2` or `_1`/`_2` in the file name, and a sample sheet (`--samples`) replaces `--fastq` when names do not follow that. Snakemake 8 or later and conda are the only requirements; references, indices and tools are downloaded and built on the first run. STAR with unique reads is the default because it was the most accurate and among the cheapest quantifiers in simulations with known repeat expression.

The command runs a Snakemake workflow, which can also score STARsolo, kallisto, salmon alevin and Bowtie 2 against simulated truth and download public runs from SRA. Those modes take a config file, see the documentation and its [methods](https://imallona.github.io/reclaim/methods/). The analyses of the accompanying note are in [imallona/reclaim_analysis](https://github.com/imallona/reclaim_analysis) (private).

## Contact

izaskun dot mallona dot work at gmail.com

## License

GNU General Public License (GPL)
