# AmpSeeker

Welcome to the [AmpSeeker](https://github.com/sanjaynagi/AmpSeeker/) results book, built with Papermill and Jupyter Book. Use the sidebar or the guide below to explore QC metrics, variant summaries, and population analyses for this run.

````{grid} 1 2 3 3
:gutter: 3

```{grid-item-card} Sequencing & workflow
Run configuration, sample metadata, and (when demultiplexed from BCL) sequencing run statistics.
```

```{grid-item-card} Quality control
Read quality reports (`fastp`/MultiQC), per-well read counts (when plate layout is provided), target coverage checks, and sample QC filtering.
```

```{grid-item-card} Results
Coverage heatmaps, population structure (PCA & NJ trees), exported SNP dataframes, genetic diversity ($\pi$), allele frequencies, and panel-specific modules.
```

````

Code cells are hidden by default so you can focus on figures and summary tables.

```{tableofcontents}
```
