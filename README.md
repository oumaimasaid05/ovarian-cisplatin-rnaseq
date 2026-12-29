# Cisplatin Resistance in Ovarian Cancer: RNA-seq Differential Expression

Identifying genes and pathways that differ between a cisplatin-resistant
ovarian cancer cell line and the parental line it was derived from, using a
reproducible Snakemake workflow.

## Question

Cisplatin is a first-line chemotherapy for ovarian cancer, and acquired
resistance is a principal cause of treatment failure. This project asks what is
constitutively different about a resistant cell line — not how cells react to
the drug acutely, but what changed during the acquisition of resistance.

Both cell lines are profiled untreated, so any difference reflects the
resistant state itself rather than an acute drug response.

## Data

Source: GEO accession GSE173201 (BioProject PRJNA724680), retrieved from the
European Nucleotide Archive.

A2780 is an ovarian cancer cell line; A2780cis is its cisplatin-resistant
derivative, produced by chronic exposure to increasing cisplatin
concentrations. The two are isogenic, so expression differences are
attributable to the resistance process rather than to unrelated variation
between cell lines.

| Sample | Run | Condition | Reads |
|---|---|---|---|
| A2780_ctrl_1 | SRR14310037 | parental | 20.6 M |
| A2780_ctrl_2 | SRR14310038 | parental | 19.4 M |
| A2780_ctrl_3 | SRR14310039 | parental | 17.7 M |
| A2780cis_ctrl_1 | SRR14310040 | resistant | 18.0 M |
| A2780cis_ctrl_2 | SRR14310041 | resistant | 17.0 M |
| A2780cis_ctrl_3 | SRR14310042 | resistant | 19.3 M |

Single-end libraries, 76 bp, three replicates per condition. The series also
contains cisplatin-treated samples of both lines, plus ATAC-seq and XR-seq,
which are outside the scope of this analysis.

## Pipeline

The workflow is defined in workflow/Snakefile. Snakemake resolves the
dependency graph from declared inputs and outputs, so steps run in the correct
order and only what is out of date is recomputed.

| Step | Tool | Purpose |
|---|---|---|
| Retrieve reads | curl / ENA | Download FASTQ files |
| Quality control | fastp | Adapter and quality trimming, QC reports |
| Reference | GENCODE | Human transcriptome sequences |
| Index | kallisto | Build the transcriptome index |
| Quantification | kallisto | Estimate transcript abundances |
| Count matrix | pandas | Aggregate transcripts to genes across samples |
| Differential expression | PyDESeq2 | Negative binomial models with FDR correction |
| Pathway enrichment | gseapy | GSEA against Hallmark and KEGG gene sets |
| Figures | matplotlib / seaborn | PCA, volcano, heatmap, enrichment dot plot |

kallisto was chosen over salmon because its index requires roughly half the
memory, which was the binding constraint on the machine used here.

## Repository layout

    config/      sample sheet and workflow configuration
    workflow/    Snakefile and the scripts each rule calls
    data/        raw and intermediate data (not tracked)
    results/     tables
    figures/     plots
    logs/        per-rule logs

## Reproducing

    conda env create -f environment.yml
    conda activate rnaseq
    snakemake -s workflow/Snakefile --cores 4

## Status

In progress. Sample selection, workflow scaffold and read retrieval are in
place; quantification and downstream analysis follow.

## References

Data: GEO GSE173201.

Bray NL, Pimentel H, Melsted P, Pachter L. Near-optimal probabilistic RNA-seq
quantification. Nature Biotechnology 2016;34(5):525-527.

Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion
for RNA-seq data with DESeq2. Genome Biology 2014;15(12):550.

Molder F et al. Sustainable data analysis with Snakemake. F1000Research
2021;10:33.
