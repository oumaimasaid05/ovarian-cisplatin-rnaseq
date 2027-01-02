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
| Figures | matplotlib / seaborn | PCA, volcano, enrichment and validation plots |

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

## Results

### Differential expression

Of 20,366 genes retained after filtering, PyDESeq2 (a Python implementation of DESeq2) returned adjusted p-values
for 19,971; the remainder were filtered out as too weakly expressed to test.
Of those, 7,751 fell below 0.05, and 3,213 also changed by more than two-fold:
1,147 higher and 2,066 lower in the resistant line.

![Volcano plot](figures/volcano.png)

### Sample clustering

![PCA](figures/pca.png)

Replicates cluster tightly and PC1 separates the two cell lines, capturing
99.0% of the variance across the 500 most variable genes. Such a dominant
first component is unusual and is itself a finding: the two lines differ far
more than replicates do.

### Pathway enrichment

![GSEA](figures/gsea_dotplot.png)

93 of 338 tested pathways reached FDR < 0.25 (80 positive, 13 negative).
Three results stand out.

**Interferon signalling collapses.** Interferon alpha (NES -2.14, FDR 0) and
gamma (NES -1.95) responses are the strongest enrichments in either direction.

**The pentose phosphate pathway is raised** (NES 1.73). This pathway produces
NADPH, which regenerates glutathione, and glutathione detoxifies platinum
adducts and the reactive oxygen species cisplatin generates. This is a
documented mechanism of platinum resistance, recovered here without being
sought.

**EMT is reduced, not induced** (NES -1.67), alongside ECM-receptor
interaction (NES -1.60). COL1A2 is among the most depleted individual genes.
This runs against the common expectation that resistance accompanies a
mesenchymal shift.

Several significant KEGG terms — salivary secretion, pancreatic secretion,
circadian entrainment — have no plausible interpretation in cultured ovarian
cells. They share generic ion-channel and secretory genes with real processes
and were disregarded rather than reported as findings.

## Validation

The authors deposited their own count matrix with the study. Because the
workflow also quantifies the raw reads, the analysis was run twice and the two
results compared.

**Gene-level counts.** 17,694 genes are shared between the two annotations
(41,145 genes from the GENCODE transcriptome used here, 23,622 in the published
matrix). Per-sample agreement is Pearson 0.89 / Spearman 0.92, uniform across
all six samples. Totals from this pipeline run about 2.6x higher by a constant
factor, a consequence of the larger annotation, which PyDESeq2's library-size
normalisation absorbs.

![Count comparison](figures/count_comparison.png)

**Differential expression.** Re-running PyDESeq2 on the counts produced here
gives 2,806 significant genes against 3,213 from the published matrix. Of the
14,464 genes with a fold change in both, 91.1% move in the same direction, and
the fold changes correlate at Spearman 0.91. The significant-gene lists share
2,049 genes, 73.0% of the smaller set; most of the remainder sit close to the
adjusted p-value cutoff, where a small shift in the estimate crosses the
threshold without changing the conclusion.

![Fold change agreement](figures/fold_change_comparison.png)

The pathway-level conclusions are therefore not an artefact of one
quantification method.

## Limitations

- **A single isogenic pair.** Findings describe A2780 versus A2780cis. Whether
  they generalise to cisplatin resistance in patient tumours is untested.
- **The two lines have diverged profoundly.** PC1 captures 99% of the variance
  and 16% of the transcriptome is differentially expressed. Months of selection
  produced a substantially different cell population, so the resistance
  mechanism cannot be separated from clonal drift with this design.
- **Results are reported from the authors' published matrix.** Quantification
  from the raw reads was also run and agrees closely (see Validation), but the
  two are not identical, and the figures above come from the published counts.
- **Fold changes are unshrunken.** Genes near zero in one group produce very
  large log2 values. Shrinkage would give better-behaved effect sizes for
  ranking, though the adjusted p-values are unaffected.
- **Three replicates per group.** Adequate for PyDESeq2, which borrows
  information across genes, but underpowered for subtle changes.

## References

Data: GEO GSE173201.

Bray NL, Pimentel H, Melsted P, Pachter L. Near-optimal probabilistic RNA-seq
quantification. Nature Biotechnology 2016;34(5):525-527.

Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion
for RNA-seq data with DESeq2. Genome Biology 2014;15(12):550.

Muzellec B, Telenczuk M, Cabeli V, Andreux M. PyDESeq2: a python package for
bulk RNA-seq differential expression analysis. Bioinformatics 2023;39(9).

Subramanian A et al. Gene set enrichment analysis. PNAS 2005;102(43):15545-50.

Molder F et al. Sustainable data analysis with Snakemake. F1000Research
2021;10:33.
