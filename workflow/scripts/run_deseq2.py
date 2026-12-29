"""
Differential expression: cisplatin-resistant versus parental, at baseline.

PyDESeq2 fits a negative binomial model per gene, shrinking dispersion
estimates across genes so that three replicates per group give usable
statistics. p-values are corrected for multiple testing (Benjamini-Hochberg).

Usage:
    python workflow/scripts/run_deseq2.py
"""
from pathlib import Path

import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

COUNTS = Path("data/processed/counts.tsv")
META = Path("data/processed/metadata.tsv")
GENES = Path("data/processed/gene_names.tsv")
OUT_ALL = Path("results/deseq2_results.tsv")
OUT_SIG = Path("results/deseq2_significant.tsv")
OUT_NORM = Path("data/processed/normalised_counts.tsv")

PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0

counts = pd.read_csv(COUNTS, sep="\t", index_col=0)
metadata = pd.read_csv(META, sep="\t", index_col=0)
gene_names = pd.read_csv(GENES, sep="\t", index_col=0)["gene_name"]

counts = counts.T
assert list(counts.index) == list(metadata.index), "sample order mismatch"
print(f"{counts.shape[0]} samples x {counts.shape[1]} genes")

inference = DefaultInference(n_cpus=4)
dds = DeseqDataSet(
    counts=counts,
    metadata=metadata,
    design="~condition",
    refit_cooks=True,
    inference=inference,
)
dds.deseq2()

norm = pd.DataFrame(
    dds.layers["normed_counts"], index=counts.index, columns=counts.columns
).T
norm.to_csv(OUT_NORM, sep="\t")

stat = DeseqStats(
    dds,
    contrast=["condition", "resistant", "parental"],
    alpha=PADJ_CUTOFF,
    inference=inference,
)
stat.summary()

res = stat.results_df.copy()
res["gene_name"] = gene_names.reindex(res.index)
res = res.sort_values("padj")

OUT_ALL.parent.mkdir(parents=True, exist_ok=True)
res.to_csv(OUT_ALL, sep="\t")

sig = res[(res["padj"] < PADJ_CUTOFF) & (res["log2FoldChange"].abs() > LFC_CUTOFF)]
sig.to_csv(OUT_SIG, sep="\t")

print(f"\nTested genes: {res['padj'].notna().sum()}")
print(f"padj < {PADJ_CUTOFF}: {(res['padj'] < PADJ_CUTOFF).sum()}")
print(f"padj < {PADJ_CUTOFF} and |log2FC| > {LFC_CUTOFF}: {len(sig)}")
print(f"  up in resistant:   {(sig['log2FoldChange'] > 0).sum()}")
print(f"  down in resistant: {(sig['log2FoldChange'] < 0).sum()}")

cols = ["gene_name", "log2FoldChange", "padj", "baseMean"]
print("\nTop 10 up in resistant:")
print(sig.nlargest(10, "log2FoldChange")[cols].round(3).to_string())
print("\nTop 10 down in resistant:")
print(sig.nsmallest(10, "log2FoldChange")[cols].round(3).to_string())
