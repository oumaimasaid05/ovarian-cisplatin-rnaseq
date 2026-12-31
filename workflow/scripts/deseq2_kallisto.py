"""
Repeat the differential expression on the counts produced by this pipeline,
then compare the fold changes with those from the published matrix.

Agreement on counts shows the quantification is sound. Agreement on fold
changes shows the biological conclusions are reproducible, which is the
stronger claim.

Usage:
    python workflow/scripts/deseq2_kallisto.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy.stats import pearsonr, spearmanr

COUNTS = Path("data/processed/kallisto_counts.tsv")
META = Path("config/samples.tsv")
PUBLISHED_RES = Path("results/deseq2_results.tsv")
OUT_RES = Path("results/deseq2_kallisto_results.tsv")
OUT_FIG = Path("figures/fold_change_comparison.png")

MIN_TOTAL_COUNT = 10
PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0

counts = pd.read_csv(COUNTS, sep="\t", index_col=0)
metadata = pd.read_csv(META, sep="\t").set_index("sample")[["condition"]]
metadata["condition"] = pd.Categorical(
    metadata["condition"], categories=["parental", "resistant"]
)
counts = counts[metadata.index]
counts = counts[counts.sum(axis=1) >= MIN_TOTAL_COUNT]
print(f"{counts.shape[0]} genes kept of the kallisto matrix")

inference = DefaultInference(n_cpus=4)
dds = DeseqDataSet(counts=counts.T, metadata=metadata, design="~condition",
                   refit_cooks=True, inference=inference)
dds.deseq2()
stat = DeseqStats(dds, contrast=["condition", "resistant", "parental"],
                  alpha=PADJ_CUTOFF, inference=inference)
stat.summary()
mine = stat.results_df.copy()
OUT_RES.parent.mkdir(parents=True, exist_ok=True)
mine.to_csv(OUT_RES, sep="\t")

sig_mine = (mine["padj"] < PADJ_CUTOFF) & (mine["log2FoldChange"].abs() > LFC_CUTOFF)
print(f"Significant here: {sig_mine.sum()}")

pub = pd.read_csv(PUBLISHED_RES, sep="\t", index_col=0)
shared = mine.index.intersection(pub.index)
a = mine.loc[shared, "log2FoldChange"]
b = pub.loc[shared, "log2FoldChange"]
ok = a.notna() & b.notna()
a, b = a[ok], b[ok]
print(f"\nGenes with a fold change in both: {len(a)}")
print(f"Pearson:  {pearsonr(a, b)[0]:.4f}")
print(f"Spearman: {spearmanr(a, b)[0]:.4f}")
print(f"Same direction: {((a > 0) == (b > 0)).mean():.1%}")

sig_pub = (pub["padj"] < PADJ_CUTOFF) & (pub["log2FoldChange"].abs() > LFC_CUTOFF)
set_mine = set(mine.index[sig_mine.fillna(False)])
set_pub = set(pub.index[sig_pub.fillna(False)])
both = set_mine & set_pub
print(f"\nSignificant in kallisto run: {len(set_mine)}")
print(f"Significant in published-matrix run: {len(set_pub)}")
print(f"In both: {len(both)}  "
      f"({len(both) / min(len(set_mine), len(set_pub)):.1%} of the smaller set)")

plt.figure(figsize=(6.5, 6))
plt.scatter(b, a, s=3, alpha=0.2, color="#378ADD", linewidths=0)
lim = [min(a.min(), b.min()), max(a.max(), b.max())]
plt.plot(lim, lim, color="0.5", linewidth=0.8)
plt.axhline(0, color="0.85", linewidth=0.8)
plt.axvline(0, color="0.85", linewidth=0.8)
plt.xlabel("log2 fold change, published count matrix")
plt.ylabel("log2 fold change, kallisto counts")
plt.title(f"Fold change agreement (n = {len(a)})")
plt.tight_layout()
OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
plt.savefig(OUT_FIG, dpi=150)
print(f"\nWrote {OUT_RES} and {OUT_FIG}")
