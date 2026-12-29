"""
Volcano plot of the differential expression results.

Each point is a gene: x is the size of the change, y is the confidence.
Genes in the upper corners are both strongly changed and statistically solid.

Usage:
    python workflow/scripts/plot_volcano.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RESULTS = Path("results/deseq2_results.tsv")
OUT_FIG = Path("figures/volcano.png")

PADJ_CUTOFF = 0.05
LFC_CUTOFF = 1.0
N_LABEL = 12

res = pd.read_csv(RESULTS, sep="\t", index_col=0)
res = res.dropna(subset=["padj", "log2FoldChange"])
print(f"{len(res)} genes with a result")

res["neglog10_padj"] = -np.log10(res["padj"].clip(lower=1e-300))
cap = res["neglog10_padj"].quantile(0.999)
res["y"] = res["neglog10_padj"].clip(upper=cap)

up = (res["padj"] < PADJ_CUTOFF) & (res["log2FoldChange"] > LFC_CUTOFF)
down = (res["padj"] < PADJ_CUTOFF) & (res["log2FoldChange"] < -LFC_CUTOFF)
ns = ~(up | down)
print(f"up: {up.sum()}   down: {down.sum()}   not significant: {ns.sum()}")

plt.figure(figsize=(7.5, 6))
plt.scatter(res.loc[ns, "log2FoldChange"], res.loc[ns, "y"],
            s=6, color="#C9C9C9", alpha=0.5, linewidths=0, label="not significant")
plt.scatter(res.loc[down, "log2FoldChange"], res.loc[down, "y"],
            s=9, color="#1D9E75", alpha=0.7, linewidths=0,
            label=f"down in resistant ({down.sum()})")
plt.scatter(res.loc[up, "log2FoldChange"], res.loc[up, "y"],
            s=9, color="#D85A30", alpha=0.7, linewidths=0,
            label=f"up in resistant ({up.sum()})")

plt.axvline(LFC_CUTOFF, color="0.6", linestyle="--", linewidth=0.8)
plt.axvline(-LFC_CUTOFF, color="0.6", linestyle="--", linewidth=0.8)
plt.axhline(-np.log10(PADJ_CUTOFF), color="0.6", linestyle="--", linewidth=0.8)

solid = res[(res["padj"] < PADJ_CUTOFF) & (res["baseMean"] > 50)]
to_label = pd.concat([
    solid.nlargest(N_LABEL // 2, "log2FoldChange"),
    solid.nsmallest(N_LABEL // 2, "log2FoldChange"),
])
for _, row in to_label.iterrows():
    name = row["gene_name"]
    if isinstance(name, str):
        plt.annotate(name, (row["log2FoldChange"], row["y"]), fontsize=7.5,
                     xytext=(4, 3), textcoords="offset points")

plt.xlabel("log2 fold change (resistant vs parental)")
plt.ylabel("-log10 adjusted p-value")
plt.title("Differential expression, A2780cis vs A2780")
plt.legend(loc="lower right", fontsize=8, markerscale=1.6)
plt.tight_layout()
OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
plt.savefig(OUT_FIG, dpi=150)
print(f"Wrote {OUT_FIG}")
print("\nLabelled genes:")
print(to_label[["gene_name", "log2FoldChange", "padj", "baseMean"]].round(3).to_string())
