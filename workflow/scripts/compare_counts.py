"""
Compare the counts produced here with the matrix published by the authors.

An independent check of the pipeline: if quantifying the raw reads with
kallisto recovers what the original study reported, the workflow is sound.
Agreement will not be perfect, since the two used different aligners and
annotation releases.

Usage:
    python workflow/scripts/compare_counts.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

MINE = Path("data/processed/kallisto_counts.tsv")
PUBLISHED = Path("data/raw/GSE173201_counts.csv.gz")
OUT_TSV = Path("results/count_comparison.tsv")
OUT_FIG = Path("figures/count_comparison.png")

PAIRS = {
    "A2780_ctrl_1": "A2780_rep1",
    "A2780_ctrl_2": "A2780_rep2",
    "A2780_ctrl_3": "A2780_rep3",
    "A2780cis_ctrl_1": "Acis_rep1",
    "A2780cis_ctrl_2": "Acis_rep2",
    "A2780cis_ctrl_3": "Acis_rep3",
}

mine = pd.read_csv(MINE, sep="\t", index_col=0)
pub = pd.read_csv(PUBLISHED, index_col=0)
pub.index = [str(i).split(".")[0] for i in pub.index]

shared = mine.index.intersection(pub.index)
print(f"Genes: {len(mine)} here, {len(pub)} published, {len(shared)} shared")

rows = []
fig, axes = plt.subplots(2, 3, figsize=(12, 7.5))
for ax, (ours, theirs) in zip(axes.ravel(), PAIRS.items()):
    a = np.log2(mine.loc[shared, ours] + 1)
    b = np.log2(pub.loc[shared, theirs] + 1)
    r = pearsonr(a, b)[0]
    rho = spearmanr(a, b)[0]
    rows.append({"sample": ours, "published_column": theirs,
                 "pearson_log2": round(r, 4), "spearman": round(rho, 4),
                 "total_here": int(mine[ours].sum()),
                 "total_published": int(pub[theirs].sum())})
    ax.scatter(b, a, s=2, alpha=0.25, color="#378ADD", linewidths=0)
    lim = [0, max(a.max(), b.max()) * 1.02]
    ax.plot(lim, lim, color="0.5", linewidth=0.8)
    ax.set_title(f"{ours}\nr = {r:.3f}, rho = {rho:.3f}", fontsize=9)
    ax.set_xlabel("published log2(count+1)", fontsize=8)
    ax.set_ylabel("kallisto log2(count+1)", fontsize=8)

plt.tight_layout()
OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
plt.savefig(OUT_FIG, dpi=150)

table = pd.DataFrame(rows)
OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
table.to_csv(OUT_TSV, sep="\t", index=False)
print()
print(table.to_string(index=False))
print(f"\nMean Pearson: {table['pearson_log2'].mean():.4f}")
print(f"Mean Spearman: {table['spearman'].mean():.4f}")
print(f"\nWrote {OUT_TSV} and {OUT_FIG}")
