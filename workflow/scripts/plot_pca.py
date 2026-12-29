"""
Principal component analysis of the six samples.

A quality check: replicates of the same cell line should cluster together,
and the two lines should separate. If they do not, something is wrong with
the sample labelling or the data.

Usage:
    python workflow/scripts/plot_pca.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

NORM = Path("data/processed/normalised_counts.tsv")
META = Path("data/processed/metadata.tsv")
OUT_FIG = Path("figures/pca.png")
OUT_TSV = Path("results/pca_coordinates.tsv")

N_TOP_GENES = 500
COLOURS = {"parental": "#1D9E75", "resistant": "#D85A30"}

norm = pd.read_csv(NORM, sep="\t", index_col=0)
metadata = pd.read_csv(META, sep="\t", index_col=0)

logged = np.log2(norm + 1)

variances = logged.var(axis=1).sort_values(ascending=False)
top = logged.loc[variances.index[:N_TOP_GENES]]
print(f"Using the {len(top)} most variable genes of {len(logged)}")

X = top.T.to_numpy()
pca = PCA(n_components=min(4, X.shape[0]))
coords = pca.fit_transform(X)
var_pct = pca.explained_variance_ratio_ * 100

print("\nVariance explained:")
for i, v in enumerate(var_pct, start=1):
    print(f"  PC{i}: {v:5.1f}%")

df = pd.DataFrame(
    coords[:, :4], index=top.columns,
    columns=[f"PC{i}" for i in range(1, coords.shape[1] + 1)][:4],
)
df["condition"] = metadata.loc[df.index, "condition"]
OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(OUT_TSV, sep="\t")

plt.figure(figsize=(6.5, 5.5))
for cond, sub in df.groupby("condition", observed=True):
    plt.scatter(sub["PC1"], sub["PC2"], s=110, label=cond,
                color=COLOURS.get(cond, "#878787"), edgecolor="white", zorder=3)
for name, row in df.iterrows():
    plt.annotate(name, (row["PC1"], row["PC2"]), fontsize=8,
                 xytext=(6, 6), textcoords="offset points")
plt.axhline(0, color="0.85", linewidth=0.8, zorder=1)
plt.axvline(0, color="0.85", linewidth=0.8, zorder=1)
plt.xlabel(f"PC1 ({var_pct[0]:.1f}%)")
plt.ylabel(f"PC2 ({var_pct[1]:.1f}%)")
plt.title(f"PCA, top {N_TOP_GENES} variable genes")
plt.legend(title="condition")
plt.tight_layout()
OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
plt.savefig(OUT_FIG, dpi=150)
print(f"\nWrote {OUT_FIG} and {OUT_TSV}")
print("\nCoordinates:")
print(df.round(2).to_string())
