"""
Gene set enrichment analysis on the differential expression results.

GSEA ranks every gene by its test statistic and asks whether the members of
a biological pathway are concentrated at either end of that ranking. Unlike
testing a list of significant genes, it uses the whole ranking, so coordinated
but individually modest changes are still detected.

Usage:
    python workflow/scripts/run_enrichment.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gseapy as gp
import pandas as pd

RESULTS = Path("results/deseq2_results.tsv")
OUT_TSV = Path("results/gsea_results.tsv")
OUT_FIG = Path("figures/gsea_dotplot.png")

LIBRARIES = ["MSigDB_Hallmark_2020", "KEGG_2021_Human"]
FDR_CUTOFF = 0.25
N_SHOW = 18

res = pd.read_csv(RESULTS, sep="\t", index_col=0)
res = res.dropna(subset=["stat", "gene_name"])

rnk = res.groupby("gene_name")["stat"].mean().sort_values(ascending=False)
print(f"Ranked list: {len(rnk)} gene symbols")
print(f"  most up in resistant:   {rnk.index[0]} ({rnk.iloc[0]:.1f})")
print(f"  most down in resistant: {rnk.index[-1]} ({rnk.iloc[-1]:.1f})")

pre = gp.prerank(
    rnk=rnk,
    gene_sets=LIBRARIES,
    permutation_num=1000,
    min_size=15,
    max_size=500,
    seed=42,
    threads=4,
    outdir=None,
)

out = pre.res2d.copy()
for col in ["ES", "NES", "NOM p-val", "FDR q-val"]:
    out[col] = pd.to_numeric(out[col], errors="coerce")
out = out.sort_values("NES", ascending=False)
OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
out.to_csv(OUT_TSV, sep="\t", index=False)

sig = out[out["FDR q-val"] < FDR_CUTOFF]
print(f"\nPathways tested: {len(out)}")
print(f"FDR < {FDR_CUTOFF}: {len(sig)}  "
      f"(up {(sig['NES'] > 0).sum()}, down {(sig['NES'] < 0).sum()})")

cols = ["Term", "NES", "FDR q-val"]
print("\nTop enriched in resistant:")
print(sig.nlargest(10, "NES")[cols].to_string(index=False))
print("\nTop depleted in resistant:")
print(sig.nsmallest(10, "NES")[cols].to_string(index=False))

top = pd.concat([sig.nlargest(N_SHOW // 2, "NES"), sig.nsmallest(N_SHOW // 2, "NES")])
top = top.drop_duplicates("Term").sort_values("NES")
if len(top):
    labels = [t.split("__")[-1][:48] for t in top["Term"]]
    colours = ["#D85A30" if v > 0 else "#1D9E75" for v in top["NES"]]
    plt.figure(figsize=(8.5, 0.38 * len(top) + 1.6))
    plt.barh(range(len(top)), top["NES"], color=colours)
    plt.yticks(range(len(top)), labels, fontsize=8)
    plt.axvline(0, color="0.4", linewidth=0.8)
    plt.xlabel("Normalised enrichment score (resistant vs parental)")
    plt.title(f"GSEA, FDR < {FDR_CUTOFF}")
    plt.tight_layout()
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUT_FIG, dpi=150)
    print(f"\nWrote {OUT_TSV} and {OUT_FIG}")
else:
    print("\nNo pathway passed the FDR cutoff; no figure written.")
