"""
Select the six untreated samples from the GEO count matrix.

The published matrix holds all twelve RNA-seq samples (both cell lines, with
and without cisplatin). This project compares the two lines at baseline, so
only the untreated columns are kept.

Usage:
    python workflow/scripts/prepare_counts.py
"""
from pathlib import Path

import pandas as pd

IN_FILE = Path("data/raw/GSE173201_counts.csv.gz")
OUT_COUNTS = Path("data/processed/counts.tsv")
OUT_META = Path("data/processed/metadata.tsv")
OUT_GENES = Path("data/processed/gene_names.tsv")

MIN_TOTAL_COUNT = 10

# GEO column -> condition
COLUMNS = {
    "A2780_rep1": "parental",
    "A2780_rep2": "parental",
    "A2780_rep3": "parental",
    "Acis_rep1": "resistant",
    "Acis_rep2": "resistant",
    "Acis_rep3": "resistant",
}

df = pd.read_csv(IN_FILE, index_col=0)
print(f"Loaded {df.shape[0]} genes x {df.shape[1]} columns")

missing = [c for c in COLUMNS if c not in df.columns]
if missing:
    raise SystemExit(f"Columns missing from the matrix: {missing}")

df["gene_name"].rename("gene_name").to_frame().to_csv(OUT_GENES, sep="\t")

counts = df[list(COLUMNS)].astype(int)
print(f"Selected {counts.shape[1]} untreated samples")

keep = counts.sum(axis=1) >= MIN_TOTAL_COUNT
print(f"Genes with >= {MIN_TOTAL_COUNT} total counts: {keep.sum()} "
      f"({keep.mean():.1%}); dropped {(~keep).sum()}")
counts = counts[keep]

metadata = pd.DataFrame({"condition": pd.Series(COLUMNS)}).rename_axis("sample")
metadata["condition"] = pd.Categorical(
    metadata["condition"], categories=["parental", "resistant"]
)

OUT_COUNTS.parent.mkdir(parents=True, exist_ok=True)
counts.to_csv(OUT_COUNTS, sep="\t")
metadata.to_csv(OUT_META, sep="\t")

print(f"\nWrote {OUT_COUNTS}  ({counts.shape[0]} genes x {counts.shape[1]} samples)")
print("\nLibrary sizes (millions of counts per sample):")
print((counts.sum() / 1e6).round(2).to_string())
print("\nMetadata:")
print(metadata.to_string())
