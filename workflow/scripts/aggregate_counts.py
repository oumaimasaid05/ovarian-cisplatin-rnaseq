"""
Aggregate kallisto transcript abundances into a gene-level count matrix.

kallisto reports one row per transcript. DESeq2-style analysis works on
genes, so transcript counts belonging to the same gene are summed. The
transcript-to-gene map is read from the reference FASTA headers.

Usage:
    python workflow/scripts/aggregate_counts.py
"""
import gzip
import re
from pathlib import Path

import pandas as pd

REF = Path("data/reference/transcriptome.fa.gz")
SAMPLES_TSV = Path("config/samples.tsv")
QUANT_DIR = Path("results/kallisto")
OUT = Path("data/processed/kallisto_counts.tsv")

GENE_RE = re.compile(r"gene:(\S+)")

t2g = {}
with gzip.open(REF, "rt") as handle:
    for line in handle:
        if not line.startswith(">"):
            continue
        transcript = line[1:].split(None, 1)[0]
        match = GENE_RE.search(line)
        if match:
            t2g[transcript] = match.group(1).split(".")[0]
print(f"Transcript-to-gene map: {len(t2g)} transcripts, "
      f"{len(set(t2g.values()))} genes")

samples = pd.read_csv(SAMPLES_TSV, sep="\t")["sample"].tolist()

columns = {}
for sample in samples:
    path = QUANT_DIR / sample / "abundance.tsv"
    ab = pd.read_csv(path, sep="\t")
    ab["gene"] = ab["target_id"].map(t2g)
    unmapped = ab["gene"].isna().sum()
    counts = ab.dropna(subset=["gene"]).groupby("gene")["est_counts"].sum()
    columns[sample] = counts
    print(f"{sample}: {len(ab)} transcripts, {unmapped} unmapped, "
          f"{counts.sum() / 1e6:.2f}M counts over {len(counts)} genes")

matrix = pd.DataFrame(columns).fillna(0).round().astype(int)
matrix.index.name = "gene_id"
OUT.parent.mkdir(parents=True, exist_ok=True)
matrix.to_csv(OUT, sep="\t")

print(f"\nWrote {OUT}")
print(f"{matrix.shape[0]} genes x {matrix.shape[1]} samples")
print("\nLibrary sizes (millions):")
print((matrix.sum() / 1e6).round(2).to_string())
