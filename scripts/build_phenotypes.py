"""
PLINK-compatible phenotype table for a GWAS of selected yeast strains.

This script maps selected ENA sample IDs to standardized strain names using
Table S1 from Peter et al. (2018), then joins those strains with the phenotype
matrix of the 1011 Yeast Genomes project. It selects a requested growth
condition or defaults to the condition with the largest number of available
values. The resulting TSV contains one sample ID per row and one phenotype
column, and is suitable for use with PLINK2.
"""


import argparse
from pathlib import Path
import pandas as pd


def main():
    root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(
        description="Map strains from the 1011 Yeast Genomes project to standardized names and build phenotypes.tsv."
    )
    parser.add_argument(
        "--xls",
        default= root / "data/41586_2018_30_MOESM3_ESM.xls",
        help="Path to Table S1 (Peter et al., 2018)",
    )
    parser.add_argument(
        "--strains",
        default= root / "ENA_data/samples/selected_strains.tsv",
        help="Path to selected_strains.tsv",
    )
    parser.add_argument(
        "--pheno-matrix",
        default= root / "data/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz",
        help="Path to the phenotype matrix",
    )
    parser.add_argument(
        "--map-out",
        default= root / "data/1011_isolate_to_std.tsv",
        help="Where to save the mapping table",
    )
    parser.add_argument(
        "--pheno-out",
        default= root / "samples/phenotypes.tsv",
        help="Where to save phenotypes.tsv",
    )
    parser.add_argument(
        "--condition",
        default=None,
        help="Specific condition (default: the condition with the largest number of non-empty values)",
    )
    args = parser.parse_args()

    raw = pd.read_excel(args.xls, sheet_name="Table S1", header=None)
    header = raw.iloc[3].tolist()
    s1 = raw.iloc[4:].copy()
    s1.columns = header
    s1 = s1.dropna(subset=["Isolate name", "Standardized name"]).copy()

    map_out = Path(args.map_out)
    map_out.parent.mkdir(parents=True, exist_ok=True)
    s1[["Isolate name", "Standardized name", "Clades", "Ploidy", "Zygosity"]].to_csv(
        map_out, sep="\t", index=False
    )

    sel = pd.read_csv(args.strains, sep="\t")
    ph = pd.read_csv(args.pheno_matrix, sep="\t", index_col=0)

    # Matching by strain name (no matter the letters' height and spaces)
    s1["_key"] = s1["Isolate name"].astype(str).str.strip().str.lower()
    sel["_key"] = sel["strain_name"].astype(str).str.strip().str.lower()

    m = sel.merge(
        s1[["_key", "Isolate name", "Standardized name", "Ploidy"]],
        on="_key",
        how="left",
    )
    matched = m[m["Standardized name"].isin(ph.index)].copy()
    print(f"Matched {len(matched)}/{len(sel)} samples to the phenotype matrix")

    sub_ph = ph.loc[matched["Standardized name"]]
    counts = sub_ph.notna().sum().sort_values(ascending=False)
    print("\nTop 10 criterias by non-empty conditions:")
    print(counts.head(10))

    cond = args.condition if args.condition else counts.index[0]
    if cond not in sub_ph.columns:
        raise ValueError(f"Didn't find condition '{cond}' in phenotype matrix.")

    out = pd.DataFrame({
        "#IID": matched["sample_id"].values,
        cond: sub_ph[cond].values,
    }).dropna(subset=[cond])

    pheno_out = Path(args.pheno_out)
    pheno_out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(pheno_out, sep="\t", index=False)
    print(f"\nSaved {pheno_out} ({len(out)}samples) for the condition: {cond}")


if __name__ == "__main__":
    main()
