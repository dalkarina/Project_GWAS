
"""
Helps select a phenotype for GWAS by evaluating phenotype variability (standard deviation)
and the proportion of variance explained by clade (clade_R2).

The script:
- Loads the selected strains from selected_strains.tsv.
- Loads normalized phenotypic measurements from the phenotype matrix.
- Loads isolate and clade information from Table S1 of the supplementary Excel file.
- Matches selected strains to phenotypes and available clade annotations.
- Calculates the standard deviation and clade R² for each condition.
- Prints conditions sorted from the highest to lowest phenotypic variability.

Run from the project directory:
    python scripts/pheno_choose.py
"""


from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent

sel = pd.read_csv(ROOT / "samples/selected_strains.tsv", sep="\t", dtype=str)
ph = pd.read_csv(ROOT / "data/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz", sep="\t", index_col=0)

raw = pd.read_excel(ROOT / "data/41586_2018_30_MOESM3_ESM.xls", sheet_name="Table S1", header=None)
s1 = raw.iloc[4:].copy()
s1.columns = raw.iloc[3].tolist()
s1 = s1.dropna(subset=["Isolate name", "Standardized name"])

m = sel.merge(s1[["Isolate name", "Standardized name", "Clades"]],
              left_on="strain_name", right_on="Isolate name")
m = m[m["Standardized name"].isin(ph.index)]
print(f"Szczepy z fenotypem: {len(m)}/{len(sel)}\n")

d = ph.loc[m["Standardized name"]].reset_index(drop=True)
clade = m["Clades"].fillna("unknown").values

rows = []
for c in d.columns:
    y = d[c]
    ok = y.notna().values
    if ok.sum() < 30:
        continue
    yy = y[ok]
    ss_between = (yy.groupby(clade[ok]).transform("mean").sub(yy.mean()) ** 2).sum()
    rows.append((c, ok.sum(), yy.std(), ss_between / ((yy - yy.mean()) ** 2).sum()))

res = pd.DataFrame(rows, columns=["condition", "n", "sd", "clade_R2"]).sort_values("sd", ascending=False)
print(res.to_string(index=False))
