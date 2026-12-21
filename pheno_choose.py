import pandas as pd

sel = pd.read_csv("ENA_data/samples/selected_strains.tsv", sep="\t")
mp  = pd.read_csv("data/1011_isolate_to_std.tsv", sep="\t")
ph  = pd.read_csv("pheno_35Conditions_NormalizedByYPD.txt", sep="\t", index_col=0)

m = sel.merge(mp, left_on="strain_name", right_on="Isolate name")
d = ph.loc[m["Standardized name"]].copy()
clade = m["Clades"].values

rows = []
for c in d.columns:
    y = d[c].reset_index(drop=True)
    ok = y.notna().values
    if ok.sum() < 30:
        continue
    yy = y[ok]
    ss_between = (yy.groupby(clade[ok]).transform("mean").sub(yy.mean()) ** 2).sum()
    rows.append((c, ok.sum(), yy.std(), ss_between / ((yy - yy.mean()) ** 2).sum()))

res = pd.DataFrame(rows, columns=["condition", "n", "sd", "clade_R2"]).sort_values("sd", ascending=False)
print(res.to_string(index=False))