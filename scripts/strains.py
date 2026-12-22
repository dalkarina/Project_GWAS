import pandas as pd

sel = pd.read_csv(
    "ENA_data/samples/selected_samples.tsv",
    sep="\t"
)

ena = pd.read_csv(
    "ENA_data/samples/ena_metadata.tsv",
    sep="\t"
)

merged = sel.merge(
    ena[["run_accession", "sample_title"]],
    on="run_accession",
    how="left"
)

selected_strains = merged[
    ["sample_id", "run_accession", "sample_accession", "sample_alias", "sample_title"]
].copy()

selected_strains["strain_name"] = (
    selected_strains["sample_title"]
    .str.replace(
        r"^1002 Saccharomyces cerevisiae genomes project, sample\s*",
        "",
        regex=True
    )
)

selected_strains = selected_strains.drop(columns=["sample_title"])

selected_strains.to_csv(
    "ENA_data/samples/selected_strains.tsv",
    sep="\t",
    index=False
)