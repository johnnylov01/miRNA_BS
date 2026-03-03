import pandas as pd
import os

df_metadata = pd.read_csv(snakemake.input[1], sep=",")
df_controles = pd.read_csv(snakemake.input[0], sep="\t")
df_clasificacion = df_controles.merge(
    df_metadata[["Run", "LibraryStrategy", "fa", "BioProject"]],
    on="Run", how="left"
)

os.makedirs("txt", exist_ok=True)
df_clasificacion["LibraryStrategy"] = df_clasificacion["LibraryStrategy"].fillna("Unknown")
df_clasificacion["fa"] = df_clasificacion["fa"].fillna("Unknown")
df_clasificacion["BioProject"] = df_clasificacion["BioProject"].fillna("Unknown")

for strategy, df_sub in df_clasificacion.groupby("LibraryStrategy"):
    safe_name = strategy.replace("/", "-").replace(" ", "-")
    output_path = f"txt/{safe_name}.txt"
    df_sub.to_csv(output_path, sep="\t", index=False)

    for _, row in df_sub.iterrows():  # ← indentado DENTRO del primer for
        strategy    = row["LibraryStrategy"]
        treatment   = row["Treatment"]
        bioproject  = row["BioProject"]
        layout      = row["fa"]
        run         = row["Run"]
        organism    = row["Organism"]

        safe_strategy   = str(strategy).replace("/", "-").replace(" ", "-")
        safe_treatment  = str(treatment).replace("/", "-").replace(" ", "-")
        safe_layout     = str(layout).replace("/", "-").replace(" ", "-")
        safe_organism   = str(organism).replace("/", "-").replace(" ", "-")
        safe_bioproject = str(bioproject).replace("/", "-")
        safe_run        = str(run)

        if "control" in safe_treatment.lower():
            safe_treatment = "Control"

        path = f"Pipeline/{safe_strategy}/{safe_layout}/{safe_organism}/{safe_bioproject}/{safe_treatment}/{safe_run}"

        for subdir in ["data", "qc", "trimming", "aligned", "counts", "results"]:
            os.makedirs(f"{path}/{subdir}", exist_ok=True)