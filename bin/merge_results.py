import pandas as pd
import sys

docking = pd.read_csv(sys.argv[1])
admet   = pd.read_csv(sys.argv[2])
ml      = pd.read_csv(sys.argv[3])

docking = docking.rename(columns={"compound": "name"})

# Map compound_N filenames back to their real names (fixed order from compounds.smi)
name_map = {
    "compound_1": "aspirin",
    "compound_2": "caffeine",
    "compound_3": "ibuprofen",
    "compound_4": "fragment1",
    "compound_5": "fragment2",
    "compound_6": "XF1",
}
docking["match_name"] = docking["name"].map(name_map).fillna(docking["name"])

admet = admet.rename(columns={"name": "match_name"})
ml    = ml.rename(columns={"name": "match_name"})

merged = docking.merge(admet[["match_name", "verdict", "mol_weight", "logp"]], on="match_name", how="left")
merged = merged.merge(ml[["match_name", "predicted_pIC50"]], on="match_name", how="left")

merged = merged.drop(columns=["match_name"]).sort_values("best_affinity_kcal_mol")
merged.to_csv("master_results.csv", index=False)
print(merged.to_string(index=False))
