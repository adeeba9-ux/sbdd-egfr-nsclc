import pandas as pd

docking = pd.read_csv("binding_energies.csv")
mapping = pd.read_csv("ligand_mapping.csv")

result = docking.merge(mapping, on="Ligand", how="left")

result.to_csv("docking_with_chembl.csv", index=False)

print(result.head())