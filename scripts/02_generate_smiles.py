#!/usr/bin/env python3
"""
02_generate_smiles.py — THE CRITICAL MISSING SCRIPT
Generates canonical SMILES + molecular properties for ADMET/DeepPK.

This was completely missing from the original pipeline.
Without canonical SMILES, DeepPK cannot process any ligand.

Output: ligand_mapping.csv (full mapping) + deeppk_input.csv (for DeepPK)
"""

import os
import csv
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors
import warnings
warnings.filterwarnings('ignore')

# ============================================================
# CONFIGURATION — Edit these paths
# ============================================================
INPUT_SDF = r"C:\test_docking\sdf_ligands\ligands_clean.sdf"
OUTPUT_CSV = r"C:\test_docking\sdf_ligands\ligand_mapping.csv"
DEEPPK_CSV = r"C:\test_docking\admet\deeppk_input_raw.csv"
LIGAND_PREFIX = "ligand_"
# ============================================================

# Property name variations across databases
ID_PROPERTIES = [
    "DATABASE_ID", "DRUGBANK_ID", "DrugBank ID",
    "CHEMBL_ID", "ChEMBL_ID", "chembl_id", "chemblid",
    "Molecule ChEMBL ID",
    "PUBCHEM_CID", "CID", "PubChem CID",
    "ID", "id", "Compound_ID",
]

NAME_PROPERTIES = [
    "PREF_NAME", "Pref_Name", "GENERIC_NAME", "Generic_Name",
    "MOLECULE_NAME", "Molecule Name", "NAME", "Name",
    "DRUGBANK_NAME", "DrugBank Name", "TITLE", "Title",
]


def get_property(mol, prop_list):
    for prop in prop_list:
        if mol.HasProp(prop):
            value = mol.GetProp(prop).strip()
            if value:
                return value
    if mol.HasProp('_Name'):
        name = mol.GetProp('_Name').strip()
        if name:
            return name
    return ""


def calculate_properties(mol):
    return {
        'Canonical_SMILES': Chem.MolToSmiles(mol, canonical=True),
        'Molecular_Formula': rdMolDescriptors.CalcMolFormula(mol),
        'MW': round(Descriptors.MolWt(mol), 2),
        'LogP': round(Crippen.MolLogP(mol), 2),
        'TPSA': round(Descriptors.TPSA(mol), 2),
        'HBD': Lipinski.NumHDonors(mol),
        'HBA': Lipinski.NumHAcceptors(mol),
        'Rotatable_Bonds': Lipinski.NumRotatableBonds(mol),
        'Lipinski_Violations': sum([
            Descriptors.MolWt(mol) > 500, Crippen.MolLogP(mol) > 5,
            Lipinski.NumHDonors(mol) > 5, Lipinski.NumHAcceptors(mol) > 10,
        ]),
    }


def main():
    print("=" * 60)
    print("SMILES GENERATION FOR ADMET/DEEPPK")
    print("=" * 60)

    os.makedirs(os.path.dirname(OUTPUT_CSV), exist_ok=True)
    os.makedirs(os.path.dirname(DEEPPK_CSV), exist_ok=True)

    supplier = Chem.SDMolSupplier(INPUT_SDF, removeHs=True)
    records = []
    ligand_num = 0

    for mol in supplier:
        if mol is None:
            continue
        ligand_num += 1
        ligand_id = f"{LIGAND_PREFIX}{ligand_num}"
        original_id = get_property(mol, ID_PROPERTIES)
        molecule_name = get_property(mol, NAME_PROPERTIES)
        props = calculate_properties(mol)
        records.append({
            'Ligand_ID': ligand_id, 'Original_ID': original_id,
            'Molecule_Name': molecule_name, **props,
        })

    fieldnames = ['Ligand_ID', 'Original_ID', 'Molecule_Name',
                  'Canonical_SMILES', 'Molecular_Formula', 'MW',
                  'LogP', 'TPSA', 'HBD', 'HBA', 'Rotatable_Bonds',
                  'Lipinski_Violations']

    with open(OUTPUT_CSV, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(records)

    with open(DEEPPK_CSV, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['SMILES', 'Name'])
        for rec in records:
            name = rec['Original_ID'] or rec['Molecule_Name'] or rec['Ligand_ID']
            writer.writerow([rec['Canonical_SMILES'], name])

    print(f"Total molecules: {len(records)}")
    print(f"With original ID: {sum(1 for r in records if r['Original_ID'])}")
    print(f"Drug-like: {sum(1 for r in records if r['Lipinski_Violations'] <= 1)}")
    print(f"\nFiles: {OUTPUT_CSV} + {DEEPPK_CSV}")


if __name__ == '__main__':
    main()
