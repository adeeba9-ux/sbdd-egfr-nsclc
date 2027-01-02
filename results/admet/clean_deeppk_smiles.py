#!/usr/bin/env python
"""
Clean a CSV of SMILES for DeepPK using RDKit.

Edit the settings below, then run:
    python clean_deeppk_smiles.py
"""

import pandas as pd
from pathlib import Path
from rdkit import Chem

# ============================================================
# EDIT THESE SETTINGS
# ============================================================
INPUT_FILE     = r"C:\SBDD\Project_01\admet\deeppk_input_raw.csv"
SMILES_COLUMN  = "SMILES"      # exact column name in your CSV
OUTPUT_DIR     = r"C:\SBDD\Project_01\admet"
# ============================================================


def clean_file(input_file, smiles_column, output_dir):

    data = pd.read_csv(input_file)

    if smiles_column not in data.columns:
        raise ValueError(
            f"Column {smiles_column!r} not found. "
            f"Available columns: {list(data.columns)}"
        )

    cleaned, audit = [], []

    for csv_line, value in enumerate(data[smiles_column], start=2):
        original = "" if pd.isna(value) else str(value).strip()
        status, action, fragment_count, canonical = "", "", "", ""

        if not original:
            status, action = "EMPTY", "Excluded: empty SMILES"
        else:
            mol = Chem.MolFromSmiles(original)
            if mol is None:
                status = "INVALID"
                action = "Excluded: RDKit could not parse"
            else:
                fragments = list(Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True))
                fragment_count = len(fragments)

                if len(fragments) == 1:
                    selected = mol
                    status, action = "VALID_CONNECTED", "Kept; canonicalized"
                else:
                    remaining, removed_oxygen = [], 0
                    for fragment in fragments:
                        atoms = list(fragment.GetAtoms())
                        is_isolated_neutral_oxygen = (
                            len(atoms) == 1
                            and atoms[0].GetAtomicNum() == 8
                            and atoms[0].GetFormalCharge() == 0
                            and atoms[0].GetIsotope() == 0
                        )
                        if is_isolated_neutral_oxygen:
                            removed_oxygen += 1
                        else:
                            remaining.append(fragment)

                    if removed_oxygen and len(remaining) == 1:
                        selected = remaining[0]
                        status = "CLEANED_WATER_FRAGMENT"
                        action = (
                            f"Removed {removed_oxygen} isolated oxygen fragment(s); "
                            "retained the remaining component; canonicalized"
                        )
                    else:
                        status = "DISCONNECTED_REVIEW"
                        action = "Excluded: multiple components need manual review"

                if status in {"VALID_CONNECTED", "CLEANED_WATER_FRAGMENT"}:
                    canonical = Chem.MolToSmiles(
                        selected, canonical=True, isomericSmiles=True
                    )
                    final_mol = Chem.MolFromSmiles(canonical)
                    if final_mol is None or len(Chem.GetMolFrags(final_mol)) != 1:
                        status = "FINAL_CHECK_FAILED"
                        action = "Excluded: canonical output failed final check"
                        canonical = ""
                    else:
                        cleaned.append({"SMILES": canonical})

        audit.append({
            "source_csv_line": csv_line,
            "status": status,
            "fragments": fragment_count,
            "action": action,
            "original_smiles": original,
            "clean_smiles": canonical,
        })

    input_file = Path(input_file)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    clean_path = output_dir / f"deeppk_input_cleaned.csv"
    audit_path = output_dir / f"deeppk_input_raw_SMILES_audit.csv"

    pd.DataFrame(cleaned, columns=["SMILES"]).to_csv(clean_path, index=False)
    pd.DataFrame(audit).to_csv(audit_path, index=False)

    print(f"Input rows: {len(data)}")
    print(f"Clean SMILES: {len(cleaned)}")
    print(f"Excluded: {len(data) - len(cleaned)}")
    print(f"Clean file: {clean_path}")
    print(f"Audit file: {audit_path}")


if __name__ == "__main__":
    clean_file(INPUT_FILE, SMILES_COLUMN, OUTPUT_DIR)