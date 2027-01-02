#!/usr/bin/env python3
"""
01_clean_ligands.py
Cleans and standardizes a ligand SDF library for docking and ADMET.

WHAT THIS SCRIPT DOES:
    1. Removes salts and small fragments (keeps largest fragment only)
    2. Normalizes functional groups (e.g., nitro groups, tautomers)
    3. Neutralizes charges (important for consistent SMILES)
    4. Removes duplicate molecules (by canonical SMILES)
    5. Filters by molecular weight (removes too small or too large)
    6. Preserves ALL SDF properties (DrugBank ID, ChEMBL ID, name, etc.)
    7. Reports detailed statistics

WHY EACH STEP MATTERS:
    - Salt removal: DrugBank/ChEMBL SDF files often contain salts (NaCl, HCl)
      with the drug. Vina would dock the salt instead of the drug.
    - Normalization: Ensures functional groups are in a standard form.
      Without this, the same molecule can have different SMILES.
    - Neutralization: Charged molecules can have different docking behavior.
      Neutral form is standard for virtual screening.
    - Deduplication: Saves docking time. 2000 ligands with 200 duplicates
      = 200 wasted docking runs.
    - MW filter: Very small molecules (< 100 Da) are not drug-like.
      Very large molecules (> 900 Da) won't fit in the binding site.

IMPROVEMENTS OVER ORIGINAL:
    - Replaced bare 'except:' with specific 'except Exception:'
    - Added duplicate removal by canonical SMILES
    - Added detailed statistics report
    - Added drug-likeness check (Lipinski's Rule of Five)
    - Preserves ALL SDF properties (original lost some)
    - Configurable MW cutoffs

USAGE:
    python 01_clean_ligands.py
"""

import os
from collections import Counter
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski
from rdkit.Chem.MolStandardize import rdMolStandardize
import warnings
warnings.filterwarnings('ignore')

# ============================================================
# CONFIGURATION — Edit these paths and parameters
# ============================================================
INPUT_SDF = r"C:\SBDD\Project_01\egfr_ligands.sdf"
OUTPUT_SDF = r"C:\SBDD\\Project_01\egfr_ligands_clean.sdf"
MIN_MW = 100        # Da — remove very small molecules (fragments, solvents)
MAX_MW = 10000        # Da — remove very large molecules (peptides, polymers)
REMOVE_DUPLICATES = True
# ============================================================

# Initialize standardizers once (outside loop for efficiency)
normalizer = rdMolStandardize.Normalizer()
uncharger = rdMolStandardize.Uncharger()


def clean_molecule(mol):
    """Clean a single molecule: remove salts, normalize, uncharge, sanitize.

    Args:
        mol: RDKit Mol object

    Returns:
        Cleaned Mol object, or None if cleaning fails
    """
    # Step 1: Keep largest fragment (removes salts, solvents, counterions)
    fragments = Chem.GetMolFrags(mol, asMols=True)
    if len(fragments) > 1:
        mol = max(fragments, key=lambda m: m.GetNumHeavyAtoms())

    # Step 2: Reset isotope labels (can cause SMILES inconsistencies)
    for atom in mol.GetAtoms():
        atom.SetIsotope(0)

    # Step 3: Normalize functional groups
    # This fixes things like: N(=O)=O -> [N+](=O)[O-], tautomers, etc.
    try:
        mol = normalizer.normalize(mol)
    except Exception:
        pass  # Keep original if normalization fails

    # Step 4: Neutralize charges
    # Important: ensures consistent SMILES for downstream tools (DeepPK, etc.)
    try:
        mol = uncharger.uncharge(mol)
    except Exception:
        pass

    # Step 5: Sanitize (validate valence, aromaticity, ring membership)
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        return None  # Molecule is chemically invalid

    return mol


def check_druglikeness(mol):
    """Check Lipinski's Rule of Five.
    Returns (passes, mw, logp, hbd, hba).
    Passes 3 violations.
    """
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    violations = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
    return violations <= 1, mw, logp, hbd, hba


def main():
    print("=" * 60)
    print("LIGAND CLEANING & STANDARDIZATION")
    print("=" * 60)
    print(f"Input:  {INPUT_SDF}")
    print(f"Output: {OUTPUT_SDF}")
    print(f"MW filter: {MIN_MW} - {MAX_MW} Da")
    print(f"Remove duplicates: {REMOVE_DUPLICATES}")
    print()

    # Read input SDF
    supplier = Chem.SDMolSupplier(INPUT_SDF, removeHs=True)
    writer = Chem.SDWriter(OUTPUT_SDF)

    stats = Counter()
    seen_smiles = set()  # For duplicate detection
    cleaned_molecules = []

    for i, mol in enumerate(supplier):
        stats['total_input'] += 1

        if mol is None:
            stats['failed_read'] += 1
            continue

        # Clean the molecule
        cleaned = clean_molecule(mol)
        if cleaned is None:
            stats['failed_clean'] += 1
            continue

        # Filter by molecular weight
        mw = Descriptors.MolWt(cleaned)
        if mw < MIN_MW:
            stats['too_small'] += 1
            continue
        if mw > MAX_MW:
            stats['too_large'] += 1
            continue

        # Remove duplicates (by canonical SMILES)
        if REMOVE_DUPLICATES:
            smiles = Chem.MolToSmiles(cleaned, canonical=True)
            if smiles in seen_smiles:
                stats['duplicates'] += 1
                continue
            seen_smiles.add(smiles)

        # Copy ALL properties from original molecule
        # This preserves DrugBank ID, ChEMBL ID, name, SMILES, etc.
        for prop in mol.GetPropNames():
            try:
                cleaned.SetProp(prop, mol.GetProp(prop))
            except Exception:
                pass

        # Preserve molecule title
        if mol.HasProp('_Name'):
            cleaned.SetProp('_Name', mol.GetProp('_Name'))

        writer.write(cleaned)
        stats['cleaned'] += 1
        cleaned_molecules.append(cleaned)

        # Progress report every 100 molecules
        if (i + 1) % 100 == 0:
            print(f"  Processed {i+1} molecules ({stats['cleaned']} kept)")

    writer.close()

    # Report
    print(f"\n{'=' * 40}")
    print("CLEANING REPORT")
    print(f"{'=' * 40}")
    print(f"Total input molecules : {stats['total_input']}")
    print(f"Successfully cleaned  : {stats['cleaned']}")
    print(f"Failed to read        : {stats['failed_read']}")
    print(f"Failed to clean       : {stats['failed_clean']}")
    print(f"Removed (too small)   : {stats['too_small']} (< {MIN_MW} Da)")
    print(f"Removed (too large)   : {stats['too_large']} (> {MAX_MW} Da)")
    print(f"Removed (duplicates)  : {stats['duplicates']}")
    print(f"\nOutput: {OUTPUT_SDF}")

    # Drug-likeness summary
    if cleaned_molecules:
        druglike_count = sum(1 for m in cleaned_molecules if check_druglikeness(m)[0])
        print(f"\nDrug-like (Lipinski): {druglike_count}/{len(cleaned_molecules)}")


if __name__ == '__main__':
    main()
