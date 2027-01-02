#!/usr/bin/env python3
"""
03_convert_to_3D.py
Generates 3D coordinates for ligands using RDKit ETKDG.

WHAT THIS SCRIPT DOES:
    1. Reads cleaned 2D (or 3D) SDF file
    2. Adds hydrogen atoms (required for 3D embedding)
    3. Generates 3D coordinates using ETKDGv3 (best RDKit method)
    4. Optimizes geometry with MMFF94 (falls back to UFF if MMFF fails)
    5. Saves successful molecules to ligands_3D.sdf
    6. Saves failed molecules to ligands_3D_failed.sdf for inspection
    7. Preserves ALL SDF properties
    8. Reports which method was used for each molecule

WHY 3D COORDINATES ARE ESSENTIAL:
    AutoDock Vina needs real 3D coordinates (X, Y, Z all vary).
    If your SDF is 2D (Z = 0.000 for all atoms), Vina will run
    but return WRONG binding poses and WRONG affinities.
    2D -> 3D conversion fixes this.

WHY ETKDGv3:
    ETKDGv3 (Experimental-Torsion Knowledge Distance Geometry, version 3)
    is RDKit's best method for generating 3D conformers. It uses
    experimental torsion angle preferences to produce realistic geometries.
    It's better than the older ETKDG and much better than random embedding.

WHY MMFF94 + UFF FALLBACK:
    MMFF94 (Merck Molecular Force Field 94) is optimized for drug-like
    molecules and gives better geometries. However, it fails on some
    molecules (e.g., with unusual atom types). UFF (Universal Force Field)
    handles a wider range of elements, so it's used as a fallback.

IMPROVEMENTS OVER ORIGINAL:
    - Tracks failed embeddings (original just printed warnings)
    - Falls back to UFF if MMFF94 fails (original saved unoptimized)
    - Uses random seeds for reproducibility (original was random)
    - Multiple embedding attempts with different seeds
    - Preserves ALL SDF properties (original lost some)
    - Saves failed molecules separately for inspection
    - Reports which optimization method was used

USAGE:
    python 03_convert_to_3D.py
"""

import os
from rdkit import Chem
from rdkit.Chem import AllChem
import warnings
warnings.filterwarnings('ignore')

# ============================================================
# CONFIGURATION
# ============================================================
INPUT_SDF = r"C:\SBDD\Project_01\egfr_ligands_clean.sdf"
OUTPUT_SDF = r"C:\SBDD\Project_01\egfr_ligands_3D.sdf"
FAILED_SDF = r"C:\SBDD\Project_01\ligands_3D_failed.sdf"
RANDOM_SEED = 42       # Fixed seed for reproducibility
MAX_ATTEMPTS = 3       # Embedding attempts per molecule
# ============================================================


def generate_3d(mol, seed=RANDOM_SEED):
    """Generate 3D coordinates for a molecule.

    Args:
        mol: RDKit Mol object (without explicit H)
        seed: Random seed for reproducibility

    Returns:
        (mol_with_3d, method_used) or (None, error_message)
    """
    # Add hydrogens — required for 3D embedding
    mol = Chem.AddHs(mol)

    # Try ETKDGv3 (best method) with multiple attempts
    params = AllChem.ETKDGv3()
    for attempt in range(MAX_ATTEMPTS):
        params.randomSeed = seed + attempt
        result = AllChem.EmbedMolecule(mol, params)
        if result == 0:  # 0 = success, -1 = failure
            break
    else:
        # ETKDGv3 failed — try random coordinates as last resort
        result = AllChem.EmbedMolecule(mol, randomSeed=seed, useRandomCoords=True)
        if result != 0:
            return None, "All embedding methods failed"

    # Optimize geometry
    # Try MMFF94 first (better for drug-like molecules)
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
        method = "ETKDGv3 + MMFF94"
    except Exception:
        # Fall back to UFF (handles more atom types)
        try:
            AllChem.UFFOptimizeMolecule(mol, maxIters=500)
            method = "ETKDGv3 + UFF"
        except Exception:
            method = "ETKDGv3 (no optimization)"

    return mol, method


def main():
    print("=" * 60)
    print("3D COORDINATE GENERATION")
    print("=" * 60)
    print(f"Input:  {INPUT_SDF}")
    print(f"Output: {OUTPUT_SDF}")
    print(f"Failed: {FAILED_SDF}")
    print(f"Seed:   {RANDOM_SEED} (reproducible)")
    print()

    supplier = Chem.SDMolSupplier(INPUT_SDF, removeHs=True)
    writer = Chem.SDWriter(OUTPUT_SDF)
    failed_writer = Chem.SDWriter(FAILED_SDF)

    total = 0
    success = 0
    failed = 0
    methods_used = {}
    failed_molecules = []

    for i, mol in enumerate(supplier):
        if mol is None:
            continue

        total += 1

        # Preserve properties before 3D generation (AddHs may lose them)
        props = {}
        for prop in mol.GetPropNames():
            props[prop] = mol.GetProp(prop)
        if mol.HasProp('_Name'):
            props['_Name'] = mol.GetProp('_Name')

        # Generate 3D coordinates
        mol_3d, method = generate_3d(mol)

        if mol_3d is not None:
            # Restore properties
            for prop, value in props.items():
                try:
                    mol_3d.SetProp(prop, value)
                except Exception:
                    pass

            writer.write(mol_3d)
            success += 1
            methods_used[method] = methods_used.get(method, 0) + 1

            # Progress report
            if total % 100 == 0:
                print(f"  Processed {total} molecules ({success} success, {failed} failed)")
        else:
            # Save failed molecule for inspection
            for prop, value in props.items():
                try:
                    mol.SetProp(prop, value)
                except Exception:
                    pass
            failed_writer.write(mol)
            failed += 1
            failed_molecules.append(f"Molecule #{i+1}: {method}")

    writer.close()
    failed_writer.close()

    # Report
    print(f"\n{'=' * 40}")
    print("3D GENERATION REPORT")
    print(f"{'=' * 40}")
    print(f"Total molecules  : {total}")
    print(f"Successful 3D    : {success}")
    print(f"Failed           : {failed}")
    print(f"\nMethods used:")
    for method, count in sorted(methods_used.items()):
        print(f"  {method}: {count}")

    if failed_molecules:
        print(f"\nFailed molecules ({len(failed_molecules)}):")
        for msg in failed_molecules[:10]:
            print(f"  {msg}")
        if len(failed_molecules) > 10:
            print(f"  ... and {len(failed_molecules) - 10} more")
        print(f"\nFailed molecules saved to: {FAILED_SDF}")
        print("Inspect these manually — they may need special handling.")

    print(f"\nOutput: {OUTPUT_SDF}")


if __name__ == '__main__':
    main()
