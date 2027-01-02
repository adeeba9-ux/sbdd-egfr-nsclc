#!/usr/bin/env python3
"""
04_sdf_to_pdbqt.py
Converts 3D SDF to PDBQT format for AutoDock Vina.
Also validates that all output files have real 3D coordinates.

WHAT THIS SCRIPT DOES:
    1. Converts SDF -> PDBQT using OpenBabel (direct, no intermediate PDB)
    2. Adds Gasteiger partial charges (required by Vina)
    3. Protonates at pH 7.4 (physiological pH)
    4. Validates all PDBQT files have real 3D coordinates (Z varies)
    5. Reports any flat (2D) files that need re-conversion

WHY DIRECT SDF -> PDBQT (NOT SDF -> PDB -> PDBQT):
    The intermediate PDB format loses bond orders and aromaticity.
    This causes incorrect atom typing in Vina, leading to wrong results.
    Always convert directly: SDF -> PDBQT.

WHY GASTEIGER CHARGES:
    AutoDock Vina uses Gasteiger partial charges for electrostatic
    scoring. Other charge models (MMFF94, AM1-BCC) are not compatible
    with Vina's scoring function.

WHY pH 7.4:
    Physiological pH. This ensures ionizable groups (COOH, NH2) are
    in the correct protonation state for binding at physiological conditions.

USAGE:
    python 04_sdf_to_pdbqt.py
"""

import os
import glob
import subprocess

# ============================================================
# CONFIGURATION
# ============================================================
INPUT_SDF = r"C:\SBDD\Project_01\egfr_ligands_3D.sdf"
OUTPUT_DIR = r"C:\SBDD\Project_01\egfr_pdbqt_ligands"
# ============================================================


def check_3d(pdbqt_path):
    """Check if a PDBQT file has real 3D coordinates (Z varies)."""
    z_vals = set()
    with open(pdbqt_path) as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                try:
                    z_vals.add(round(float(line[46:54]), 3))
                except (ValueError, IndexError):
                    pass
    return len(z_vals) > 1


def main():
    print("=" * 60)
    print("SDF TO PDBQT CONVERSION")
    print("=" * 60)
    print(f"Input:  {INPUT_SDF}")
    print(f"Output: {OUTPUT_DIR}")
    print()

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # Convert using OpenBabel
    # -m = multi-molecule output (one PDBQT per molecule)
    # -p 7.4 = protonate at pH 7.4
    # --partialcharge gasteiger = use Gasteiger charges (required by Vina)
    cmd = [
        'obabel', INPUT_SDF,
        '-O', os.path.join(OUTPUT_DIR, 'ligand_.pdbqt'),
        '-m', '-p', '7.4', '--partialcharge', 'gasteiger'
    ]

    print("Running OpenBabel conversion...")
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        print(f"ERROR: OpenBabel conversion failed")
        print(f"stderr: {result.stderr}")
        return

    # Count and validate output files
    pdbqt_files = sorted(glob.glob(os.path.join(OUTPUT_DIR, "*.pdbqt")))
    print(f"\nCreated {len(pdbqt_files)} PDBQT files")

    # Validate 3D coordinates
    flat_files = []
    for fpath in pdbqt_files:
        if not check_3d(fpath):
            flat_files.append(os.path.basename(fpath))

    if flat_files:
        print(f"\n[WARNING] {len(flat_files)} files are FLAT (2D) — re-convert these:")
        for f in flat_files[:10]:
            print(f"  {f}")
        if len(flat_files) > 10:
            print(f"  ... and {len(flat_files) - 10} more")
    else:
        print("\n[OK] All PDBQT files have real 3D coordinates. Ready for docking.")


if __name__ == '__main__':
    main()
