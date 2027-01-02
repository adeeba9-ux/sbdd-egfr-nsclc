#!/usr/bin/env python3
"""
06_extract_results.py
Extracts docking scores from all Vina result PDBQT files.
Merges with ligand mapping to trace back original names and SMILES.

WHAT THIS SCRIPT DOES:
    1. Reads all docked_*.pdbqt files from the results directory
    2. Extracts ALL poses (not just the first) with their scores
    3. Merges with ligand_mapping.csv to get original IDs, names, SMILES
    4. Creates two output files:
       - binding_energies_full.csv: all poses with all data
       - binding_energies_summary.csv: best pose per ligand, sorted by score
    5. Prints top 10 ligands by binding affinity

WHY EXTRACT ALL POSES:
    Vina can output up to 9 poses per ligand (num_modes=9).
    The best pose (lowest energy) is not always the most realistic.
    Having all poses allows you to:
    - Check pose diversity (are poses similar or very different?)
    - Select alternative poses if the best one looks wrong in VMD
    - Do cluster analysis (Step 8)

WHY MERGE WITH MAPPING:
    Your docking files are named ligand_1.pdbqt, ligand_2.pdbqt, etc.
    To know which drug each number corresponds to, you need the mapping
    file (ligand_mapping.csv) that links ligand_1 -> DrugBank ID -> Name.
    This script does the merge automatically.

IMPROVEMENTS OVER ORIGINAL:
    - Extracts ALL poses (original only got the first)
    - Uses os.path.basename() (original used split('\\') — fails on Linux)
    - Merges with mapping automatically (original required separate script)
    - Handles missing/corrupt files gracefully
    - Prints top 10 ligands with original names
    - Creates both full and summary CSV files

USAGE:
    python 06_extract_results.py
"""

import os
import glob
import pandas as pd

# ============================================================
# CONFIGURATION
# ============================================================
RESULTS_DIR = r"C:\SBDD\Project_01\results"
MAPPING_CSV = r"C:\SBDD\Project_01\ligand_mapping.csv"
OUTPUT_FULL = r"C:\SBDD\Project_01\results\binding_energies_full.csv"
OUTPUT_SUMMARY = r"C:\SBDD\Project_01\results\binding_energies_summary.csv"
# ============================================================


def extract_scores(pdbqt_path):
    """Extract all Vina result scores from a PDBQT file.

    Vina writes scores as: REMARK VINA RESULT:  -8.3  0.000  0.000
    Where columns are: affinity, RMSD_lower_bound, RMSD_upper_bound

    Returns list of (affinity, rmsd_lb, rmsd_ub) tuples.
    """
    scores = []
    with open(pdbqt_path, 'r') as f:
        for line in f:
            if line.startswith('REMARK VINA RESULT:'):
                parts = line.strip().split()
                # parts = ['REMARK', 'VINA', 'RESULT:', '-8.3', '0.000', '0.000']
                try:
                    affinity = float(parts[3])
                    rmsd_lb = float(parts[4])
                    rmsd_ub = float(parts[5])
                    scores.append((affinity, rmsd_lb, rmsd_ub))
                except (IndexError, ValueError):
                    continue
    return scores


def main():
    print("=" * 60)
    print("RESULTS EXTRACTION & LIGAND TRACEBACK")
    print("=" * 60)

    # Find all docked files
    result_files = sorted(glob.glob(os.path.join(RESULTS_DIR, "docked_*.pdbqt")))

    if not result_files:
        print(f"ERROR: No docked_*.pdbqt files found in {RESULTS_DIR}")
        return

    print(f"Found {len(result_files)} result files")

    # Extract scores from all files
    all_results = []
    for result_file in result_files:
        # Extract ligand name from filename
        # docked_ligand_1.pdbqt -> ligand_1
        basename = os.path.basename(result_file)
        ligand_name = basename.replace("docked_", "").replace(".pdbqt", "")

        scores = extract_scores(result_file)

        if not scores:
            print(f"  WARNING: No scores found in {basename}")
            continue

        # Save all poses
        for pose_num, (affinity, rmsd_lb, rmsd_ub) in enumerate(scores, 1):
            all_results.append({
                'Ligand': ligand_name,
                'Pose': pose_num,
                'Affinity': affinity,
                'RMSD_lb': rmsd_lb,
                'RMSD_ub': rmsd_ub,
            })

    # Create DataFrame
    df = pd.DataFrame(all_results)

    # Merge with mapping if available
    if os.path.exists(MAPPING_CSV):
        print(f"Merging with mapping: {MAPPING_CSV}")
        mapping = pd.read_csv(MAPPING_CSV)

        # Ensure the join column matches
        if 'Ligand_ID' in mapping.columns:
            mapping = mapping.rename(columns={'Ligand_ID': 'Ligand'})

        # Merge (left join keeps all docking results)
        df = df.merge(mapping, on='Ligand', how='left')
        print(f"  Merged {len(df)} rows with mapping data")
    else:
        print(f"  WARNING: Mapping file not found: {MAPPING_CSV}")
        print(f"  Output will not have original IDs or SMILES")

    # Save full results (all poses)
    df.to_csv(OUTPUT_FULL, index=False)

    # Create summary (best pose per ligand)
    best_idx = df.groupby('Ligand')['Affinity'].idxmin()
    summary = df.loc[best_idx].sort_values('Affinity')
    summary.to_csv(OUTPUT_SUMMARY, index=False)

    # Report
    print(f"\n{'=' * 40}")
    print("EXTRACTION REPORT")
    print(f"{'=' * 40}")
    print(f"Total ligands docked : {df['Ligand'].nunique()}")
    print(f"Total poses extracted: {len(df)}")
    if df['Pose'].max() > 1:
        print(f"Average poses/ligand : {len(df) / df['Ligand'].nunique():.1f}")

    # Print top 10
    print(f"\nTop 10 ligands by binding affinity:")
    header = f"  {'Ligand':<18} {'Original_ID':<15} {'Affinity':>10} {'Name':<20}"
    print(header)
    print(f"  {'-'*18} {'-'*15} {'-'*10} {'-'*20}")

    for _, row in summary.head(10).iterrows():
        ligand = row['Ligand']
        orig_id = str(row.get('Original_ID', 'N/A'))
        affinity = row['Affinity']
        name = str(row.get('Molecule_Name', 'N/A'))
        # Truncate long values
        if len(orig_id) > 14: orig_id = orig_id[:14]
        if len(name) > 19: name = name[:19]
        print(f"  {ligand:<18} {orig_id:<15} {affinity:>10.2f} {name:<20}")

    print(f"\nFiles written:")
    print(f"  Full results : {OUTPUT_FULL}")
    print(f"  Summary      : {OUTPUT_SUMMARY}")


if __name__ == '__main__':
    main()
