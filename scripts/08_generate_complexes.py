#!/usr/bin/env python3
"""
08_generate_complexes.py
Combines receptor with best-scoring docked ligand pose and outputs
standard-compliant PDB files ready for iMODS, MD (GROMACS/AMBER),
and interaction analysis (PLIP/Discovery Studio/PyMOL).
"""

import os
import subprocess
import glob

# ============================================================
# CONFIGURATION
# ============================================================
BASE = r"C:\SBDD\Project_01"
RECEPTOR = os.path.join(BASE, "egfr_receptor.pdbqt")
RESULTS_DIR = os.path.join(BASE, "redocked")
COMPLEXES_DIR = os.path.join(BASE, "complexes")
CONVERT_TO_PDB = True
# ============================================================


def extract_first_pose(pdbqt_path):
    """Extract only the first MODEL (best pose) from a multi-pose PDBQT."""
    ligand_lines = []
    in_first_model = False

    with open(pdbqt_path, 'r') as f:
        for line in f:
            if line.startswith('MODEL'):
                if in_first_model:
                    break
                in_first_model = True
                continue
            elif line.startswith('ENDMDL'):
                if in_first_model:
                    break
                continue
            elif line.startswith(('ATOM', 'HETATM')):
                if in_first_model:
                    ligand_lines.append(line)

    if not ligand_lines:
        with open(pdbqt_path, 'r') as f:
            ligand_lines = [
                line for line in f if line.startswith(('ATOM', 'HETATM'))
            ]

    return ligand_lines


def clean_pdb_lines(raw_pdb_path, clean_pdb_path):
    """
    Standardizes OpenBabel PDB output to strict RCSB PDB specifications:
    1. Removes duplicate atoms from alternate conformations (e.g., CYS 751, ASP 831).
    2. Inserts TER cards across sequence gaps (missing loops) and chain breaks.
    3. Converts ligand (UNL) records to HETATM on Chain B.
    4. Renumbers serial atom IDs sequentially and strips bloated CONECT blocks.
    """
    cleaned_records = []
    seen_atoms = set()
    prev_chain = None
    prev_resseq = None
    atom_serial = 1

    with open(raw_pdb_path, 'r') as f:
        for line in f:
            if not line.startswith(('ATOM  ', 'HETATM')):
                continue

            atom_name = line[12:16]
            alt_loc = line[16]
            res_name = line[17:20].strip()
            chain_id = line[21]
            res_seq_str = line[22:26].strip()
            res_seq = int(res_seq_str) if res_seq_str.isdigit() else 1

            # 1. Skip alternate conformation B or duplicate atom names in same residue
            if alt_loc not in (' ', 'A', '1'):
                continue
            atom_key = (chain_id, res_seq, atom_name.strip())
            if atom_key in seen_atoms:
                continue
            seen_atoms.add(atom_key)

            # 2. Identify ligand vs protein
            is_ligand = (res_name in ('UNL', 'LIG', 'UNK') or chain_id == ' ')

            if is_ligand:
                record_type = "HETATM"
                chain_id = "B"
                res_name_fmt = f"{res_name:<3}"
                res_seq = 1
            else:
                record_type = "ATOM  "
                res_name_fmt = f"{res_name:<3}"

            # 3. Insert TER card on chain change OR sequence gap > 1 (missing loop)
            if prev_chain is not None:
                if chain_id != prev_chain or (not is_ligand and prev_resseq is not None and (res_seq - prev_resseq) > 1):
                    cleaned_records.append("TER\n")

            # 4. Reconstruct strict 80-column PDB line (clearing altLoc to ' ')
            coords_and_occ = line[26:66]
            element = line[76:78] if len(line) >= 78 else "  "
            new_line = (
                f"{record_type:<6}{atom_serial:>5} {atom_name} "
                f"{res_name_fmt} {chain_id}{res_seq:>4}    "
                f"{coords_and_occ}          {element:>2}\n"
            )
            cleaned_records.append(new_line)

            atom_serial += 1
            prev_chain = chain_id
            prev_resseq = res_seq

    cleaned_records.append("TER\nEND\n")

    with open(clean_pdb_path, 'w') as out:
        out.writelines(cleaned_records)


def main():
    print("=" * 60)
    print("STANDARDIZED COMPLEX GENERATION")
    print("=" * 60)
    print(f"Receptor:  {RECEPTOR}")
    print(f"Results:   {RESULTS_DIR}")
    print(f"Output:    {COMPLEXES_DIR}\n")

    if not os.path.exists(RECEPTOR):
        print(f"ERROR: Receptor file not found: {RECEPTOR}")
        return

    os.makedirs(COMPLEXES_DIR, exist_ok=True)

    with open(RECEPTOR, 'r') as f:
        receptor_content = f.read()

    result_files = sorted(glob.glob(os.path.join(RESULTS_DIR, "docked_*.pdbqt")))
    if not result_files:
        print(f"ERROR: No docked_*.pdbqt files in {RESULTS_DIR}")
        return

    print(f"Found {len(result_files)} docked ligands")

    count = 0
    pdb_count = 0

    for result_file in result_files:
        basename = os.path.basename(result_file)
        ligand_name = basename.replace("docked_", "").replace(".pdbqt", "")

        ligand_lines = extract_first_pose(result_file)
        if not ligand_lines:
            print(f"  WARNING: No atoms found in {basename}")
            continue

        out_pdbqt = os.path.join(COMPLEXES_DIR, f"complex_{ligand_name}.pdbqt")
        with open(out_pdbqt, 'w') as outf:
            outf.write(receptor_content)
            if not receptor_content.endswith('\n'):
                outf.write('\n')
            outf.writelines(ligand_lines)

        if CONVERT_TO_PDB:
            raw_pdb = os.path.join(COMPLEXES_DIR, f"temp_{ligand_name}.pdb")
            out_pdb = os.path.join(COMPLEXES_DIR, f"complex_{ligand_name}.pdb")
            try:
                subprocess.run(
                    ['obabel', out_pdbqt, '-O', raw_pdb],
                    capture_output=True, timeout=30
                )
                if os.path.exists(raw_pdb) and os.path.getsize(raw_pdb) > 0:
                    clean_pdb_lines(raw_pdb, out_pdb)
                    os.remove(raw_pdb)
                    pdb_count += 1
            except Exception as e:
                print(f"  WARNING: PDB conversion failed for {ligand_name}: {e}")

        count += 1
        if count % 50 == 0:
            print(f"  Created {count} complexes...")

    print(f"\n{'=' * 40}")
    print("COMPLEX GENERATION REPORT")
    print(f"{'=' * 40}")
    print(f"Total complexes created: {count}")
    if CONVERT_TO_PDB:
        print(f"Clean PDB files created: {pdb_count}")
    print(f"Output directory:        {COMPLEXES_DIR}")


if __name__ == '__main__':
    main()
