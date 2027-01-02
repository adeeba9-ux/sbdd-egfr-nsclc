"""Convert a CSV of SMILES to a multi-molecule 2D SDF. No docking or 3D generation."""
import argparse
import csv
import re
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdDepictor


def normalized(text):
    return re.sub(r"[^a-z0-9]", "", text.casefold())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="ligand_smiles.csv")
    parser.add_argument("--output", default="ligands_2d.sdf")
    parser.add_argument("--smiles-column", help="Exact SMILES column name")
    parser.add_argument("--id-column", help="Optional exact identifier column name")
    parser.add_argument("--delimiter", help="Optional comma, semicolon, or tab")
    args = parser.parse_args()
    source, output = Path(args.input), Path(args.output)
    errors = output.with_name(output.stem + "_errors.csv")
    if not source.is_file():
        parser.error(f"Input not found: {source.resolve()}")
    if source.resolve() in {output.resolve(), errors.resolve()}:
        parser.error("Output paths must differ from the input CSV.")
    if args.delimiter and len(args.delimiter) != 1:
        parser.error("--delimiter must be one character.")
    output.parent.mkdir(parents=True, exist_ok=True)

    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        sample = handle.read(8192)
        handle.seek(0)
        delimiter = args.delimiter
        if delimiter is None:
            try:
                delimiter = csv.Sniffer().sniff(sample, delimiters=",;\t").delimiter
            except csv.Error:
                delimiter = ","
        reader = csv.DictReader(handle, delimiter=delimiter)
        headers = reader.fieldnames or []
        if not headers or len(headers) != len(set(headers)):
            parser.error("CSV needs a header row with unique column names.")
        smiles_column = args.smiles_column
        if smiles_column is None:
            matches = [h for h in headers if normalized(h) in
                       {"smiles", "canonicalsmiles", "isomericsmiles"}]
            if len(matches) != 1:
                parser.error(f"Columns: {headers}. Specify --smiles-column.")
            smiles_column = matches[0]
        if smiles_column not in headers:
            parser.error(f"SMILES column not found. Available columns: {headers}")
        id_column = args.id_column
        if id_column is None:
            for candidate in ["moleculechemblid", "compoundid", "chemblid",
                              "id", "name", "moleculename"]:
                id_column = next((h for h in headers
                                  if normalized(h) == candidate), None)
                if id_column is not None:
                    break
        if id_column is not None and id_column not in headers:
            parser.error(f"Identifier column not found: {id_column}")

        saved = rejected = 0
        writer = Chem.SDWriter(str(output))
        if writer is None:
            parser.error(f"Cannot open output: {output}")
        try:
            with errors.open("w", encoding="utf-8", newline="") as error_handle:
                error_writer = csv.writer(error_handle)
                error_writer.writerow(["csv_data_record", "id", "smiles", "error"])
                for record, row in enumerate(reader, 1):
                    identifier = (row.get(id_column) or "").strip() if id_column else ""
                    identifier = identifier or f"ligand_{record}"
                    raw_smiles = row.get(smiles_column) or ""
                    try:
                        if None in row:
                            raise ValueError("Too many CSV fields; check delimiter/quotes.")
                        if not raw_smiles.strip():
                            raise ValueError("Blank SMILES.")
                        mol = Chem.MolFromSmiles(raw_smiles.strip())
                        if mol is None or mol.GetNumAtoms() == 0:
                            raise ValueError("Invalid or empty molecular structure.")
                        rdDepictor.Compute2DCoords(mol)
                        Chem.WedgeMolBonds(mol, mol.GetConformer())
                        mol.SetProp("_Name", identifier)
                        mol.SetProp("Source_ID", identifier)
                        mol.SetProp("Source_CSV_data_record", str(record))
                        mol.SetProp("Original_SMILES", raw_smiles)
                        writer.write(mol)
                        saved += 1
                    except Exception as exc:
                        rejected += 1
                        error_writer.writerow([record, identifier, raw_smiles, str(exc)])
        finally:
            writer.close()
    print(f"Saved {saved} molecule(s) to: {output.resolve()}")
    print(f"Rejected {rejected} record(s). Error log: {errors.resolve()}")
    print("Coordinates are 2D. No 3D, protonation enumeration, or docking performed.")
    return 2 if rejected else (0 if saved else 1)


if __name__ == "__main__":
    raise SystemExit(main())
