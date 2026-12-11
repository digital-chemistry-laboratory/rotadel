import argparse
import json
from pathlib import Path
import sqlite3
import time
from typing import Iterable

import pandas as pd

from rotadel.common.config import ANGLES_JSON_PATH, KEYS_SIDECHAINS_CSV_PATH, SQL_PATH
from rotadel.common.sql import (
    count_rotamers_in_sql,
    count_sidechains_in_sql,
    init_sql_db,
)
from rotadel.common.utils import parse_rotamer_id

SIDECHAIN_TABLES = ("sidechains", "rotamer_xyz", "sidechainH_xyz")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Merge multiple SQLite databases of calculated sidechains into a single one with all rotamers."
    )
    parser.add_argument(
        "db_folder",
        type=Path,
        help="Path to the folder containing the SQLite .db files to merge.",
    )
    parser.add_argument(
        "-o",
        "--output_merged_db_path",
        type=str,
        default=None,
        help="Path for the created merged .db file.",
    )
    parser.add_argument(
        "-k",
        "--keys_sidechains_csv",
        type=Path,
        default=KEYS_SIDECHAINS_CSV_PATH,
        help="CSV file mapping each rotamer ID (in keys order) to the ID of its sidechain.",
    )
    parser.add_argument(
        "-a",
        "--angles_json",
        type=Path,
        default=ANGLES_JSON_PATH,
        help="JSON file with the angles extracted from the Dunbrack library",
    )
    args = parser.parse_args()

    return (
        args.db_folder,
        args.output_merged_db_path,
        args.keys_sidechains_csv,
        args.angles_json,
    )


def main(
    db_folder: Iterable[Path],
    merged_db_path: Path | str | None = None,
    keys_sidechains_csv: Path | str = KEYS_SIDECHAINS_CSV_PATH,
    angles_json: Path | str = ANGLES_JSON_PATH,
) -> None:
    """Merge the SQLite databases of calculated sidechains and add the entries of all rotamers.

    Each rotamer entry refers to its sidechain (that of the first rotamer in keys order with the same residue, chi
    angles, charge and tautomer), whose descriptors and geometries were calculated. Sidechains and rotamer entries are
    inserted in keys order, independently of how the calculations were split into batches.

    Args:
        db_folder: folder containing the SQLite .db files of the calculated sidechains
        merged_db_path: path for the created merged .db file
        keys_sidechains_csv: CSV file with columns rotamer_id and sidechain_id, one row per rotamer in keys order
        angles_json: JSON file with the angles extracted from the Dunbrack library
    """
    start_time = time.perf_counter()

    if merged_db_path is None:
        merged_db_path = SQL_PATH
    merged_db_path = Path(merged_db_path)
    if merged_db_path.exists():
        raise FileExistsError(f"{merged_db_path} already exists.")
    merged_db_path.parent.mkdir(parents=True, exist_ok=True)

    keys = pd.read_csv(keys_sidechains_csv)
    with open(angles_json, "r") as f:
        dunbrack_all_rotamers = json.load(f)

    db_files = sorted(Path(db_folder).glob("*.db"))

    # Create merged db with the correct schema
    init_sql_db(merged_db_path)

    with sqlite3.connect(merged_db_path) as merged_conn:
        # Position of each rotamer in keys order, to insert sidechains in this order whatever the batches
        merged_conn.execute(
            "CREATE TEMP TABLE keys_order (rotamer_id TEXT PRIMARY KEY, position INTEGER)"
        )
        merged_conn.executemany(
            "INSERT INTO keys_order VALUES (?, ?)",
            zip(keys["rotamer_id"], range(len(keys))),
        )
        for table in SIDECHAIN_TABLES:
            merged_conn.execute(
                f"CREATE TEMP TABLE all_{table} AS SELECT * FROM main.{table} WHERE 0"
            )
        merged_conn.commit()

        # Merge all dbs
        for db_file in db_files:
            merged_conn.execute("ATTACH DATABASE ? AS batch", (str(db_file),))
            for table in SIDECHAIN_TABLES:
                # try:
                merged_conn.execute(
                    f"INSERT INTO all_{table} SELECT * FROM batch.{table}"
                )
            merged_conn.commit()
            merged_conn.execute("DETACH DATABASE batch")

        # Each sidechain must have been calculated exactly once
        calculated = [
            row[0]
            for row in merged_conn.execute("SELECT sidechain_id FROM all_sidechains")
        ]
        expected = set(keys["sidechain_id"])
        if len(calculated) != len(set(calculated)) or set(calculated) != expected:
            raise ValueError(
                f"Calculated sidechains do not match the sidechains in {keys_sidechains_csv}: "
                f"{len(set(calculated) - expected)} unexpected, {len(expected - set(calculated))} missing, "
                f"{len(calculated) - len(set(calculated))} duplicated."
            )

        merged_conn.execute("""INSERT INTO sidechains SELECT s.* FROM all_sidechains s
            JOIN keys_order k ON k.rotamer_id = s.sidechain_id ORDER BY k.position""")
        # Geometries in keys order of the rotamer they were calculated for (its ID = sidechain ID)
        for table, id_column in (
            ("rotamer_xyz", "rotamer_id"),
            ("sidechainH_xyz", "sidechain_id"),
        ):
            merged_conn.execute(
                f"""INSERT INTO {table} SELECT x.* FROM all_{table} x
                JOIN keys_order k ON k.rotamer_id = x.{id_column} ORDER BY k.position, x.atom_idx"""
            )

        # Entries of all rotamers in keys order, referring to their sidechain
        rotamer_rows = []
        for rotamer_id, sidechain_id in zip(keys["rotamer_id"], keys["sidechain_id"]):
            rotamer_id_dunbrack, charge, tautomer = parse_rotamer_id(rotamer_id)
            dunbrack_data = dunbrack_all_rotamers[rotamer_id_dunbrack]
            rotamer_rows.append(
                (
                    rotamer_id,
                    dunbrack_data["res"],
                    dunbrack_data["letter"],
                    dunbrack_data["phi"],
                    dunbrack_data["psi"],
                    dunbrack_data["chi1"],
                    dunbrack_data.get("chi2"),
                    dunbrack_data.get("chi3"),
                    dunbrack_data.get("chi4"),
                    dunbrack_data["prob"],
                    charge,
                    tautomer,
                    sidechain_id,
                )
            )
        merged_conn.executemany(
            """INSERT INTO rotamers_data (rotamer_id, res, letter, phi, psi,
            chi1, chi2, chi3, chi4, prob, charge, tautomer, sidechain_id)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            rotamer_rows,
        )
        merged_conn.commit()
    print(f"Merged database written to: {merged_db_path}")

    # Print execution time and count in merged db
    elapsed_seconds = time.perf_counter() - start_time
    elapsed_minutes, remaining_seconds = divmod(elapsed_seconds, 60)
    print("Executed in: " f"{int(elapsed_minutes)} min {remaining_seconds:05.2f} sec")
    rotamer_count = count_rotamers_in_sql(merged_db_path)
    print(f"Number of rotamers in merged database: {rotamer_count}")
    sidechain_count = count_sidechains_in_sql(merged_db_path)
    print(f"Number of sidechains in merged database: {sidechain_count}")


if __name__ == "__main__":
    db_folder, merged_db_path, keys_sidechains_csv, angles_json = parse_args()
    main(db_folder, merged_db_path, keys_sidechains_csv, angles_json)
