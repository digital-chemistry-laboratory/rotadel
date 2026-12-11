import os
from pathlib import Path
import shutil

import pooch
import requests

ROOT_DIR = Path(__file__).resolve().parent.parent.parent
ANGLES_JSON_PATH = ROOT_DIR / "data" / "angles_combined.json"
KEYS_SIDECHAINS_CSV_PATH = ROOT_DIR / "data" / "keys_species_sidechains.csv"

# Config for xtb parallelisation
OMP_NUM_THREADS: int = 1
OMP_STACKSIZE: str = "1G"
OMP_MAX_ACTIVE_LEVELS: int = 1

# --- RotADeL database ---
# Two files are needed for RotADeL descriptors query:
# - the SQLite descriptors database (rotadel.db)
# - the NDRD file with backbone probabilities (ndrd_step10.csv)

# Get path to database directory with following priority:
# 1. Use ROTADEL_DATABASE_DIR environment variable if was set by user
if "ROTADEL_DATABASE_DIR" in os.environ:
    DATABASE_DIR = Path(os.environ["ROTADEL_DATABASE_DIR"])
# 2. Use database/ subfolder in the git repo if running from a clone
elif (ROOT_DIR / "pyproject.toml").exists():
    DATABASE_DIR = ROOT_DIR / "database"
# 3. Use user cache folder if `rotadel` installed via pip (pooch downloads database files there on first use, see below)
else:
    DATABASE_DIR = Path(pooch.os_cache("rotadel"))

# RotADeL database files are stored on Zenodo, and downloaded automatically if not already present in DATABASE_DIR.
# Whenever a new database version is published on Zenodo, and before releasing the rotadel version that uses it,
# update _ZENODO_RECORD_ID below to the new record ID (end of URL: https://zenodo.org/records/<record ID>)
_ZENODO_RECORD_ID = "TODO"
# File to store the Zenodo record ID of database downloaded in cache folder, so that version can be checked in future
_RECORD_ID_PATH = DATABASE_DIR / "zenodo_record_id.txt"

SQL_NAME = "rotadel.db"
NDRD_NAME = "ndrd_step10.csv"
SQL_PATH = DATABASE_DIR / SQL_NAME
NDRD_PATH = DATABASE_DIR / NDRD_NAME


def fetch_database() -> None:
    """If database files are missing or are from older version, download them from Zenodo."""
    # Already existing files are replaced only if are in the cache folder and from a different Zenodo record version
    in_cache = DATABASE_DIR == Path(pooch.os_cache("rotadel"))
    if SQL_PATH.exists() and NDRD_PATH.exists():
        if not in_cache or (
            _RECORD_ID_PATH.exists()
            and _RECORD_ID_PATH.read_text().strip() == _ZENODO_RECORD_ID
        ):
            return
    record_url = f"https://zenodo.org/records/{_ZENODO_RECORD_ID}"
    print("\nFetching the database from Zenodo (first use or new database version)...")
    try:
        # Checksums of the files of this record version, to check the downloaded files against
        metadata = requests.get(
            f"https://zenodo.org/api/records/{_ZENODO_RECORD_ID}", timeout=10
        ).json()
        fetcher = pooch.create(
            path=DATABASE_DIR,
            base_url=f"{record_url}/files",
            registry={f["key"]: f["checksum"] for f in metadata["files"]},
        )
        # pooch downloads the files if missing, or replaces them if their checksum differs (other database version)
        fetcher.fetch(SQL_NAME, progressbar=True)
        fetcher.fetch(NDRD_NAME, progressbar=True)
    except Exception as e:
        raise RuntimeError(
            f"Failed to fetch the database from Zenodo ({record_url}): {e}.\n"
            "See https://github.com/digital-chemistry-laboratory/rotadel#installation "
            "for how to download the database manually."
        ) from e
    if in_cache:
        # Store the Zenodo record ID of the downloaded database to the cache folder so version can be checked
        _RECORD_ID_PATH.write_text(_ZENODO_RECORD_ID)
    print(f"Downloaded successfully to {DATABASE_DIR}")


def get_sql_path() -> Path:
    """Path to the SQL database file, fetching database from Zenodo on first use if not already present."""
    fetch_database()
    return SQL_PATH


def get_ndrd_path() -> Path:
    """Path to the NDRD csv file, fetching database from Zenodo on first use if not already present."""
    fetch_database()
    return NDRD_PATH


def clear_database_cache() -> None:
    """Delete rotadel's database cache folder."""
    cache_dir = Path(pooch.os_cache("rotadel"))
    if DATABASE_DIR != cache_dir:
        print(
            f"{DATABASE_DIR} is not rotadel's auto-managed cache folder, leaving it untouched."
        )
        return
    if cache_dir.exists():
        try:
            shutil.rmtree(cache_dir)
        except OSError:
            print(
                f"Could not fully remove {cache_dir}. Likely still used by another running process, "
                "e.g. a Jupyter kernel - try closing/restarting it, then run clear_database_cache() again."
            )
            return
        print(f"Removed {cache_dir}")


# ------
