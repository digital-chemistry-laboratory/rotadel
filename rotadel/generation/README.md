# Generating the 𝚁𝚘𝚝𝙰𝙳𝚎𝙻 database

This describes how to rerun the pipeline to regenerate `rotadel.db` from scratch.

The generation pipeline reads/writes the database files at `rotadel.common.config.DATABASE_DIR` (see [config.py](../common/config.py) for details). A custom directory can be set with the `ROTADEL_DATABASE_DIR` environment variable (`export ROTADEL_DATABASE_DIR=<path_to_custom_dir>`) if needed.

## 1. Obtain the Dunbrack libraries

Two libraries from the Dunbrack lab are required and must obtained on [their website](https://dunbrack.fccc.edu/lab/).

### Backbone-dependent rotamer library

- Source: <http://dunbrack.fccc.edu/bbdep2010>
- Place the rotamer library file in the `rotadel` parent repository:
```shell
$ mkdir -p data/Dunbrack_libraries/rotamer
$ cp <the obtained file> data/Dunbrack_libraries/rotamer/ALL_rotamers.lib
```

### Neighbor-dependent Ramachandran distributions (NDRD)

- Source: <http://dunbrack.fccc.edu/ndrd>
- Place the `TCBIG` distribution file in the `rotadel` parent repository:
```shell
$ mkdir -p data/Dunbrack_libraries/ndrd
$ cp <the obtained TCBIG file> data/Dunbrack_libraries/ndrd/NDRD_TCBIG.txt
```

## 2. Regenerate the intermediate data files

Each step below depends on the output(s) of the previous ones and must be performed in order. Each path is given from the `rotadel` parent repository.

1. Extract angles and probabilities from Dunbrack rotamer library and generate ID for each rotamer:
  ```shell
  $ python rotadel/generation/dunbrack_to_json.py
  ```
   Reads `data/Dunbrack_libraries/rotamer/ALL_rotamers.lib` → writes `data/angles_Dunbrack.json`.

2. Get probability from NDRD library needed for `query_average`:
  ```shell
  $ python rotadel/generation/ndrd_to_csv.py
  ```
  Reads `data/Dunbrack_libraries/ndrd/NDRD_TCBIG.txt` → writes `ndrd_step10.csv` to `rotadel.common.config.DATABASE_DIR`.

3. Create the rotamer IDs containing the charge and tautomer information:
  ```shell
  $ python rotadel/generation/ids_species.py
  ```
  Reads `data/angles_Dunbrack.json` → writes `data/keys_species_initial.csv`.

4. Add alanine/glycine entries (no side-chain dihedral angles and therefore absent from the Dunbrack rotamer
   library):
  ```shell
  $ python rotadel/generation/add_single_AAs.py
  ```
  Reads `data/angles_Dunbrack.json` → writes `data/angles_single_AAs.json` and `data/angles_combined.json`.

5. Curate the rotamer data and prepare batches to submit the descriptor calculation jobs:
   - Run [`rotadel/generation/prepare_keys.ipynb`](prepare_keys.ipynb) top to bottom.
   
   Reads `data/angles_Dunbrack.json`, `data/keys_species_initial.csv` and `data/angles_combined.json` → writes:
   - `data/keys_species_cleaned.csv`: IDs of all rotamers kept in the library
   - `data/keys_species_sidechains.csv`: ID of each rotamer and of its side-chain. Rotamers that differ only by their backbone angles (phi, psi) but have the same residue / chi angles / charge / tautomer share the same
   side-chain: geometry optimisation and descriptors calculation is performed only for the first of them (in keys order), its ID is the side-chain ID, and all rotamers with same side-chain refer to it.
   - `data/keys_sidechains.csv`: IDs of the side-chains to calculate, split in the last cell into `data/batches_keys_sidechains/batch_*`.

## 3. Run the per-side-chain descriptor calculation

Submit the batches produced above as SLURM jobs from `jobs/`:

- `sbatch jobs/submit_batches.sh` submits one `jobs/submit_series.sh` job per batch file. Each one runs
  `rotadel.generation.main_one_rotamer` on every side-chain ID in its batch, using
  `data/angles_combined.json` as `--angles_json`, and writes one `.db` file per
  batch under `data/batches_sql_output/`.

## 4. Merge into the final database

```shell
$ python rotadel/generation/merge_sql.py data/batches_sql_output
```

Merges the calculated side-chains of all batches and adds the entries of all rotamers (with their backbone angles and probabilities from `data/angles_combined.json`), each referring to its side-chain given in `data/keys_species_sidechains.csv`. Side-chains and rotamers are stored in keys order, independently of the batches.
