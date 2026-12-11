<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/digital-chemistry-laboratory/rotadel/main/docs/images/logo_dark_bg.svg">
  <img src="https://raw.githubusercontent.com/digital-chemistry-laboratory/rotadel/main/docs/images/logo_light_bg.svg" alt="RotADeL logo">
</picture>

[![Preprint](https://img.shields.io/badge/ChemRxiv-10.26434%2Fchemrxiv.15009507%2Fv1-blue)](https://doi.org/10.26434/chemrxiv.15009507/v1)
<!-- TODO: once paper is published, replace the badge above with:
[![Paper](https://img.shields.io/badge/paper-<PAPER_DOI>-blue)](https://doi.org/<PAPER_DOI>) -->
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22941630.svg)](https://doi.org/10.5281/zenodo.22941630)
![PyPI - License](https://img.shields.io/pypi/l/rotadel)
[![PyPI](https://img.shields.io/pypi/v/rotadel)](https://pypi.org/project/rotadel/)
![Python requires](https://img.shields.io/badge/dynamic/json?query=info.requires_python&label=python&url=https%3A%2F%2Fpypi.org%2Fpypi%2Frotadel%2Fjson)

### **Rot**amer-dependent **A**mino acid **De**scriptors **L**ibrary

---

`rotadel` is a Python package containing a pre-computed database of stereo-electronic descriptors calculated on amino acid rotamers, the code to generate this database, and query functionalities to return feature vectors for the desired amino acid residues.

# Installation

```shell
$ pip install rotadel
```

## Descriptors database

The pre-computed descriptors database is downloaded automatically from Zenodo and cached locally the first time it is needed: nothing else to do after installation.

### Optional: use your own database folder

In case the automatic download fails (e.g. if the package is installed on a machine without internet access), follow the steps below to manually get the database files:

1. Download both `rotadel.db` and `ndrd_step10.csv` from the [database's Zenodo record](https://doi.org/10.5281/zenodo.22772020) (version matching your `rotadel` version).
2. Place them both into the same empty folder on the machine where `rotadel` is installed.
3. Before using `rotadel`, point it at that folder:
    ```shell
    $ export ROTADEL_DATABASE_DIR=<path_to_that_folder>
    ```

`ROTADEL_DATABASE_DIR` can also be set to use a modified copy of the database instead of the one released with `rotadel`.

To regenerate the database from scratch instead of downloading it, see [Generate the database](#generate-the-database).

## Uninstall

To remove both the `rotadel` package and its automatically downloaded database, run:
```shell
$ python -c "from rotadel.common.config import clear_database_cache; clear_database_cache()"
$ pip uninstall rotadel
```

# Usage

`rotadel` allows to query the pre-computed descriptors for the desired residues, either from a specific structure, or averaged on the whole rotamer ensemble.

The main functionalities are described below. For the full set of options, see the docstrings in [`rotadel/query/query.py`](rotadel/query/query.py). For more detailed explanations, see the associated [preprint](https://doi.org/10.26434/chemrxiv.15009507/v1).
<!-- TODO: once paper is published, replace link to "preprint" by link to "publication"-->

## Query closest rotamer

Query the descriptors of the rotamer with minimum side-chain chi-angle distance to a given residue in a PDB file:

```python
>>> from rotadel.query import query_closest
>>> result = query_closest("structure.pdb", pdb_res_num=42)
>>> result["rotamer_id"]     # ID of the closest matching rotamer in the library
>>> result["chis_distance"]  # its angular distance to the target structure
>>> result["chis"]           # its side-chain dihedral angles
>>> result["descriptors"]    # its descriptors
```

The target residue can either be specified by its residue number (`pdb_res_num`) in the PDB file or by its position in the sequence (`res_position`).

### Batch queries over PDB files

For a dataset of PDB files, `get_descriptors_pdbs` queries descriptors for many residues at once (parallelisable with the `num_workers` argument) and returns a Tuple of DataFrames, with one row per PDB structure, containing:
- first DataFrame: descriptors of closest rotamers for each given residue
- second DataFrame: ID, chi angles, and angular distance for each matching closest rotamer

```python
>>> from rotadel.query import get_descriptors_pdbs
>>> descriptors_df, rotamers_df = get_descriptors_pdbs(
        pdb_files=["a.pdb", "b.pdb"],
        structure_labels=["variant_a", "variant_b"],
        pdb_res_nums=[36, 100, 177],
        output_dir="results",
        num_workers=4,
    )
```

If a directory path is provided with `output_dir`, the DataFrames are also saved in that directory in the CSV files `"queries_closest_descriptors.csv"` and `"queries_matching_rotamers.csv"` respectively.

## Query weighted-average

Query the rotamer-probability-weighted average descriptors for a residue, optionally given its sequence neighbouring residues in the amino acid sequence:

```python
>>> from rotadel.query import query_average
>>> descriptors = query_average("Cys")
>>> descriptors = query_average("Cys", left_neighbour="Glu", right_neighbour="Gly")
```

The residue label can be given by its 1-letter or 3-letters amino acid code.

### Batch queries over sequences

For a dataset of amino acid sequences `get_descriptors_sequences` queries descriptors for many residues at once (parallelisable with the `num_workers` argument) and returns a DataFrame, with one row per sequence, containing the averaged descriptors weighted by the rotamer probability for each given residue. The weighted-average queries in `get_descriptors_sequences` use the rotamer probability taking into account its neighbouring residues.

```python
>>> from rotadel.query import get_descriptors_sequences
>>> get_descriptors_sequences(
        sequences=["...EAVPTPIM...", "...EAVPAPIM..."],
        sequence_labels=["variant_a", "variant_b"],
        res_positions=[36, 100, 177],
        output_dir="results",
        num_workers=4,
    )
```

If a directory path is provided with `output_dir`, the DataFrame is also saved in that directory in the CSV file `"queries_average_descriptors.csv"`.

## Specifying charge, pH, or tautomer

The residue charge (and, for histidine, the tautomer "E" or "D") can be given as argument(s) when calling the query functions. Alternatively, the pH can be provided to infer the charge from it. If neither charge nor pH are given, the protonation state of the amino acid at pH=7.4 is taken.

```python
>>> query_average("Glu", charge=-1)
>>> query_average("Glu", pH=4)
>>> query_average("His", tautomer="D")
```

`query_closest` accepts the same `charge`/`tautomer`/`pH` arguments as `query_average`. The batch functions `get_descriptors_pdbs` and `get_descriptors_sequences` take the plural `charges`/`tautomers` (sequence of one value per target residue) instead (and same `pH` argument).

If the residues are read from PDB files as detailed [above](#batch-queries-over-pdb-files), their state (charge and tautomer) is automatically deduced from the PDB's residue names (see [RES_SPECIES](rotadel/common/constants.py) for a list of all recognised names).

### Disulfide-bonded cysteines

𝚁𝚘𝚝𝙰𝙳𝚎𝙻 does not currently contain explicit disulfide descriptors; instead, disulfide-bonded cysteines are approximated by thiol cysteines (charge 0). They are identified only by the residue name "CYX" in PDB files and provided pH has no effect on "CYX" residues. However, a charge given as argument still overwrites the built-in thiol approximation. For one-letter sequences, disulfide-bonded cysteines cannot be automatically identified but the charge can be given as argument.

```python
>>> query_average("CYX")            # descriptors from thiol cysteine (charge 0)
>>> query_average("CYX", pH=9)      # descriptors from thiol cysteine (charge 0)
>>> query_average("CYX", charge=-1) # descriptors from thiolate cysteine (charge -1)
>>> query_average("C")              # descriptors from thiol cysteine (charge 0)
>>> query_average("C", pH=9)        # descriptors from thiolate cysteine (charge -1)
>>> query_average("C", charge=0)    # descriptors from thiol cysteine (charge 0)
```

## Listing available descriptors

The function `get_descriptors_names()` from [`rotadel/common/sql.py`](rotadel/common/sql.py) returns the list of all properties available in the 𝚁𝚘𝚝𝙰𝙳𝚎𝙻 database. If `only_mol=True` is given to this function, only the names of the molecular properties (excluding the atomic descriptors) are returned.

## Generate the database

The pipeline to generate the 𝚁𝚘𝚝𝙰𝙳𝚎𝙻 descriptors database is described in [`rotadel/generation/README.md`](rotadel/generation/README.md). Rerunning the database generation requires additional dependencies on top of the base installation — see [`environment-dev.yml`](environment-dev.yml).

# How to cite

If you use `rotadel`, please cite the associated publication:

```bibtex
@article{jacot-descombes2026rotadel,
  title   = {Rotamer-Dependent Amino Acid Descriptors as Protein and Peptide Representation for Reactivity and Property Prediction},
  author  = {Jacot-Descombes, Lauriane and Jorner, Kjell},
  journal = {ChemRxiv},
  year    = {2026},
  doi     = {10.26434/chemrxiv.15009507/v1},
  url     = {https://doi.org/10.26434/chemrxiv.15009507/v1}
}
```

See also [`CITATION.cff`](CITATION.cff).

<!-- TODO: Update once paper is published-->

# Data availability

The code and data to reproduce the study of the associated publication can be found on Zenodo: [10.5281/zenodo.22772031](https://doi.org/10.5281/zenodo.22772031).

The exact version of `rotadel` used for the publication (v0.1.0) is also archived on Zenodo: [10.5281/zenodo.22941631](https://doi.org/10.5281/zenodo.22941631).
