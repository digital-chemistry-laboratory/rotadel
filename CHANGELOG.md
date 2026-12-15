# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- Clearer handling of the approximation of disulfide-bonded cysteines by neutral thiol cysteine
- Database schema: rotamers differing only by their backbone angles (same residue / chi angles / charge / tautomer) share one same side-chain => its geometry optimisation and descriptors calculation is only performed and stored once => reduces runtime and database size
- Specify Zenodo record ID so that each `rotadel` version downloads the Zenodo record version of the database it was released with

### Fixed

- PDB residue names associated with charged histidine (HIP, HIH, HSP) assigned as neutral by the pH or charge arguments given in `query_average`/`query_closest` use the default tautomer "E" instead of matching no rotamer
- `query_average` neighbours given by recognised PDB residue names no longer raise an error
- `query_closest_rmsd` (deprecated) called `get_xyz_from_sql` with wrong arguments
- Rotamers with the same side-chain calculated in different generation batches had slightly different geometries: they now share the geometry and descriptors of the side-chain's first calculation, independently of batch split
- `query_average` renormalises the rotamer probabilities by their sum, so that the rotamers discarded for missing chi angles no longer contribute a descriptor value of 0 to the average
- Backbone probabilities: the 5°x5° NDRD probabilities are summed into the 10°x10° cells of the rotamer library grid, instead of keeping only the entries at 10° intervals and renormalising them
- SASA and P_int calculated with finer Morfeus point densities, reducing their numerical dependence on the molecule orientation
- Centre molecule on its centre of mass to not have dipole depend on molecule's position relative to the coordinate origin

## [0.1.0] - 2026-09-24

### Added

- Initial public release on GitHub
