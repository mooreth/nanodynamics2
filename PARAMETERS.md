# NanoDynamics-2 base parameter set (metal units)

Converted from NanoDynamics-1 in NanoEngineer-1, Nanorex, Inc.
Reference upstream revision: [874e4c9](https://github.com/mooreth/nanoengineer/tree/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src).
Original parameter data copyright 2006 Nanorex, Inc.; conversion and derived data provided under GPL-2.0-or-later (see LICENSE).

**Scope:** base, built-in ND1 force-field parameters. No system or user sim-params.txt overlay was available in the reference files inspected; the optional AMBER and PAM/DNA pathways are not included. No new parameters are fitted. Missing bonded combinations are not silently guessed. These CSV/JSON files are a machine-readable parameter database, not yet LAMMPS input files. Generate simulation-specific LAMMPS types, coefficients, tables and topology in the next implementation stage.

## Files

| File | Entries | Description |
|---|---:|---|
| bonds.csv | 84 | Source parameters at full precision, ND1 generator-rounded runtime parameters, and both converted sets. |
| angles.csv | 1,720 | Center hybridization, both bond orders, original angular coefficients and LAMMPS harmonic coefficients. |
| elements.csv | 43 | 40 physical elements, one X singlet, two abstract type categories. Masses, radii, energy parameters, charges. |
| vdw_pairs.csv | 861 | 820 physical element pairs plus 41 pairs involving X; includes mixed R/epsilon, cutoff distances and Buckingham coefficients. |
| constants.json | — | Torsion, out-of-plane, Coulomb, conversion factors, fallback dissociation energies and interpolation settings. |
| stretch.parms | 84 | Original preserved parameter file. |
| bending.parms | 1,720 | Original preserved parameter file. |
| static.json | — | Extracted original element and hard-coded constants with source lines and SHA-256 hashes. |

CSV numeric fields use units in the headers. Source labels and source line numbers are retained. Canonical bonded identifiers match the ND1 generator: bond orders 1, 2, 3, a (aromatic), g (graphitic). Angle keys include center hybridization and both bond orders. No duplicate canonical source keys were found. Explicit source quality flags are retained (ND1 defaults to 9; the graphite bond is 7). A quality flag is not independent validation.

## Conversion conventions

- ND2 uses LAMMPS metal: eV, Å, ps, eV/Å, g/mol, e, K, bar. The exact SI elementary charge is used to convert energies.
- Bond stiffness: 1 N/m = 0.0624150907446076 eV/Å². Energy: 1 aJ = 6.24150907446076 eV. 1 pm = 0.01 Å.
- For faithful ND1 reproduction use **runtime_** columns in bonds.csv. ND1 stretch.py rounds Ks to 2 decimal places, R0 in pm to 2 decimals, De to 4 decimals, and beta (Å⁻¹) to 4 decimals. The generator also computes and rounds the inflection radius used by minimization. The source_ conversion columns retain the original unrounded values for provenance and later evaluation.
- Bond stretch energy: compression Morse E = De[1-exp(-beta*(r-R0))]²; extension Lippincott E = De[1-exp(-Ks*R0*(r-R0)²/(2*De*r))]. Here Ks, R0, De, beta use metal units. For a quadratic mode E = 0.5 Ks (r-R0)².
- Angle E = 0.5 Ktheta (theta-theta0)². The LAMMPS harmonic style absorbs the half, so use lammps_harmonic_K_eV_per_rad2 and theta0_deg with angle_coeff when the equilibrium angle is supported. Eight entries are above 180° only by numerical roundoff; two are materially above 180° (lines 413 and 1086). No source values were clamped. Review all flagged values before exporting LAMMPS coefficients.
- ND1 mixes vdW radii by **sum**, and vdW epsilon by **arithmetic mean**, not geometric mean. Negative input epsilon in ND1 is a sentinel for a Z-based calculated value, not negative energy. Pair coefficients A, rho, C describe the unswitched Buckingham expression A exp(-r/rho)-C/r^6; ND1 multiplies it by a smooth cutoff function. Standard unswitched LAMMPS Buckingham is not equivalent. ND1's default cutoff factor is 1.7, and interpolation begins at 0.4 R. Pair rows include construction singlets only for traceability, not recommended physical atoms. Preserve original exclusion behavior at implementation.
- Masses are direct legacy values; no corrections to suspicious repeated masses or zero radii are made. All built-in charges are zero. Charged variants or overlays need additional data and cutoff validation; the source's signed electrostatic cutoff and absolute neighbor-search cutoff differ.
- Torsion: E=A(1-cos(2 theta)); ND1's carbon-based amplitudes apply per generated torsion about double/aromatic/graphitic bonds, not per central bond. Cumulene coefficient is recorded but the ND1 potential/gradient dispatch does not evaluate it.
- Out-of-plane: E=0.5 A d² where d is a signed distance in Å. This is not an angular improper. Source uses an apparent factor-of-1000 inconsistent gradient prefactor (potential.c:858), so the coefficient here is converted from the energy equation; validate ND1 energies and forces separately before choosing a compatibility behavior.
- ND1 interpolation, minimization-specific polynomial extension, exclusions, missing-parameter rules, periodic boundaries, and LAMMPS performance are outside this data-conversion qualification.

## Reproduce and validate

Run from the repository root (Python 3, standard library only):

    python convert_nd1.py
    python validate_parameters.py

To re-extract static constants from a checkout of the pinned upstream source, pass
`--extract-from /path/to/nanoengineer/sim/src` to the converter. This recreates static.json and checks the input .parms hashes. The converter does not require a live network connection.

See validation.txt for the conversion test results. All 84 generated bond coefficients and 1,720 generated angle coefficients were independently compared with the original ND1 generators (Python 2 syntax translated for execution under Python 3). This verifies the source-to-coefficient conversion, not simulation equivalence. Neither ND1 nor LAMMPS has been executed on a molecular system at this stage.

Sources: [stretch.py](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/stretch.py), [bend.py](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/bend.py), [newtables.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/newtables.c), [part.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/part.c), [potential.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/potential.c), [interpolate.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/interpolate.c), [globals.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/globals.c).
