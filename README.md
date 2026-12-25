# NanoDynamics-2 (ND2)

**A multielement molecular mechanics force field for LAMMPS, building on NanoDynamics-1.**

NanoDynamics-2 is an independent development project based on the original **NanoDynamics-1 (ND1)** force field and internal molecular simulator of **NanoEngineer-1 (NE1)**, developed by Nanorex, Inc. Our initial objective is to faithfully reproduce ND1's force-field behavior in LAMMPS before making improvements or extending its parameter coverage.

ND2 is intended for atomically precise mechanical components and assemblies, diamond and other covalent materials, and quasi-static simulations such as Minimizations Along Path Simulations (MAPS). Explicit bonding topology makes it a promising alternative to reactive C/H potentials such as AIREBO when chemical reactions are not required. Improved performance is a hypothesis to be benchmarked, not an established result.

**Project status:** documentation and reference data sources only; the LAMMPS implementation and validation are planned, not yet complete.

## Origins and source code

- Original repository: [kanzure/nanoengineer](https://github.com/kanzure/nanoengineer)
- Working NE1 fork: [mooreth/nanoengineer](https://github.com/mooreth/nanoengineer)
- Reference revision: [874e4c9](https://github.com/mooreth/nanoengineer/commit/874e4c9f8a9190f093625b267f9767e19f82e6c4) (July 4, 2014)
- Source directory: [sim/src](https://github.com/mooreth/nanoengineer/tree/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src)

## Carbon–carbon single-bond potential

![ND1 C–C bond potential: Morse compression, Lippincott extension](cc-bond-potential.svg)

ND1 uses a piecewise analytical potential: Morse under compression and Lippincott under extension. The minimum is at the equilibrium bond length of 1.5488 Å and the asymptotic dissociation energy is 0.7578 aJ. These values are taken from ND1's original parameter database, not newly fitted by ND2.

With bond length r and equilibrium length r₀ in Å, stiffness Kₛ in N/m, and Dₑ in aJ, define k = 0.01 Kₛ (aJ/Å²) and β = √(k/(2Dₑ)) (Å⁻¹).

- **Compression (r < r₀):** E = Dₑ[1 − exp(−β(r − r₀))]²
- **Extension (r ≥ r₀):** E = Dₑ[1 − exp(−k r₀(r − r₀)²/(2Dₑr))]

The plotted curve is the analytical potential at the tabulated values. The original simulator uses cubic interpolation and extends the potential with a cubic polynomial in certain minimization conditions; exact behavioral equivalence requires reproducing and testing those details.

## Force-field parameters

### Bond stretching

The original [stretch.parms](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/stretch.parms) contains **84 active parameter entries**. Selected examples relevant to molecular mechanical engineering are listed below.

| Bond | Kₛ (N/m) | R₀ (Å) | Dₑ (aJ) |
|---|---:|---:|---:|
| C–C | 437.82 | 1.5488 | 0.7578 |
| C–H | 540.39 | 1.0875 | 0.8397 |
| C=C | 988.51 | 1.3344 | 1.2708 |
| C≡C | 1730.61 | 1.2085 | 1.8689 |
| C–Si | 272.66 | 1.8880 | 0.6522 |
| Si–Si | 165.22 | 2.3609 | 0.5095 |
| Si–H | 290.41 | 1.4873 | 0.6601 |
| C–B | 374.86 | 1.5709 | 0.7836 |
| C–N | 497.22 | 1.5036 | 0.6519 |
| C–O | 538.53 | 1.4570 | 0.6953 |
| Si–N | 359.22 | 1.7806 | 0.6579 |
| Si–O | 434.29 | 1.6951 | 0.7898 |
| H–H | 599.55 | 0.7432 | 0.7763 |

### Bond angle bending

The original [bending.parms](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/bending.parms) contains **1,720 active parameter entries**. Angle bending uses E = ½ Kθ(θ − θ₀)², with θ in radians and Kθ in aJ/rad².

| Angle (central atom sp³) | θ₀ (rad) | Kθ (aJ/rad²) |
|---|---:|---:|
| C–C–C | 1.9710141223 | 1.133302050816 |
| C–C–H | 1.9401169758 | 0.802391737383 |
| H–C–H | 1.9111430651 | 0.660042365894 |

### Other interactions

| Interaction | ND1 model | Original implementation |
|---|---|---|
| Bond stretching | Lippincott–Morse; optional quadratic | [interpolate.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/interpolate.c#L167-L189) |
| Angle bending | Harmonic | [potential.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/potential.c) |
| Torsion | Cosine | [potential.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/potential.c) |
| Out-of-plane | Distance-based harmonic term | [potential.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/potential.c) |
| Van der Waals | Modified Buckingham with switching / cutoff | [interpolate.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/interpolate.c) |
| Electrostatics | Coulomb with cutoff handling | [interpolate.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/interpolate.c) |
| Atomic properties and parameter lookup | Element tables, overrides and fallbacks | [newtables.c](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/sim/src/newtables.c) |

The complete upstream parameter files linked above are the reference authority. ND1 also generates approximate parameters for missing combinations and supports overrides; broad element coverage is not proof of validated accuracy for every material. ND2 should retain provenance and parameter quality flags, explicitly report missing or guessed values, and qualify each material before production use.

## Development plan

1. Extract original parameters and document their provenance, units and quality.
2. Implement tabulated bond potentials in LAMMPS and validate energies and forces against ND1.
3. Implement angle, nonbonded, torsion and out-of-plane interactions as applicable; preserve bonded-neighbor exclusions and cutoff behavior.
4. Compare equilibrium geometry and deformation of diamond slabs against NE1 and AIREBO.
5. Benchmark computational performance and validate MAPS rack-and-pinion simulations.
6. Extend validated material coverage beyond C/H, beginning with silicon and silicon carbide.

The initial implementation will use standard LAMMPS styles where possible: [bond_style table](https://docs.lammps.org/bond_table.html), [angle_style harmonic](https://docs.lammps.org/angle_harmonic.html), [pair_style table](https://docs.lammps.org/pair_table.html) and [special_bonds](https://docs.lammps.org/special_bonds.html). Fixed topology is appropriate for many mechanical studies but is not a substitute for reactive chemistry or fracture validation.

## Attribution and licensing

The original ND1 parameters and simulator were developed by Nanorex, Inc. and are part of NanoEngineer-1. The upstream [LICENSE](https://github.com/mooreth/nanoengineer/blob/874e4c9f8a9190f093625b267f9767e19f82e6c4/cad/src/LICENSE) states that NE1 source files are distributed under the GNU General Public License, version 2 or later. Original copyright notices and applicable license terms must be preserved in any copied or derived source code. The figure and documentation here are new illustrations and descriptions of the upstream model; ND2 is a separate development effort, not an official Nanorex release.
