# Nanodynamics2 — diamond chunk validation 01

A reproducible first LAMMPS test of the NanoDynamics-1 (ND1) / NanoEngineer-1 force field in metal units, using the user's SAMSON-exported hydrogen-terminated diamond chunk. ND1-derived parameter files and interpolation method retain their GPL-2.0-or-later provenance; see parameters/LICENSE. The original user-provided SAMSON geometry is included as the validation specimen, as requested by the repository owner.

## Run

Requires LAMMPS with the MOLECULE package and tabulated bond/pair styles. For the comparison, additionally requires MANYBODY and a CH.airebo potential from your LAMMPS installation. Executed here with LAMMPS 22 Jul 2025 – Update 4, 1 MPI rank, 1 OpenMP thread; no GPU. From the extracted directory:

```bash
export OMP_NUM_THREADS=1
lmp -in in.nd2 -log log.nd2
lmp -in in.airebo -var potential /path/to/CH.airebo -log log.airebo
lmp -in in.bench_nd2 -log log.bench_nd2
lmp -in in.bench_airebo -var potential /path/to/CH.airebo -log log.bench_airebo
python analyze_case.py
```

Substitute your simulation executable if not named lmp. For review alone, no Python or LAMMPS is needed; results.json and the logs record completed runs. To regenerate inputs and tables, install Python with NumPy and SciPy and run `python prepare_case.py` before simulations. AIREBO potential not bundled; SHA256 of the installed file used: 5204da703cce106d3290221d016faa773608c61dd541a4e9efe22f892b0e4bcd.

## Inputs and modeling choices

- 494 atoms: 312 C, 182 H; 715 bonds (533 C-C, 182 C-H); 1,872 angles; 4,797 dihedrals; 1,248 impropers. Every C has four bonds and every H one bond; all angles implied by connectivity are present once.
- Original file diamond_chunk_SAMSON.lmp SHA256 787063b219ed70df636b6094f5059b262804cc83f24dafbdba40e555a9a2be94. For ND2 only box bounds changed; added 15 Å padding around each actual coordinate extent, nonperiodic. The AIREBO atomic-only copy retains identical IDs, coordinates, element types and masses, without topology exclusions.
- ND2 uses fixed bond topology, not reactive dynamics. All-sp3 carbon single bonds: ND1 bond interpolation and switched Buckingham vdW modeled with 24,001-point spline tables; harmonic angle coefficients converted to LAMMPS metal units. ND1 excludes 1–2 and 1–3 vdW pairs, includes 1–4 and more distant pairs at full strength. No active torsion/out-of-plane interactions for this all-sp3 system, so retained SAMSON dihedral/improper records use zero styles. No charges.
- The bond/pair tables replicate ND1's 150-interval cubic Hermite interpolation on the native table domain. No out-of-domain continuation was implemented, so this is a **near-equilibrium test**, not a general stretch/fracture or extreme-compression model. Per-pair cutoff: CC 6.596 Å, CH 5.848 Å, HH 5.1 Å.
- Both models minimize using conjugate gradient, dmax 0.05 Å, energy tolerance zero, force two-norm tolerance 1e-6 eV/Å, maximum 5,000 iterations and 25,000 evaluations. AIREBO uses pair_style airebo 3.0 1 0, the same setting as the user's MAPS runs (LJ on, torsions off).
- Benchmark: fixed initial coordinates, 100-step warmup, three 1,000-step timed runs, no time integrator. Median loop time reported; this is not an MD trajectory or scaling test.
- Native references: ND1 source from kanzure/nanoengineer revision 874e4c9; converted parameter repository https://github.com/mooreth/nanodynamics2 . The Python reference evaluator compares ND1 interpolation equations and their gradients at all interactions to LAMMPS forces, not to a compiled NE1 executable.

## Results

| Metric | ND2 | AIREBO |
|---|---:|---:|
| Initial PE (eV) | 39.813314 | -2791.921272 |
| Final PE (eV) | 39.644408 | -2795.590297 |
| PE change (eV) | -0.168906 | -3.669025 |
| Final global force two-norm (eV/Å) | 9.5561e-7 | 9.7356e-7 |
| Final max force component (eV/Å) | 9.1669e-8 | 1.1261e-7 |
| CG iterations | 151 | 142 |
| Force evaluations | 302 | 284 |
| Minimization loop time (s) | 0.392255 | 3.07371 |
| Median time per 1000 force evaluations (s) | 1.02058 | 8.30787 |
| Mean C-C bond length (Å) | 1.566696 | 1.546659 |
| Mean C-H bond length (Å) | 1.088922 | 1.087815 |
| RMSD from initial geometry (Å) | 0.005334 | 0.098240 |

Force-evaluation speedup = 8.14x; minimization loop speedup = 7.84x. Both reached requested force tolerance. Absolute potential energies between different force fields have different reference zeros and are not comparable directly. RMSD uses optimal rigid alignment; ND2/AIREBO relaxed geometries differ by 0.09909 Å RMSD. Closer to input does not imply greater accuracy.

The direct ND1-equation reference matched initial LAMMPS ND2 energy to 7.32e-13 eV and maximum force-component difference 4.01e-8 eV/Å; at the relaxed geometry, 6.75e-13 eV and 3.34e-9 eV/Å. This checks implementation consistency at these configurations, not general force-field accuracy. LAMMPS warned about one bond table value and two per pair table near its derivative-consistency check; the warnings are retained in the logs. Initial linear-table minimization stalled at force two-norm 0.00147 eV/Å; switching both styles to spline solved the issue. The earlier log is included separately. No-time-integration warnings are intentional for static force calculations.

## Files

- `diamond_chunk_SAMSON.lmp`: unmodified user input.
- `diamond_nd2.data`, `diamond_airebo.data`: simulation inputs.
- `nd2_bond.table`, `nd2_pair.table`, `model.nd2`, `model.airebo`: coefficients and model definitions.
- `in.nd2`, `in.airebo`, `in.bench_*`: minimization and benchmark decks.
- `*_initial.dump`, `*_relaxed.dump`, `*_relaxed.data`: captured coordinates/forces and minimized data.
- `parameters/`: converted ND2 parameter sets (all source elements/types, not all used in this test).
- `prepare_case.py`, `analyze_case.py`: reproducibility and reference checks.
- `log.*`, `results.json`: actual runs and measured metrics.

Next qualification: bulk diamond lattice constant, elastic constants, strain energy and force-versus-displacement, surface energies and larger atom counts; compare against direct NE1/ND1 and independent models/measurements. Add generalized topology handling and arbitrary element coverage before production MAPS use.
