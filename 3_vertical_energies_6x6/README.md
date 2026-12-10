# Step 3. Single-point energies of every form at every geometry (6 × 6 per metal)

For each metal, every form (charge and spin) is computed at every CAM-B3LYP structure of step 2 of the same metal.
These energies give the vertical and adiabatic ionization energies and electron affinities, the fundamental gap and
the reorganization energies of Table 3 (paper, eqs 2–6). They also check the optimizations: each form should be
lowest at its own optimized geometry.

To unpack the data, use:

    tar -xf be_c60.tar.bz2

## Layout

    <m>_c60/geom_<geometry form>/<computed form>/

for example `be_c60/geom_BeC60_q0_m1/BeC60_q1_m2/` is the cation doublet of Be@C₆₀ at the geometry of the neutral
singlet. Each folder has `geom.xyz` (the geometry), `sp.inp` and `sp.log` (CP2K input and output); `run.slurm` or
`run1.slurm` is the SLURM script.

## Notes

* Be and Ca: 400 Ry, CP2K 2024.1. **Mg: 1000 Ry** (see `4_convergence_tests`), CP2K 2025.2.
* Mg: `geom_MgC60_q1_m2` is the end structure of the 400 Ry cation-doublet optimization
  (`4_convergence_tests/mg_c60/cation_doublet/MgC60_q1_m2`), not R₀. Table 3 takes the
  Mg cation at R₀, so the cation-doublet energies at R₀ are in `geom_MgC60_q0_m1/MgC60_q1_m2/sp.log`. Four single
  points at `geom_MgC60_q1_m2` (`MgC60_q0_m3`, `MgC60_q1_m4`, `MgC60_q-1_m2`, `MgC60_q-1_m4`) did not finish; they are not
  used in the paper.
* Mg: some single points ran out of memory and were rerun; `sp.log` is always the final run.

All 108 energies are collected by `6_analysis/scripts/make_tables.py` into `6_analysis/data/vertical_6x6.csv`.
