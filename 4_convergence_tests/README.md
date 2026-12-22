# Step 4. Convergence tests

To unpack the data, use:

    tar -xf mg_c60.tar.bz2
    tar -xf be_c60.tar.bz2

## `mg_c60/cutoff_test`: plane-wave cutoff for Mg (paper, Section 2.4; Supporting Information, Table S1)

* `MgC60_q1_m2/v24_<cutoff>`, `v25_<cutoff>`: cation doublet single points at 400, 600 and 800 Ry with CP2K 2024.1
  (`v24`) and 2025.2 (`v25`); both versions give the same energies.
* `egg/`: egg-box test, the same single points with the molecule at the cell center (`_center`) and shifted
  (`_nocenter`). Neutral singlet at R₀; cation doublet at the end structure of the 400 Ry optimization
  (`cation_doublet/MgC60_q1_m2`). Shifting the molecule changes the energy by 0.24 eV (neutral) and 0.14 eV
  (cation) at 400 Ry, but only by 12 meV and 2.5 meV at 1000 Ry. The Mg single points of step 3 therefore use
  1000 Ry. At 1000 Ry, E(q0 S) = −402.645000 and E(q+1 D) = −402.387878 hartree (`_nocenter`).

Each test folder has `geom.xyz`, `sp.inp`, `sp.log` and `run.slurm`.

## `mg_c60/cation_doublet`: optimization attempts of the Mg cation doublet (paper, Table 3; Supporting Information, Section S1)

| folder | what it is |
|---|---|
| `MgC60_q1_m2` | CAM-B3LYP optimization at 400 Ry from the lower PBE structure; converged |
| `MgC60_q1_m2_1000Ry`, `MgC60_q1_m2_1000Ry_cg` | optimizations at 1000 Ry started from R₀ (BFGS and conjugate gradient); converged |
| `MgC60_q1_m2_fromR0`, `_fromR0_cg`, `_fromR0_cg2` | optimizations at 400 Ry started from R₀ (BFGS and conjugate gradient); not converged |
| `MgC60_q1_m2_forcetest` | finite-difference test of the forces at R₀, 1000 Ry |

All runs end at structures higher in energy than R₀ at the same cutoff: by 0.32 eV for the 400 Ry optimization and
by 0.12 eV for the 1000 Ry optimization, which starts at R₀ and moves uphill. In the force test, `fe.inp` computes
the forces at R₀, `disp.py` displaces all atoms by ±0.02 bohr along the force direction (`plus.inp`, `minus.inp`),
and `check.py` compares the numerical derivative of the energy, +0.0047 hartree/bohr, with the analytic one,
−0.0320 hartree/bohr (`result.txt`). The analytic forces of this form are inconsistent with its energy, so it cannot
be optimized and is taken at R₀.

## `be_c60/grid_test`: PBE cutoff for the two Be neutral-singlet minima

Single points of the final structures of the two PBE starts (`_center`, `_md`) at 300 and 600 Ry. The two minima
differ by 0.036 eV at 300 Ry and 0.046 eV at 600 Ry, so their near-degeneracy (paper, Section 3.1) does not come from
the cutoff.
