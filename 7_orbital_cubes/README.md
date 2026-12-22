# Step 7. Molecular orbitals of the neutral singlets

Cube files of the CAM-B3LYP orbitals HOMO−5 to LUMO+2 of Be@C₆₀, Mg@C₆₀ and Ca@C₆₀ in the neutral singlet, behind
Figure S5 of the Supporting Information (orbital labels in Section 3.3 of the paper).

To unpack the data, use:

    tar -xf be_c60.tar.bz2

## Files in each form folder (`BeC60_q0_m1`, `MgC60_q0_m1`, `CaC60_q0_m1`)

| file | content |
|---|---|
| `mo.inp` | single point at the CAM-B3LYP structure of step 2 that restarts from the converged ground-state wavefunction (`SCF_GUESS RESTART`) and writes the orbitals with `MO_CUBES` (`NHOMO 6`, `NLUMO 3`, `STRIDE 3`) |
| `mo.log` | its output; the orbital energies of the figure labels are read from the last "Eigenvalues of the occupied subspace" and "Lowest Eigenvalues of the unoccupied subspace" blocks |
| `mo-WFN_<index>_1-1_0.cube` | one cube file per orbital (every third grid point, about 0.24 Å spacing); index 1 is the lowest orbital |

The settings are those of step 2 (CAM-B3LYP with ADMM, 400 Ry, 24 Å cell, CP2K 2025.2).
HOMO: orbital 122 (Be), 125 (Mg, Ca).

`6_analysis/scripts/make_paper_figures.py --only FigureS5` draws the figure from these files.
