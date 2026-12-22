# Step 5. Ground state and TD-DFT excited states

For each of the 18 forms, at its CAM-B3LYP structure of step 2, a ground-state calculation is followed by a TD-DFT
calculation of 100 excited states (Tamm–Dancoff approximation, CAM-B3LYP with ADMM, 400 Ry, CP2K 2025.2), with the
natural transition orbital (NTO) analysis and the projected densities of states. 18 × 100 = 1800 states in total.
These outputs are behind Figures 7 and 8, Figures S6 and S8 (orbital energies and projected densities of states),
and the KS gap and lowest excitation of Table 3.

To unpack the data, use:

    tar -xf be_c60.tar.bz2

## Files in each form folder

| file | content |
|---|---|
| `geom.xyz` | the CAM-B3LYP structure of step 2 (for the Mg cation doublet: `R0.xyz`, the neutral-singlet structure) |
| `gs.inp`, `gs.log` | ground-state calculation; writes the wavefunction that the TD-DFT run starts from |
| `td.inp`, `td.log` | TD-DFT: excitation energies, oscillator strengths, excitation analysis (amplitudes X_ia) and NTO eigenvalues of the 100 states |
| `td-k<kind>-1.pdos` (closed shell), `td-ALPHA_k<kind>-1.pdos`, `td-BETA_k<kind>-1.pdos` (open shell) | projected density of states on each atomic kind (k1, k2: metal or carbon, see the file header); used for the hole and electron fractions on the metal |
| `run.slurm` | SLURM script (runs `gs.inp`, then `td.inp`) |

Be neutral singlet (`BeC60_q0_m1`) also has `td_nto.inp`/`td_nto.log` (a short restart of the TD-DFT run that writes
the NTO cube files; cube files are not included), `make_nto_run.sh`, `run_nto.slurm` and `nto_png.py` to draw the NTOs.

## Files in each metal folder

| file | content |
|---|---|
| `template/` or `make_step2_forms.sh` | template inputs and the script that makes a folder per form from the step-2 structures |
| `make_nto_run.sh`, `nto_png_cell.py` | NTO cube-file run and pictures (Be) |

`6_analysis/scripts/excited_states.py` reads these outputs and writes one CSV per form with the energy, oscillator
strength, largest NTO eigenvalue and the hole and electron fractions on the metal of each state.
