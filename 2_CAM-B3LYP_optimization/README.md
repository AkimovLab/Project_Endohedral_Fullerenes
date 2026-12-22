# Step 2. CAM-B3LYP geometry optimization

Each form is reoptimized with CAM-B3LYP, starting from the lower-energy PBE structure of step 1. The final
structures are the structures of the paper (Figure 2, Table 2) and are used in steps 3 and 5.

To unpack the data, use:

    tar -xf be_c60.tar.bz2

## Files in each form folder

| file | content |
|---|---|
| `start.xyz` | starting geometry (last frame of the lower PBE run) |
| `opt.inp`, `opt.log` | CP2K input and output (final run) |
| `<form>-pos-1.xyz` | optimization trajectory; the last frame is the optimized structure |

`run.slurm` in each metal folder is the SLURM script. Restart and Hessian files are not included, so an input
that restarts from them (`EXT_RESTART`) needs them to be made again.

## Notes

* **Mg cation doublet (`MgC60_q1_m2`) has no folder here.** Its optimization could not be completed because its
  analytic forces are inconsistent with its energy (paper, Table 3; Supporting Information, Section S1). The form is taken at the neutral-singlet
  geometry R₀; the optimization attempts are in `4_convergence_tests/mg_c60/cation_doublet`.
* **Mg anion doublet (`MgC60_q-1_m2`)**: this optimization needed several restarts. `opt.inp`/`opt.log` is the
  final, converged run; it starts from `start_restart.xyz`, the last geometry of the previous attempt, and was
  submitted with `run_restart.slurm`. `start.xyz` and `start_pbe.xyz` are the PBE structures used by the first
  attempts, which are not included.
* **Mg anion quartet (`MgC60_q-1_m4`)**: `opt_run1.inp`/`opt_run1.log` is a first run that hit the time limit;
  `opt.inp`/`opt.log` continues it (submitted with `run_restart.slurm`) and is the final run.
