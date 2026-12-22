# Step 1. PBE geometry optimization

Each of the 18 forms is optimized from two starting structures:

* `<M>C60_q<q>_m<mult>_center`: the metal at the center of the cage;
* `<M>C60_q<q>_m<mult>_md`: "broken symmetry" start, the lowest-energy frame of a short MD run, with the metal
  off center (`<M>_start.xyz`, made with `find_lowest_step.py`).

To unpack the data, use:

    tar -xf be_c60.tar.bz2

## Files in each form folder

| file | content |
|---|---|
| `start.xyz` | starting geometry |
| `opt.inp`, `opt.log` | CP2K input and output |
| `opt_cont.inp`, `opt_cont.log`, `run_cont.slurm` | continuation of an optimization that hit the wall-time limit, and its SLURM script (only some forms); when present, this is the final run |
| `*-pos-1.xyz` (`*_cont-pos-1.xyz`) | optimization trajectory; the last frame is the optimized structure |
| `restart.xyz` | starting geometry of a run that was restarted from an earlier attempt (only some forms) |

## Files in each metal folder

| file | content |
|---|---|
| `template.inp`, `make_opt_inputs.py` | template input and the script that makes the 12 form folders |
| `run.slurm` | SLURM script |

Earlier attempts of an optimization, restart and Hessian files are not included.

The PBE energies of Table 1 are the lower of the two starts of each form. They and the energies and metal offsets
behind Figures 1, S1, S2 and S7 are written by `6_analysis/scripts/make_tables.py` to `6_analysis/data/optimizations.csv`.
