# Project_Endohedral_Fullerenes

X@C60 with X = Be, Ca, Mg; only stability, and electronic structure properties are studied, not dynamics

This repository contains the input and output files of the study
**"Ground and Excited State Properties of Neutral, Cationic, and Anionic forms of Be@C60, Mg@C60, and Ca@C60 Endohedral Metallofullerenes"**
(K. Yasin and A. V. Akimov), and the Python scripts that rebuild the tables of the paper from these outputs.

Each metal is studied in 6 charge and spin forms, 18 forms in total:

| charge q | spin states (multiplicity) | folder label |
|---|---|---|
| 0 (neutral) | singlet, triplet | `q0_m1`, `q0_m3` |
| +1 (cation) | doublet, quartet | `q1_m2`, `q1_m4` |
| −1 (anion)  | doublet, quartet | `q-1_m2`, `q-1_m4` |

All calculations use [CP2K](https://www.cp2k.org) (versions 2024.1 and 2025.2). Details on installing CP2K and
running its inputs can be found [here](https://github.com/compchem-cybertraining/Tutorials_CP2K).

## Workflow

| Step | Folder | What it contains |
|---|---|---|
| 1 | `1_PBE_optimization` | PBE geometry optimizations of all 18 forms, each from two starting structures: the metal at the cage center (`_center`) and a "broken symmetry" structure taken from a short MD run (`_md`) |
| 2 | `2_CAM-B3LYP_optimization` | CAM-B3LYP optimizations started from the lower PBE structure of each form; these are the structures of the paper |
| 3 | `3_vertical_energies_6x6` | single-point energies of every form at every optimized geometry of the same metal (6 × 6 per metal), used for the ionization energies, electron affinities, fundamental gaps and reorganization energies |
| 4 | `4_convergence_tests` | Mg: plane-wave cutoff and egg-box tests (400–1000 Ry), the attempts to optimize the cation doublet and its force test; Be: PBE cutoff test of the two neutral-singlet minima |
| 5 | `5_TDDFT_excited_states` | ground state and TD-DFT (Tamm–Dancoff, 100 states) of each form at its CAM-B3LYP structure, with natural transition orbitals and projected densities of states; 1800 states in total |
| 6 | `6_analysis` | Python scripts that read the outputs of steps 1–5 and 7 and write Tables 1–3, the per-state data of the excited states, and all figures of the paper (Figures 1–8) and of the Supporting Information (Figures S1–S8) |
| 7 | `7_orbital_cubes` | molecular orbitals (HOMO−5 to LUMO+2) of the three neutral singlets as cube files, for Figure S5 |

Steps 1–5 and 7 have one compressed folder per metal:

`be_c60.tar.bz2`
`mg_c60.tar.bz2`
`ca_c60.tar.bz2`

(step 4 has no Ca folder; step 7 contains only the neutral singlets). To unpack the data, go to the step folder and use:

    tar -xf be_c60.tar.bz2

Inside each metal folder there is one subfolder per form, for example `BeC60_q0_m1`. Each step folder has its own
`README.md` that explains the files, and a `MANIFEST.txt` that lists every file in the archives with its size.
To keep the repository small, only the files of the final runs are included: wavefunction (`.wfn`), cube, restart
(`.restart`) and Hessian files, earlier failed attempts and job-monitoring scripts are left out.

To rerun a calculation on a cluster with SLURM, use the `run.slurm` script of the step (in the metal folder for
steps 1 and 2, in the form folder for steps 3–5); the module lines have to be changed for another cluster.

## Main settings

* PBE: DZVP-MOLOPT-SR-GTH basis sets, GTH pseudopotentials (4 valence electrons for C and Be, 10 for Mg and Ca),
  300 Ry cutoff (relative cutoff 40 Ry), 21.1 Å cubic cell, nonperiodic, BFGS to a maximum force of 4.5 × 10⁻⁴ hartree/bohr.
* CAM-B3LYP: α = 0.19, β = 0.46, μ = 0.33 bohr⁻¹, ADMM (cpFIT3 for C, Be, Mg; cFIT10 for Ca), 400 Ry cutoff
  (relative cutoff 60 Ry), 24 Å cubic cell, nonperiodic, BFGS to a maximum force of 4.5 × 10⁻⁴ hartree/bohr.
* The Mg single points of step 3 use a 1000 Ry cutoff (see `4_convergence_tests`).
* The Mg cation doublet is taken at the neutral-singlet geometry R₀ (paper, Table 3; Supporting Information, Section S1); its optimization attempts
  are in `4_convergence_tests/mg_c60/cation_doublet`.
* TD-DFT: Tamm–Dancoff approximation, 100 states, 60 added virtual orbitals.

## Reproducing the tables and figures

See `6_analysis/README.md`. Requirements: Python 3.8+, numpy and matplotlib (Figure S5 also needs scipy and
scikit-image). All figures are written by `6_analysis/scripts/make_paper_figures.py` under their paper numbers.

## Citation

If you use these data, please cite the paper and this repository (`CITATION.cff`).
