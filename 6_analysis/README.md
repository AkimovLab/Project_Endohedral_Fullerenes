# Step 6. Analysis

Python scripts that read the CP2K outputs of steps 1–5 and 7 and write the tables of the paper, the data behind its
figures as CSV files, and all figures of the paper and its Supporting Information. Requirements: Python 3.8+, numpy
and matplotlib; Figure S5 also needs scipy and scikit-image.

First unpack the archives of steps 1, 2, 3, 5 and 7, each inside its own step folder, for example

    cd 2_CAM-B3LYP_optimization
    for m in be mg ca; do tar -xf ${m}_c60.tar.bz2; done
    cd ..

then run, from the repository root,

    python 6_analysis/scripts/make_tables.py
    python 6_analysis/scripts/excited_states.py
    python 6_analysis/scripts/make_paper_figures.py

The CSV files in `data/` and the figures in `figures/` were made this way from the archives of this repository.
`make_paper_figures.py` needs only `data/`, except for Figures S6 and S8 (the `.pdos` files of step 5) and Figure S5
(the cube files and `mo.log` of step 7). To make some figures only: `--only Figure8 FigureS6`.

## Scripts

| script | reads | writes |
|---|---|---|
| `make_tables.py` | steps 1, 2, 3, 5 | `optimizations.csv`, `table1_relative_energies.csv`, `table2_descriptors.csv`, `vertical_6x6.csv`, `table3_ip_ea.csv`, `structures/` |
| `excited_states.py` | step 5 | `excited_states/<form>.csv`, `excited_states_summary.csv` |
| `make_paper_figures.py` | `data/`, steps 5 and 7 | Figures 1–8 and S1–S8 of the paper in `figures/` |
| `plot_ground_state.py` | `data/` | helper module (data loaders, structure drawing, plot style); run alone it writes the figures of the first submission and `cc_bonds.csv` |
| `plot_figures.py` | `data/`, step 5 | figures of the first submission (excited states, PDOS); kept for reference |
| `cp2k_parsers.py` | | readers for CP2K logs, TD-DFT excitation analysis, NTO eigenvalues and PDOS files |
| `analysis.py` | | hole and electron fractions on the metal, Gaussian broadening of spectra |

## Data

| file | content | in the paper |
|---|---|---|
| `optimizations.csv` | every final optimization: PBE from both starts and CAM-B3LYP; energy, ⟨S²⟩, metal offset, shortest metal–carbon distance, Mulliken charge and spin of the metal, and the log it was read from | Figures 1, 5, S1, S7; Table S2 |
| `table1_relative_energies.csv` | ΔE (eV) of each form relative to the neutral singlet (eq 1); PBE: lower of the two starts | Table 1 |
| `table2_descriptors.csv` | CAM-B3LYP metal offset d, shortest M–C distance, Mulliken charge and spin of the metal, ⟨S²⟩ | Table 2 |
| `vertical_6x6.csv` | the 108 single-point energies of step 3 (empty: the four Mg runs that did not finish, not used) | Table 3, Table S4 |
| `table3_ip_ea.csv` | vertical and adiabatic IP and EA, fundamental gap, KS gap, lowest excitation E₁, exciton binding energy, λ₊ and λ₋ with their ion and neutral parts (eqs 2–6) | Table 3, Figures 6, S7 |
| `structures/` | final structure of every optimization: `CAM_<form>.xyz` (Mg cation doublet: R₀) and `PBE_<form>_<center\|md>.xyz` | Figures 2–4, S2–S4 |
| `cc_bonds.csv` | number, mean and spread of the 6-6 and 5-6 bond lengths of every form (CAM-B3LYP and the lower PBE start) | Figure 4, Table S3 |
| `excited_states/<form>.csv` | per state: energy, oscillator strength f, largest NTO eigenvalue λ₁, hole and electron fractions on the metal h_M and p_M, p_M − h_M (eq 8), main transition | Figures 7, 8 |
| `excited_states_summary.csv` | per form: KS HOMO, LUMO, gap, lowest state, first bright state (f ≥ 0.01), brightest state | text of Section 3 |

## Figures

| file | in the paper |
|---|---|
| `Figure1.png` | Figure 1, energies of all forms: PBE from both starts and CAM-B3LYP |
| `Figure2.png` | Figure 2, CAM-B3LYP structures with the metal offset |
| `Figure3.png` | Figure 3, metal–carbon distance distributions, CAM-B3LYP (σ = 0.03 Å) |
| `Figure4.png` | Figure 4, C–C bond-length distributions, CAM-B3LYP (σ = 0.004 Å) |
| `Figure5.png` | Figure 5, Mulliken charge and spin of the metal, metal offset |
| `Figure6.png` | Figure 6, four-point schemes and reorganization energies λ₊ and λ₋ |
| `Figure7.png` | Figure 7, absorption spectra of all forms (Gaussian FWHM 0.3 eV) |
| `Figure8.png` | Figure 8, all 100 excitation energies of each form, coloured by p_M − h_M; states within 0.026 eV side by side |
| `FigureS1.png` | Figure S1, E(centered start) − E(broken-symmetry start) with PBE |
| `FigureS2.png` | Figure S2, PBE structures (lower start) with the metal offset |
| `FigureS3.png`, `FigureS4.png` | Figures S3 and S4, Figures 3 and 4 with PBE (lower start) |
| `FigureS5.png` | Figure S5, orbitals HOMO−5 to LUMO+2 of the neutral singlets (isosurface ±0.02 a.u.) |
| `FigureS6.png` | Figure S6, orbital energies and occupations of all forms (h_u and t₁ᵤ cage orbitals and metal orbitals) |
| `FigureS7.png` | Figure S7, adiabatic IP, EA and fundamental gap with PBE (both starts) and CAM-B3LYP |
| `FigureS8a.png`, `FigureS8b.png`, `FigureS8c.png` | Figure S8, projected densities of states of Be@C₆₀, Mg@C₆₀ and Ca@C₆₀ |

NTO pictures are not redrawn here: they need the cube files written by `td_nto.inp`, which are too large for the
repository (see `5_TDDFT_excited_states/README.md`).

## Choices that follow the paper

* Mg cation doublet: taken at the neutral-singlet geometry R₀ (Table 3; Supporting Information, Section S1). In Table 1 its energy is the 400 Ry
  ground state at R₀ (`5_TDDFT_excited_states/mg_c60/MgC60_q1_m2_R0/gs.log`); in Table 2 its charge, spin and ⟨S²⟩
  are from the 1000 Ry single point at R₀; in Table 3, R₊ = R₀ for Mg.
* Table 3: Mg energies from the 1000 Ry single points of step 3; Be and Ca at 400 Ry.
* Only the final run of each form is read (for the Mg anion quartet, `opt.log`, not `opt_run1.log`).

The CSV files keep four decimals; the paper rounds to two or three, so a sum of rounded parts in Table 3 can differ
from the rounded total by 0.01 eV.
