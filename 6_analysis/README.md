# Step 6. Analysis

Python scripts that read the CP2K outputs of steps 1–5 and write the tables of the paper and the data behind its
figures as CSV files. Requirements: Python 3.8+ and numpy (matplotlib for the figures).

First unpack the archives of steps 1, 2, 3 and 5, each inside its own step folder, for example

    cd 2_CAM-B3LYP_optimization
    for m in be mg ca; do tar -xf ${m}_c60.tar.bz2; done
    cd ..

then run, from the repository root,

    python 6_analysis/scripts/make_tables.py
    python 6_analysis/scripts/excited_states.py
    python 6_analysis/scripts/plot_ground_state.py
    python 6_analysis/scripts/plot_figures.py

The CSV files in `data/` were made this way from the archives of this repository. The figures are not stored; the plot scripts write them to `figures/`.
`plot_ground_state.py` needs only `data/`. `plot_figures.py` needs only `data/` too, except for the PDOS figures,
which read the `.pdos` files of step 5.

## Scripts

| script | reads | writes |
|---|---|---|
| `make_tables.py` | steps 1, 2, 3, 5 | `optimizations.csv`, `table1_relative_energies.csv`, `table2_descriptors.csv`, `vertical_6x6.csv`, `table3_ip_ea.csv`, `structures/` |
| `excited_states.py` | step 5 | `excited_states/<form>.csv`, `excited_states_summary.csv` |
| `plot_ground_state.py` | `data/` | Figures 1–7, S1 and the PBE versions of Figures 4 and 5 in `figures/`; `cc_bonds.csv` |
| `plot_figures.py` | `data/`, step 5 (PDOS only) | Figures 8–11 and the PDOS in `figures/` |
| `cp2k_parsers.py` | | readers for CP2K logs, TD-DFT excitation analysis, NTO eigenvalues and PDOS files |
| `analysis.py` | | hole and electron fractions on the metal, Gaussian broadening of spectra |

## Data

| file | content | in the paper |
|---|---|---|
| `optimizations.csv` | every final optimization: PBE from both starts and CAM-B3LYP; energy, ⟨S²⟩, metal offset, shortest metal–carbon distance, Mulliken charge and spin of the metal, and the log it was read from | Figures 1, 3, 6 |
| `table1_relative_energies.csv` | ΔE (eV) of each form relative to the neutral singlet (eq 1); PBE: lower of the two starts | Table 1 |
| `table2_descriptors.csv` | CAM-B3LYP metal offset d, shortest M–C distance, Mulliken charge and spin of the metal, ⟨S²⟩ | Table 2 |
| `vertical_6x6.csv` | the 108 single-point energies of step 3 (empty: the four Mg runs that did not finish, not used) | Table 3 |
| `table3_ip_ea.csv` | vertical and adiabatic IP and EA, fundamental gap, KS gap, lowest excitation E₁, exciton binding energy, λ₊ and λ₋ with their ion and neutral parts (eqs 2–6) | Table 3, Figure 7 |
| `structures/` | final structure of every optimization: `CAM_<form>.xyz` (Mg cation doublet: R₀) and `PBE_<form>_<center\|md>.xyz` | Figures 2, 4, 5, S1 |
| `cc_bonds.csv` | number, mean and spread of the 6-6 and 5-6 bond lengths of every form (CAM-B3LYP and the lower PBE start) | Figure 5, Table S3 |
| `excited_states/<form>.csv` | per state: energy, oscillator strength f, largest NTO eigenvalue λ₁, hole and electron fractions on the metal h_M and p_M, p_M − h_M (eq 8), main transition | Figures 8–11 |
| `excited_states_summary.csv` | per form: KS HOMO, LUMO, gap, lowest state, first bright state (f ≥ 0.01), brightest state | text of Section 3 |

## Figures

| file | in the paper |
|---|---|
| `fig1_energy_diagram.png` | Figure 1, ΔE of all forms: PBE from both starts and CAM-B3LYP |
| `fig2_structures.png` | Figure 2, CAM-B3LYP structures with the metal offset |
| `fig3_metal_offsets.png` | Figure 3, metal offset: PBE from both starts and CAM-B3LYP |
| `fig4_mc_distances.png` | Figure 4, metal–carbon distance distributions (σ = 0.03 Å) |
| `fig5_cc_bonds.png` | Figure 5, C–C bond-length distributions (σ = 0.004 Å) |
| `fig6_charge_spin_offset.png` | Figure 6, Mulliken charge and spin of the metal, metal offset |
| `fig7_reorganization.png` | Figure 7, (a) four-point scheme (illustration), (b) λ₊ and λ₋ |
| `figS1_pbe_isomers.png` | Figure S1, the PBE forms whose two starts end in different minima |
| `figS_mc_distances_PBE.png`, `figS_cc_bonds_PBE.png` | SI, Figures 4 and 5 with PBE (lower start) |
| `fig8_uvvis.png` | Figure 8, absorption spectra of all forms (Gaussian FWHM 0.3 eV) |
| `fig9_excited_states.png` | Figure 9, all excitation energies up to 5 eV, coloured by p_M − h_M |
| `fig10_projected_spectra_<M>.png` | Figure 10, spectra split into electron and hole parts on the metal and the cage |
| `fig11_hole_particle_<M>.png` | Figure 11, h_M and p_M of each state and the largest NTO eigenvalue λ₁ |
| `pdos_<M>.png` | SI, projected density of states of each form: carbon, metal (× 10) and total |

NTO pictures are not redrawn here: they need the cube files written by `td_nto.inp`, which are too large for the
repository (see `5_TDDFT_excited_states/README.md`).

## Choices that follow the paper

* Mg cation doublet: taken at the neutral-singlet geometry R₀ (Section 3.4). In Table 1 its energy is the 400 Ry
  ground state at R₀ (`5_TDDFT_excited_states/mg_c60/MgC60_q1_m2_R0/gs.log`); in Table 2 its charge, spin and ⟨S²⟩
  are from the 1000 Ry single point at R₀; in Table 3, R₊ = R₀ for Mg.
* Table 3: Mg energies from the 1000 Ry single points of step 3; Be and Ca at 400 Ry.
* Only the final run of each form is read (for the Mg anion quartet, `opt.log`, not `opt_run1.log`).

The CSV files keep four decimals; the paper rounds to two or three, so a sum of rounded parts in Table 3 can differ
from the rounded total by 0.01 eV.
