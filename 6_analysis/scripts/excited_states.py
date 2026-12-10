#!/usr/bin/env python
"""Per-state excited-state data of all 18 forms (data behind Figures 8-11), from the TD-DFT outputs of step 5.

First unpack the archives of step 5 inside 5_TDDFT_excited_states, then run, from the repository root,

    python 6_analysis/scripts/excited_states.py

Written to 6_analysis/data/:
    excited_states/<form>.csv   one row per state: energy, oscillator strength, largest NTO eigenvalue lambda_1,
                                hole and particle fractions on the metal (h_M, p_M, in %), p_M - h_M (eq 8),
                                and the dominant occupied -> virtual transition
    excited_states_summary.csv  per form: KS HOMO, LUMO and gap, the lowest state, the first bright state
                                (f >= 0.01), the brightest state, the 100th state

h_M = 100 sum_ia X_ia^2 w_M(i) / sum_ia X_ia^2 and p_M = 100 sum_ia X_ia^2 w_M(a) / sum_ia X_ia^2, with X_ia the
amplitudes of CP2K's "Excitation analysis" and w_M(k) the fraction of orbital k on the metal from the PDOS files
(scripts/analysis.py, hole_particle_weights). The Mg cation doublet is read from MgC60_q1_m2_R0.
"""
import argparse, csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cp2k_parsers as cp
from analysis import hole_particle_weights

METALS = ['Be', 'Mg', 'Ca']
FORMS = [(0, 1), (0, 3), (1, 2), (1, 4), (-1, 2), (-1, 4)]
F_BRIGHT = 0.01

ap = argparse.ArgumentParser()
ap.add_argument('--data', default=os.path.normpath(os.path.join(HERE, '..', '..')))
ap.add_argument('--out', default=os.path.normpath(os.path.join(HERE, '..', 'data')))
args = ap.parse_args()
os.makedirs(os.path.join(args.out, 'excited_states'), exist_ok=True)

summary = []
for M in METALS:
    for q, mu in FORMS:
        form = f'{M}C60_q{q}_m{mu}'
        d = os.path.join(args.data, '5_TDDFT_excited_states', f'{M.lower()}_c60',
                         form + ('_R0' if (M, q, mu) == ('Mg', 1, 2) else ''))
        log = os.path.join(d, 'td.log')
        if not os.path.exists(log):
            sys.exit(f'missing {log}: unpack the archives of step 5 first')
        E, f = cp.read_tddfpt(log)
        pd = cp.load_pdos(d)
        rows = hole_particle_weights(cp.read_excitation_analysis(log), cp.read_nto_eigenvalues(log), E, f, pd, M)
        path = os.path.join(args.out, 'excited_states', f'{form}.csv')
        with open(path, 'w', newline='') as fh:
            w = csv.writer(fh)
            w.writerow(['state', 'E_eV', 'f', 'lambda1', 'hole_on_metal_%', 'particle_on_metal_%', 'pM_minus_hM_%',
                        'main_occ_MO', 'main_virt_MO', 'main_spin', 'main_weight'])
            for r in rows:
                i, a, spin, wt = r['main']
                w.writerow([r['state'], f"{r['E']:.4f}", f"{r['f']:.5f}", f"{r['lambda1']:.4f}", f"{r['hole']:.2f}",
                            f"{r['particle']:.2f}", f"{r['particle'] - r['hole']:.2f}", i, a, spin, f'{wt:.3f}'])
        bright = [r for r in rows if r['f'] >= F_BRIGHT]
        b0 = bright[0] if bright else None
        bx = max(rows, key=lambda r: r['f'])
        summary.append([M, q, mu, f"{pd['homo']:.3f}", f"{pd['lumo']:.3f}", f"{pd['lumo'] - pd['homo']:.3f}",
                        len(rows), f"{rows[0]['E']:.3f}", f"{rows[0]['f']:.5f}", f"{rows[0]['lambda1']:.3f}",
                        f"{rows[0]['hole']:.1f}", f"{rows[0]['particle']:.1f}",
                        b0['state'] if b0 else '', f"{b0['E']:.3f}" if b0 else '', f"{b0['f']:.4f}" if b0 else '',
                        bx['state'], f"{bx['E']:.3f}", f"{bx['f']:.4f}", f"{rows[-1]['E']:.3f}"])
        print(f'{form}: {len(rows)} states')

with open(os.path.join(args.out, 'excited_states_summary.csv'), 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['metal', 'charge', 'mult', 'KS_HOMO_eV', 'KS_LUMO_eV', 'KS_gap_eV', 'n_states', 'E1_eV', 'f1',
                'lambda1_state1', 'hole1_on_metal_%', 'particle1_on_metal_%', 'first_bright_state', 'E_first_bright_eV',
                'f_first_bright', 'brightest_state', 'E_brightest_eV', 'f_brightest', 'E_last_state_eV'])
    w.writerows(summary)
print('wrote excited_states_summary.csv')
