#!/usr/bin/env python
"""Excited-state figures of the paper (Figures 8-11) and the PDOS of every form (SI), redrawn from 6_analysis/data.

    python 6_analysis/scripts/plot_figures.py

Figures 8-11 need only the CSV files written by excited_states.py. The PDOS figures also read the .pdos files of
step 5, so unpack its archives first (cd 5_TDDFT_excited_states && tar -xf be_c60.tar.bz2 ...); without them the
PDOS figures are skipped. Requirements: numpy, matplotlib.

Written to 6_analysis/figures/:
    fig8_uvvis.png                     absorption spectra of all forms (eq 7, Gaussian FWHM 0.3 eV)
    fig9_excited_states.png            all 1800 excitation energies, coloured by p_M - h_M (eq 8)
    fig10_projected_spectra_<M>.png    spectrum split into electron (up) and hole (down) parts on the metal and cage
    fig11_hole_particle_<M>.png        h_M, p_M (bars) and the largest NTO eigenvalue lambda_1 (dots) of each state
    pdos_<M>.png                       projected density of states: carbon, metal (x10) and total

NTO pictures need the cube files written by td_nto.inp, which are not in the repository (see
5_TDDFT_excited_states/README.md, nto_png.py).
"""
import argparse, csv, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analysis import extinction, dos

METALS = ['Be', 'Mg', 'Ca']
METAL_COLOR = {'Be': '#2A78D6', 'Mg': '#EB6834', 'Ca': '#1BAF7A'}
FORM = {(0, 1): ('neutral singlet', 'black'), (0, 3): ('neutral triplet', 'gray'),
        (1, 2): ('cation doublet', 'tab:red'), (1, 4): ('cation quartet', 'salmon'),
        (-1, 2): ('anion doublet', 'tab:blue'), (-1, 4): ('anion quartet', 'skyblue')}
SHORT = {(-1, 2): '−1\nD', (-1, 4): '−1\nQ', (0, 1): '0\nS', (0, 3): '0\nT', (1, 2): '+1\nD', (1, 4): '+1\nQ'}
ORDER_LOW_TO_HIGH = [(-1, 2), (-1, 4), (0, 1), (0, 3), (1, 2), (1, 4)]      # Figures 9, 10, PDOS
ORDER_NEUTRAL_FIRST = [(0, 1), (0, 3), (1, 2), (1, 4), (-1, 2), (-1, 4)]    # Figures 8, 11
HOLE_PART = {'Be': ('skyblue', 'navy'), 'Mg': ('darkorange', 'brown'), 'Ca': ('lightgreen', 'darkgreen')}
UV_FWHM, PDOS_FWHM, METAL_SCALE = 0.3, 0.2, 10      # eV, eV, metal PDOS multiplied by this (1 metal vs 60 C)
F_BRIGHT, EMAX_DIAGRAM, CT_LIM = 0.01, 5.0, 60      # bright-state threshold, top of Figure 9 (eV), colour range (%)
E_GRID = np.linspace(0.0, 6.0, 1200)
PDOS_GRID = np.linspace(-6.0, 6.0, 2000)            # eV relative to the HOMO

plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8, 'legend.fontsize': 7,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': False,
                     'axes.spines.right': False, 'legend.frameon': False, 'savefig.dpi': 400,
                     'savefig.bbox': 'tight', 'axes.titlelocation': 'center'})
title = lambda M, fm: f'{M}@C$_{{60}}$ {FORM[fm][0]}'


def load(data_dir):
    """{(M, (q, m)): dict(E, f, lam, hole, part)} and {(M, (q, m)): (HOMO, LUMO) in eV} from the CSV files."""
    D, KS = {}, {}
    for r in csv.DictReader(open(os.path.join(data_dir, 'excited_states_summary.csv'))):
        KS[r['metal'], (int(r['charge']), int(r['mult']))] = (float(r['KS_HOMO_eV']), float(r['KS_LUMO_eV']))
    for M in METALS:
        for fm in FORM:
            rows = list(csv.DictReader(open(os.path.join(data_dir, 'excited_states', f'{M}C60_q{fm[0]}_m{fm[1]}.csv'))))
            col = lambda k: np.array([float(r[k]) for r in rows])
            D[M, fm] = dict(E=col('E_eV'), f=col('f'), lam=col('lambda1'), hole=np.nan_to_num(col('hole_on_metal_%')),
                            part=np.nan_to_num(col('particle_on_metal_%')))
    return D, KS


def fig8(D):
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.3), sharey=True)
    for ax, M in zip(axes, METALS):
        for fm in ORDER_NEUTRAL_FIRST:
            d = D[M, fm]
            ax.plot(E_GRID, extinction(d['E'], d['f'], E_GRID, UV_FWHM) / 1e3, color=FORM[fm][1], lw=1.2,
                    label=FORM[fm][0])
        ax.set_xlim(0, 6); ax.set_title(f'{M}@C$_{{60}}$')
        ax.set_xlabel('Excitation energy (eV)')
    axes[0].set_ylim(0, 1.05 * max(l.get_ydata().max() for ax in axes for l in ax.lines))
    axes[0].set_ylabel(r'$\varepsilon$ (10$^3$ M$^{-1}$cm$^{-1}$)')
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=6, handlelength=1.2, bbox_to_anchor=(0.5, -0.02))
    fig.subplots_adjust(wspace=0.08, bottom=0.3)
    return fig


def fig9(D, KS):
    cmap = LinearSegmentedColormap.from_list('ct', ['#1f4e9b', '#7fa6d9', '#c8c8c8', '#e8a07a', '#b2182b'])
    norm = Normalize(-CT_LIM, CT_LIM)
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.3), sharey=True)
    for ax, M in zip(axes, METALS):
        for i, fm in enumerate(ORDER_LOW_TO_HIGH):
            d = D[M, fm]
            for E, f, dct in zip(d['E'], d['f'], d['part'] - d['hole']):
                if E > EMAX_DIAGRAM:
                    continue
                bright = f >= F_BRIGHT
                ax.hlines(E, i - 0.36, i + 0.36, color=cmap(norm(dct)), lw=1.8 if bright else 0.6,
                          alpha=1.0 if bright or abs(dct) > 10 else 0.55, zorder=3 if bright else 2)
            homo, lumo = KS[M, fm]
            ax.plot([i - 0.42, i + 0.42], [lumo - homo] * 2, color='k', ls=':', lw=0.8, zorder=4)
        ax.set_xticks(range(6)); ax.set_xticklabels([SHORT[fm] for fm in ORDER_LOW_TO_HIGH])
        ax.tick_params(axis='x', length=0); ax.set_xlim(-0.6, 5.6); ax.set_ylim(0, EMAX_DIAGRAM)
        ax.set_title(f'{M}@C$_{{60}}$')
    axes[0].set_ylabel('Excitation energy (eV)')
    axes[1].set_xlabel('charge q and spin state (S, D, T, Q: singlet, doublet, triplet, quartet)')
    fig.subplots_adjust(left=0.07, right=0.88, bottom=0.25, top=0.92, wspace=0.05)
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=fig.add_axes([0.9, 0.2, 0.012, 0.72]))
    cb.set_ticks([-60, -30, 0, 30, 60])
    cb.set_label('$p_M - h_M$ (%)\n← electron leaves metal    electron to metal →', fontsize=7)
    fig.legend(handles=[Line2D([], [], color='0.4', lw=1.8, label=f'bright state (f ≥ {F_BRIGHT})'),
                        Line2D([], [], color='0.4', lw=0.6, alpha=0.6, label='dark state'),
                        Line2D([], [], color='k', ls=':', lw=0.8, label='Kohn–Sham HOMO–LUMO gap')],
               loc='lower center', ncol=3, bbox_to_anchor=(0.47, 0.0))
    return fig


def fig10(D, M):
    fig, axes = plt.subplots(3, 2, figsize=(7.2, 6.0), sharex=True)
    for ax, fm in zip(axes.ravel(), ORDER_LOW_TO_HIGH):
        d = D[M, fm]
        tot = extinction(d['E'], d['f'], E_GRID, UV_FWHM) / 1e3
        p_met = extinction(d['E'], d['f'] * d['part'] / 100, E_GRID, UV_FWHM) / 1e3
        h_met = extinction(d['E'], d['f'] * d['hole'] / 100, E_GRID, UV_FWHM) / 1e3
        ax.fill_between(E_GRID, 0, tot, color='0.78', lw=0)
        ax.fill_between(E_GRID, 0, -tot, color='0.9', lw=0)
        ax.fill_between(E_GRID, 0, p_met, color=METAL_COLOR[M], lw=0)
        ax.fill_between(E_GRID, 0, -h_met, color='#555555', lw=0)
        ax.plot(E_GRID, tot, color='k', lw=0.6); ax.plot(E_GRID, -tot, color='k', lw=0.6)
        ax.axhline(0, color='k', lw=0.6)
        ax.axvline(d['E'][-1], color='k', ls='--', lw=0.6)          # highest computed state
        lim = max(tot.max(), 1e-6) * 1.2; ax.set_ylim(-lim, lim); ax.set_xlim(0, 6)
        ax.set_title(title(M, fm))
        ax.text(0.01, 0.97, 'electron', transform=ax.transAxes, fontsize=7, va='top')
        ax.text(0.01, 0.03, 'hole', transform=ax.transAxes, fontsize=7, va='bottom')
    for ax in axes[:, 0]:
        ax.set_ylabel(r'$\varepsilon$ (10$^3$ M$^{-1}$cm$^{-1}$)')
    for ax in axes[-1]:
        ax.set_xlabel('Excitation energy (eV)')
    fig.legend(handles=[Patch(color='0.78', label='electron on cage'), Patch(color='0.9', label='hole on cage'),
                        Patch(color=METAL_COLOR[M], label=f'electron on {M}'), Patch(color='#555555', label=f'hole on {M}'),
                        Line2D([], [], color='k', ls='--', lw=0.6, label='highest computed state')],
               loc='lower center', ncol=5, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(hspace=0.35, wspace=0.22, bottom=0.11)
    return fig


def fig11(D, M):
    hc, pc = HOLE_PART[M]
    fig, axes = plt.subplots(3, 2, figsize=(7.2, 6.0), sharex=True)
    ymax = 1.15 * max(max(D[M, fm]['hole'].max(), D[M, fm]['part'].max()) for fm in FORM)
    for ax, fm in zip(axes.ravel(), ORDER_NEUTRAL_FIRST):
        d = D[M, fm]; st = np.arange(1, len(d['E']) + 1); w = 0.4
        ax.bar(st - w / 2, d['hole'], w, color=hc, lw=0)
        ax.bar(st + w / 2, d['part'], w, color=pc, lw=0)
        ax.set_ylim(0, ymax); ax.set_xlim(0, len(st) + 1); ax.set_title(title(M, fm))
        ax2 = ax.twinx(); ax2.plot(st, d['lam'], 'o', color='black', ms=2.2)
        ax2.set_ylim(0, 1.05); ax2.set_yticks([0, 0.5, 1.0]); ax2.spines['right'].set_visible(True)
        ax2.spines['top'].set_visible(False)
        if ax in axes[:, 1]:
            ax2.set_ylabel('NTO $\\lambda_1$')
        if ax in axes[:, 0]:
            ax.set_ylabel(f'Fraction on {M} (%)')
    for ax in axes[-1]:
        ax.set_xlabel('Excited state')
    fig.legend(handles=[Patch(color=hc, label=f'hole on {M} ($h_M$)'), Patch(color=pc, label=f'electron on {M} ($p_M$)'),
                        Line2D([], [], marker='o', ls='', color='black', ms=3, label='largest NTO eigenvalue $\\lambda_1$')],
               loc='lower center', ncol=3, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(hspace=0.35, wspace=0.35, bottom=0.11)
    return fig


def pdos_fig(step5, M):
    import cp2k_parsers as cp
    fig, axes = plt.subplots(3, 2, figsize=(7.2, 6.0), sharex=True)
    for ax, fm in zip(axes.ravel(), ORDER_LOW_TO_HIGH):
        d = os.path.join(step5, f'{M.lower()}_c60', f'{M}C60_q{fm[0]}_m{fm[1]}' + ('_R0' if (M, fm) == ('Mg', (1, 2)) else ''))
        P = cp.load_pdos(d)
        if P is None:
            return None
        for spin, sign in (('ALPHA', 1), ('BETA', -1)):
            if spin not in P['pdos']:
                continue
            total = np.zeros_like(PDOS_GRID)
            for kind, dd in P['pdos'][spin].items():
                dk = dos(dd['e'] - P['homo'], dd['proj'].sum(axis=1), PDOS_GRID, PDOS_FWHM); total += dk
                if kind == 'C':
                    ax.fill_between(PDOS_GRID, 0, sign * dk, color='0.75', lw=0)
                else:
                    ax.plot(PDOS_GRID, sign * METAL_SCALE * dk, color=METAL_COLOR[M], lw=1.0)
            ax.plot(PDOS_GRID, sign * total, color='black', lw=0.6)
        ax.axvline(0, color='k', ls='--', lw=0.6); ax.axvline(P['lumo'] - P['homo'], color='k', ls=':', lw=0.8)
        if P['open_shell']:
            ax.axhline(0, color='k', lw=0.6)
            ax.text(1.01, 0.97, 'α', transform=ax.transAxes, ha='left', va='top', fontsize=7)
            ax.text(1.01, 0.03, 'β', transform=ax.transAxes, ha='left', va='bottom', fontsize=7)
        ax.set_xlim(PDOS_GRID[0], PDOS_GRID[-1]); ax.set_title(title(M, fm))
    for ax in axes[:, 0]:
        ax.set_ylabel('DOS (states/eV)')
    for ax in axes[-1]:
        ax.set_xlabel('E − E$_{HOMO}$ (eV)')
    fig.legend(handles=[Patch(color='0.75', label='carbon'), Line2D([], [], color=METAL_COLOR[M], lw=1.0, label=f'{M} × {METAL_SCALE}'),
                        Line2D([], [], color='black', lw=0.6, label='total'),
                        Line2D([], [], color='k', ls='--', lw=0.6, label='HOMO'), Line2D([], [], color='k', ls=':', lw=0.8, label='LUMO')],
               loc='lower center', ncol=5, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(hspace=0.35, wspace=0.28, bottom=0.11)
    return fig


def make_all(data_dir, step5):
    D, KS = load(data_dir)
    figs = {'fig8_uvvis.png': fig8(D), 'fig9_excited_states.png': fig9(D, KS)}
    for M in METALS:
        figs[f'fig10_projected_spectra_{M}.png'] = fig10(D, M)
        figs[f'fig11_hole_particle_{M}.png'] = fig11(D, M)
    for M in METALS:
        f = pdos_fig(step5, M) if os.path.isdir(os.path.join(step5, f'{M.lower()}_c60')) else None
        if f is None:
            print(f'pdos_{M}.png skipped: unpack the step 5 archives first')
        else:
            figs[f'pdos_{M}.png'] = f
    return figs


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', default=os.path.normpath(os.path.join(HERE, '..', 'data')))
    ap.add_argument('--step5', default=os.path.normpath(os.path.join(HERE, '..', '..', '5_TDDFT_excited_states')))
    ap.add_argument('--out', default=os.path.normpath(os.path.join(HERE, '..', 'figures')))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    for name, fig in make_all(args.data, args.step5).items():
        fig.savefig(os.path.join(args.out, name)); plt.close(fig); print('saved', name)
