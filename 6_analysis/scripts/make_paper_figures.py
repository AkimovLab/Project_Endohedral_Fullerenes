#!/usr/bin/env python
"""All figures of the paper and its Supporting Information, under their paper numbers.

Run from the repository root, after unpacking the archives of step 5 (and of step 7 for Figure S5):

    cd 5_TDDFT_excited_states && for m in be mg ca; do tar -xf ${m}_c60.tar.bz2; done && cd ..
    python 6_analysis/scripts/make_paper_figures.py

Writes 6_analysis/figures/Figure1.png ... Figure8.png and FigureS1.png ... FigureS8c.png (600 dpi).

    Figure 1   energies of all forms (PBE, both starts, and CAM-B3LYP)        data/optimizations.csv
    Figure 2   CAM-B3LYP structures                                            data/structures
    Figure 3   metal-carbon distance distributions (CAM-B3LYP)                 data/structures
    Figure 4   C-C bond-length distributions (CAM-B3LYP)                       data/structures
    Figure 5   Mulliken charge and spin of the metal, metal offset             data/optimizations.csv
    Figure 6   reorganization energies, four-point schemes                     data/table3_ip_ea.csv
    Figure 7   absorption spectra (Gaussian FWHM 0.3 eV, eq 7)                 data/excited_states
    Figure 8   excited-state energies coloured by p_M - h_M (eq 8)             data/excited_states
    Figure S1  E(centered start) - E(broken-symmetry start), PBE               data/optimizations.csv
    Figure S2  PBE structures (lower of the two starts)                        data/structures
    Figure S3  metal-carbon distance distributions (PBE)                       data/structures
    Figure S4  C-C bond-length distributions (PBE)                             data/structures
    Figure S5  orbitals of the neutral singlets, HOMO-5 to LUMO+2              7_orbital_cubes (cube files, mo.log)
    Figure S6  orbital energies and occupations of all forms                   5_TDDFT_excited_states (PDOS files)
    Figure S7  adiabatic IP, EA and fundamental gap, PBE and CAM-B3LYP         data/optimizations.csv, table3_ip_ea.csv
    Figure S8  projected densities of states (a Be, b Mg, c Ca)                5_TDDFT_excited_states (PDOS files)

Needs numpy and matplotlib; Figure S5 also scipy and scikit-image (it is skipped, with a message, if they or the
cube files are missing). Options: --only Figure8 FigureS6 ... to make some figures only.
"""
import argparse
import csv
import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.transforms as mtrans
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.cm import ScalarMappable
from matplotlib.collections import PolyCollection

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plot_ground_state as pgs   # noqa: E402  (data loaders, structure drawing, plot style)
import cp2k_parsers as cp         # noqa: E402  (PDOS reader)
from analysis import dos          # noqa: E402  (Gaussian broadening)

ROOT = os.path.normpath(os.path.join(HERE, '..', '..'))
HA, BOHR, DPI = 27.211386, 0.529177, 600
METALS, MC = pgs.METALS, pgs.METAL_COLOR
ORDER = [(-1, 2), (-1, 4), (0, 1), (0, 3), (1, 2), (1, 4)]
SPIN = {1: 'S', 2: 'D', 3: 'T', 4: 'Q'}
SPIN_NAME = {1: 'singlet', 2: 'doublet', 3: 'triplet', 4: 'quartet'}
C_CATION, C_ANION = '#c0392b', '#1f5fbf'
TOL_DEG = 0.025852          # eV, about kT at 300 K: states closer than this are drawn side by side


def letters(axes, dx=-0.12, dy=1.06):
    for ax, t in zip(axes, 'abcdefghi'):
        ax.text(dx, dy, t, transform=ax.transAxes, fontweight='bold', fontsize=9)


def form_dir(step, M, fm):
    d = os.path.join(ROOT, step, f'{M.lower()}_c60', f'{M}C60_q{fm[0]}_m{fm[1]}')
    return d + '_R0' if (M, fm) == ('Mg', (1, 2)) else d


def excited(data_dir, M, fm):
    rows = list(csv.DictReader(open(os.path.join(data_dir, 'excited_states', f'{M}C60_q{fm[0]}_m{fm[1]}.csv'))))
    return {k: np.array([float(r[c]) for r in rows]) for k, c in (('E', 'E_eV'), ('f', 'f'), ('ct', 'pM_minus_hM_%'))}


# ============================================================ main text
def figure1(data_dir, opt, t3):
    return pgs.fig1(opt)


def figure2(data_dir, opt, t3):
    return pgs.fig2(data_dir)


def figure3(data_dir, opt, t3, func='cam'):
    fig = pgs.fig4(data_dir, opt, func)
    for lg in fig.legends:
        lg.remove()
    fig.axes[0].legend(loc='upper right')
    if func == 'cam':
        letters(fig.axes, dx=-0.16, dy=1.06)
    fig.subplots_adjust(hspace=0.35, wspace=0.25, bottom=0.1)
    return fig


def figure4(data_dir, opt, t3):
    return pgs.fig5(data_dir, opt)


def figure5(data_dir, opt, t3):
    return pgs.fig6(opt)


K = 0.35  # curvature of the schematic parabolas


def scheme(a, sgn, col, Rlab, vlab, sub):
    """Four-point scheme; sgn=+1: cation (right, above), sgn=-1: anion (left, below)."""
    R0, Ri, dE = 0.0, 1.6 * sgn, 2.4 * sgn
    x = np.linspace(-3.0, 3.0, 400)
    a.plot(x, K * x ** 2, color='black', lw=1.0)
    a.plot(x, K * (x - Ri) ** 2 + dE, color=col, lw=1.0)
    ei0 = K * (R0 - Ri) ** 2 + dE
    e0i = K * (Ri - R0) ** 2
    a.annotate('', (R0, ei0), (R0, 0), arrowprops=dict(arrowstyle='->', color='navy', lw=0.9))
    a.text(R0 + 0.1 * sgn, ei0 / 2, vlab, color='navy', fontsize=7, ha='left' if sgn > 0 else 'right', va='center')
    a.plot(sorted([R0 - 0.45 * sgn, Ri + 0.3 * sgn]), [dE] * 2, color=col, ls='--', lw=0.5)
    xa = R0 - 0.25 * sgn
    a.annotate('', (xa, dE), (xa, ei0), arrowprops=dict(arrowstyle='<->', color=col, lw=0.8))
    a.text(xa - 0.1 * sgn, (dE + ei0) / 2, f'$\\lambda_{{ion}}^{{{sub}}}$', color=col,
           ha='right' if sgn > 0 else 'left', va='center', fontsize=7)
    a.plot(sorted([R0, Ri + 0.3 * sgn]), [0, 0], color='k', ls='--', lw=0.5)
    xb = Ri + 0.15 * sgn
    a.annotate('', (xb, 0), (xb, e0i), arrowprops=dict(arrowstyle='<->', color='0.3', lw=0.8))
    a.text(xb + 0.1 * sgn, e0i / 2, f'$\\lambda_{{neutral}}^{{{sub}}}$', color='0.3', va='center',
           ha='left' if sgn > 0 else 'right', fontsize=7)
    a.scatter([R0, Ri], [0, dE], color=['black', col], s=10, zorder=5)
    a.set_xticks(sorted([R0, Ri]))
    a.set_xticklabels(['R$_0$', Rlab] if sgn > 0 else [Rlab, 'R$_0$'])
    a.set_yticks([])
    a.set_xlim(-3.0, 3.0)


def figure6(data_dir, opt, t3):
    """(a) hole and (b) electron schemes, (c) CAM-B3LYP reorganization energies (Table 3)."""
    fig = plt.figure(figsize=(7.2, 2.9))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.8, 0.8, 1.25], wspace=0.3)
    a, b, c = (fig.add_subplot(gs[i]) for i in range(3))
    scheme(a, +1, C_CATION, 'R$_+$', 'IP$_v$', '+')
    a.set_ylim(-0.4, 5.6); a.set_ylabel('Energy')
    a.text(-2.9, 2.2, 'neutral', fontsize=7); a.text(0.9, 4.9, 'cation', color=C_CATION, fontsize=7)
    a.set_title('hole, λ$_+$', fontsize=8, loc='left')
    scheme(b, -1, C_ANION, 'R$_-$', 'EA$_v$', '-')
    b.set_xlim(-3.9, 3.0); b.set_ylim(-2.9, 3.1)
    b.text(0.25, 2.75, 'neutral', fontsize=7); b.text(-3.7, -0.9, 'anion', color=C_ANION, fontsize=7)
    b.set_title('electron, λ$_-$', fontsize=8, loc='left')
    xt, xl, x0 = [], [], 0.0
    for M in METALS:
        col = MC[M]
        for k, (key, lab) in enumerate((('lambda_plus', 'λ$_+$'), ('lambda_minus', 'λ$_-$'))):
            xx = x0 + 0.95 * k
            n, i = t3[M][key + '_neutral'], t3[M][key + '_ion']
            c.bar(xx, n, 0.8, color=col, edgecolor=col, lw=0.6)
            c.bar(xx, i, 0.8, bottom=n if i >= 0 else 0, color='white', edgecolor=col, hatch='/////', lw=0.6)
            tot = t3[M][key]
            c.text(xx, max(n, n + i, 0) + 0.01, '≈ 0' if abs(tot) < 0.005 else f'{tot:.2f}',
                   ha='center', va='bottom', fontsize=7)
            xt.append(xx); xl.append(lab)
        c.text(x0 + 0.475, 0.37, pgs.mlab(M), ha='center', fontsize=8, color=col)
        x0 += 2.4
    c.axhline(0, color='k', lw=0.6)
    c.set_xticks(xt); c.set_xticklabels(xl); c.tick_params(axis='x', length=0)
    c.set_ylim(-0.06, 0.42); c.set_ylabel('Reorganization energy (eV)')
    c.legend(handles=[Patch(facecolor='0.4', label='neutral relaxes'),
                      Patch(facecolor='white', edgecolor='0.4', hatch='/////', label='ion relaxes')],
             loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=2)
    letters((a, b, c))
    return fig


def figure7(data_dir, opt, t3):
    """3 x 3 absorption spectra: rows anion, neutral, cation; columns Be, Mg, Ca (eq 7)."""
    sig = 0.3 / (2 * np.sqrt(2 * np.log(2)))
    E = np.linspace(0, 6, 1200)
    rows = [(-1, 'anion', (2, 4)), (0, 'neutral', (1, 3)), (1, 'cation', (2, 4))]
    fig, axes = plt.subplots(3, 3, figsize=(7.2, 5.6), sharex=True, sharey=True)
    ymax = 0
    for i, (q, qn, mults) in enumerate(rows):
        for j, M in enumerate(METALS):
            ax, col = axes[i, j], MC[M]
            for m, ls in zip(mults, ('-', '--')):
                d = excited(data_dir, M, (q, m))
                g = np.exp(-(E[:, None] - d['E'][None]) ** 2 / (2 * sig ** 2)) / (sig * np.sqrt(2 * np.pi))
                eps = 28700 * (d['f'][None] * g).sum(1)                  # M^-1 cm^-1
                keep = E <= d['E'].max()                                  # stop at the highest computed state
                ax.plot(E[keep], eps[keep] / 1e4, color=col, ls=ls, lw=1.1, label=SPIN_NAME[m])
                ymax = max(ymax, eps.max() / 1e4)
            ax.legend(loc='upper left', fontsize=6.5, handlelength=1.8)
            if i == 0:
                ax.set_title(pgs.mlab(M), color=col, fontsize=8)
            if j == 0:
                ax.set_ylabel(f'{qn}\nε (10$^4$ M$^{{-1}}$cm$^{{-1}}$)')
            if i == 2:
                ax.set_xlabel('Excitation energy (eV)')
    axes[0, 0].set_xlim(0, 6); axes[0, 0].set_ylim(0, ymax * 1.08)
    for k, ax in enumerate(axes.ravel()):
        ax.text(-0.08, 1.04, 'abcdefghi'[k], transform=ax.transAxes, fontweight='bold', fontsize=9, ha='right')
    fig.subplots_adjust(hspace=0.18, wspace=0.12)
    return fig


def figure8(data_dir, opt, t3):
    """All 100 states of each form, coloured by p_M - h_M; near-degenerate states side by side."""
    W, FILL, lim = 0.80, 0.80, 60
    cmap = LinearSegmentedColormap.from_list('ct', ['#1f4e9b', '#7fa6d9', '#c8c8c8', '#e8a07a', '#b2182b'])
    norm = Normalize(-lim, lim)
    H = 4.31 + 0.75 + 0.34
    with plt.rc_context({'font.size': 10, 'axes.labelsize': 11, 'axes.titlesize': 12,
                         'xtick.labelsize': 10, 'ytick.labelsize': 10}):
        fig, axes = plt.subplots(1, 3, figsize=(7.2, H), sharey=True)
        for ax, M in zip(axes, METALS):
            for x, fm in enumerate(ORDER):
                d = excited(data_dir, M, fm)
                groups = []
                for i in np.argsort(d['E']):
                    if groups and d['E'][i] - d['E'][groups[-1][0]] <= TOL_DEG + 1e-12:
                        groups[-1].append(i)
                    else:
                        groups.append([i])
                for g in groups:
                    seg = W / len(g)
                    for k, i in enumerate(g):
                        x0 = x - W / 2 + k * seg + (1 - FILL) / 2 * seg
                        ax.hlines(d['E'][i], x0, x0 + FILL * seg, color=cmap(norm(d['ct'][i])), lw=0.9,
                                  zorder=3 if abs(d['ct'][i]) > 10 else 2)
            for xs in (1.5, 3.5):
                ax.axvline(xs, color='0.85', lw=0.6, zorder=0)
            ax.set_xticks(range(6))
            ax.set_xticklabels([SPIN[fm[1]] + ('*' if (M, fm) == ('Mg', (1, 2)) else '') for fm in ORDER])
            for x0, name in ((0.5, 'anion'), (2.5, 'neutral'), (4.5, 'cation')):
                ax.annotate(name, (x0, 0), xycoords=('data', 'axes fraction'), xytext=(0, -24),
                            textcoords='offset points', ha='center', va='top', fontsize=9.5)
            ax.tick_params(axis='x', length=0)
            ax.set_xlim(-0.55, 5.55); ax.set_ylim(0, 5.75)
            ax.set_title(pgs.mlab(M), loc='left')
        axes[0].set_ylabel('Excitation energy (eV)')
        b, t = 0.75 / H, 1 - 0.34 / H
        fig.subplots_adjust(left=0.075, right=0.865, bottom=b, top=t, wspace=0.06)
        cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=fig.add_axes([0.885, b, 0.015, t - b]))
        cb.set_ticks([-60, -40, -20, 0, 20, 40, 60]); cb.ax.tick_params(labelsize=9)
        cb.set_label('particle% − hole% on the metal\n← metal → cage          cage → metal →', fontsize=9.5)
    return fig


# ============================================================ Supporting Information
def figureS1(data_dir, opt, t3, same=0.01):
    """PBE: E(centered start) - E(broken-symmetry start) of every form (symmetric-log axis)."""
    w = 0.27
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    for k, M in enumerate(METALS):
        for i, fm in enumerate(ORDER):
            dE = (opt[M, fm, 'center']['E_Ha'] - opt[M, fm, 'md']['E_Ha']) * HA
            ax.bar(i + (k - 1) * w, dE, w * 0.9, color=MC[M], label=pgs.mlab(M) if i == 0 else None)
    ax.axhspan(-same, same, color='0.85', zorder=0, label=f'same minimum (|ΔE| < {same} eV)')
    ax.axhline(0, color='k', lw=0.8)
    ax.set_yscale('symlog', linthresh=same, linscale=0.6)
    ticks = [-0.03, -0.01, 0, 0.01, 0.03, 0.1, 0.3, 1]
    ax.set_yticks(ticks); ax.set_yticklabels([f'{v:g}'.replace('-', '−') for v in ticks])
    ax.set_ylim(-0.06, 2.5)
    ax.set_xticks(range(6))
    ax.set_xticklabels([f"q={'+' if fm[0] > 0 else ''}{fm[0]}\n{SPIN_NAME[fm[1]]}".replace('-', '−') for fm in ORDER])
    ax.tick_params(axis='x', length=0)
    ax.set_ylabel('E(centered) − E(broken sym.) (eV)')
    ax.legend(loc='upper left', ncol=2)
    return fig


def figureS2(data_dir, opt, t3):
    """PBE structures, lower-energy start of each form, metal offset under each cage."""
    fig, axes = plt.subplots(3, 6, figsize=(7.2, 4.3))
    for i, M in enumerate(METALS):
        for j, fm in enumerate(ORDER):
            ax = axes[i, j]
            sym, xyz = pgs.structure(data_dir, M, fm, pgs.pbe_lower(opt, M, fm))
            pgs.draw_cage(ax, sym, xyz, M)
            off = np.linalg.norm(xyz[sym == M][0] - xyz[sym == 'C'].mean(0))
            ax.text(0, -4.3, f'{off:.2f} Å', ha='center', va='top', fontsize=7)
            if i == 0:
                ax.set_title(pgs.FORM[fm][0].replace(' ', '\n'))
        axes[i, 0].text(-5.3, 0, pgs.mlab(M), rotation=90, ha='center', va='center', fontsize=8, color=MC[M],
                        fontweight='bold')
    fig.subplots_adjust(left=0.05, right=0.995, top=0.9, bottom=0.04, wspace=0.03, hspace=0.25)
    return fig


def figureS3(data_dir, opt, t3):
    return figure3(data_dir, opt, t3, func='pbe')


def figureS4(data_dir, opt, t3):
    return pgs.fig5(data_dir, opt, 'pbe')


# ---------------------------------------------------------------- Figure S5: orbital pictures
def read_cube(path):
    with open(path) as fh:
        L = fh.readlines()
    nat = int(L[2].split()[0]); org = np.array(L[2].split()[1:4], float)
    ax = [L[3 + i].split() for i in range(3)]
    n = [int(a[0]) for a in ax]; d = np.array([[float(x) for x in a[1:]] for a in ax])
    at = np.array([[float(x) for x in L[6 + i].split()] for i in range(nat)])
    data = np.array(' '.join(L[6 + nat:]).split(), float).reshape(n)
    return dict(Z=at[:, 0].astype(int), xyz=at[:, 2:5], org=org, d=d, n=n, data=data)


def mo_energies(log):
    """Orbital energies (eV) of the last SCF in a CP2K log: occupied and lowest unoccupied eigenvalues, spin 1."""
    txt = open(log, errors='replace').read()
    occ = txt.rsplit('Eigenvalues of the occupied subspace spin            1', 1)[1]
    vir = txt.rsplit('Lowest Eigenvalues of the unoccupied subspace spin            1', 1)[1]
    num = re.compile(r'^\s*(-?\d+\.\d+(?:\s+-?\d+\.\d+)*)\s*$')

    def block(t):
        vals, started = [], False
        for line in t.split('\n')[1:]:
            if set(line.strip()) <= {'-'} and not started:
                continue
            m = num.match(line)
            if not m:
                if started:
                    break
                continue
            started = True
            vals += [float(v) for v in m.group(1).split()]
        return vals
    e = block(occ) + block(vir)
    return {i + 1: v * HA for i, v in enumerate(e)}


def rot_to(v, target):
    v = v / np.linalg.norm(v); t = target / np.linalg.norm(target)
    c = np.dot(v, t); a = np.cross(v, t); s = np.linalg.norm(a)
    if s < 1e-8:
        return np.eye(3) if c > 0 else -np.eye(3)
    a /= s; Kx = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(np.arccos(c)) * Kx + (1 - c) * Kx @ Kx


def render_orbital(ax, cube, M, iso=0.02, R=None, light=(-0.4, 0.5, 0.75)):
    """Isosurfaces at +/- iso (red positive, blue negative) with painter's-algorithm depth order."""
    from skimage.measure import marching_cubes
    from scipy.ndimage import zoom
    zM = {'Be': 4, 'Mg': 12, 'Ca': 20}[M]
    d0 = np.diag(cube['d']); cen0 = cube['xyz'][cube['Z'] == 6].mean(0); half = 7.5 / BOHR
    lo = np.maximum(((cen0 - half - cube['org']) / d0).astype(int), 0)
    hi = np.minimum(((cen0 + half - cube['org']) / d0).astype(int) + 1, cube['n'])
    sub = cube['data'][lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]
    data = zoom(sub, 2, order=3); org = cube['org'] + lo * d0
    d = d0 * (sub.shape[0] - 1) / (data.shape[0] - 1)
    xyz = cube['xyz'] * BOHR; Z = cube['Z']; cen = xyz[Z == 6].mean(0)
    R = np.eye(3) if R is None else R
    light = np.array(light) / np.linalg.norm(light)
    polys, depth, cols = [], [], []
    for sgn, base in ((1, np.array([0.80, 0.15, 0.13])), (-1, np.array([0.13, 0.38, 0.75]))):
        try:
            v, f, nrm, _ = marching_cubes(sgn * data, level=iso, spacing=tuple(d * BOHR))
        except (ValueError, RuntimeError):
            continue
        v = (v + org * BOHR - cen) @ R.T; nrm = nrm @ R.T
        tri = v[f]; nn = nrm[f].mean(1); nn /= np.linalg.norm(nn, axis=1, keepdims=True) + 1e-12
        lam = np.clip(nn @ light, 0, 1)
        shade = (0.35 + 0.65 * lam)[:, None] * base[None] + 0.25 * (lam ** 20)[:, None]
        polys += list(tri[:, :, :2]); depth += list(tri[:, :, 2].mean(1)); cols += list(np.clip(shade, 0, 1))
    P = (xyz - cen) @ R.T; iC = np.where(Z == 6)[0]
    D = np.linalg.norm(P[iC, None] - P[None, iC], axis=2); a, b = np.where((D < 1.6) & (D > 0.5)); m = a < b
    for i, j in zip(iC[a[m]], iC[b[m]]):
        p, q = P[i], P[j]; dv = (q - p)[:2]; nv = np.array([-dv[1], dv[0]]) / (np.linalg.norm(dv) + 1e-9) * 0.045
        polys.append(np.array([p[:2] + nv, q[:2] + nv, q[:2] - nv, p[:2] - nv])); depth.append((p[2] + q[2]) / 2)
        g = 0.25 + 0.35 * (1 - (depth[-1] + 4) / 8); cols.append(np.array([g, g, g]))
    pm = P[np.where(Z == zM)[0][0]]; th = np.linspace(0, 2 * np.pi, 40); rr = 0.42
    for k, (r_, cc) in enumerate([(rr, 0.75), (rr * 0.6, 0.95)]):
        col = np.array(to_rgb(MC[M])) * cc + (0.25 if k else 0)
        polys.append(np.c_[pm[0] + r_ * np.cos(th) - (0.08 if k else 0), pm[1] + r_ * np.sin(th) + (0.08 if k else 0)])
        depth.append(pm[2] + 0.01 * k); cols.append(np.clip(col, 0, 1))
    o = np.argsort(depth)
    ax.add_collection(PolyCollection([polys[i] for i in o], facecolors=[cols[i] for i in o],
                                     edgecolors=[cols[i] for i in o], linewidths=0.12, antialiased=True))
    ax.set_xlim(-5.2, 5.2); ax.set_ylim(-5.2, 5.2); ax.set_aspect('equal'); ax.axis('off')


def figureS5(data_dir, opt, t3, cube_root=None):
    """HOMO-5 to LUMO+2 of the three neutral singlets (CAM-B3LYP cube files of step 7)."""
    cube_root = cube_root or os.path.join(ROOT, '7_orbital_cubes')
    homo = {'Be': 122, 'Mg': 125, 'Ca': 125}
    special = {'Be': {117: 'Be 2s'}, 'Mg': {125: 'Mg 3s'}, 'Ca': {125: 't$_{1u}$', 128: 't$_{1g}$'}}
    fig, axs = plt.subplots(9, 3, figsize=(7.2, 9.6), gridspec_kw=dict(hspace=0.05, wspace=0.0))
    for j, M in enumerate(METALS):
        d = os.path.join(cube_root, f'{M.lower()}_c60', f'{M}C60_q0_m1')
        E = mo_energies(os.path.join(d, 'mo.log'))
        R = None
        if M == 'Ca':       # turn Ca@C60 so that Ca sits below the cage centre
            c = read_cube(os.path.join(d, f'mo-WFN_{homo[M]:05d}_1-1_0.cube')); x = c['xyz'] * BOHR
            R = rot_to(x[c['Z'] == 20][0] - x[c['Z'] == 6].mean(0), np.array([0, -1.0, 0.25]))
        for r, i in enumerate(range(homo[M] + 3, homo[M] - 6, -1)):
            a = axs[r, j]
            render_orbital(a, read_cube(os.path.join(d, f'mo-WFN_{i:05d}_1-1_0.cube')), M, R=R)
            h = homo[M]
            name = 'HOMO' if i == h else (f'HOMO−{h - i}' if i < h else ('LUMO' if i == h + 1 else f'LUMO+{i - h - 1}'))
            char = special[M].get(i) or ('h$_u$' if i <= h else 't$_{1u}$')
            a.text(1.0, 0.5, f'{name}  {char}\n{E[i]:.2f} eV'.replace('-', '−'), transform=a.transAxes, fontsize=7,
                   va='center', ha='left', linespacing=1.3)
            p = a.get_position(); a.set_position([p.x0 - 0.06, p.y0, p.width, p.height])
        axs[0, j].set_title(pgs.mlab(M), fontsize=9, pad=4, x=0.75)
    return fig


# ---------------------------------------------------------------- Figure S6: orbital energy levels
def orbital_channels(M, fm):
    """Per spin channel: orbital energies (eV), occupations and metal weight from the step-5 PDOS files."""
    P = cp.load_pdos(form_dir('5_TDDFT_excited_states', M, fm))
    out = {}
    for spin, kinds in P['pdos'].items():
        wC, wM = kinds['C']['proj'].sum(1), kinds[M]['proj'].sum(1)
        out[spin if P['open_shell'] else 'R'] = dict(e=kinds['C']['e'], occ=kinds['C']['occ'], fM=wM / (wC + wM))
    return out


def pick_levels(v):
    """Five h_u and three t1u cage orbitals, every occupied metal valence orbital, the lowest empty metal orbital."""
    e, occ, f = v['e'], v['occ'], v['fM']
    cage = [i for i in np.argsort(e) if f[i] < 0.3]
    met = [i for i in np.argsort(e) if f[i] >= 0.3 and e[i] > -15]
    mocc = [i for i in met if occ[i] > 0.5]; memp = [i for i in met if occ[i] <= 0.5][:1]
    return sorted(cage[115:120] + cage[120:123] + mocc + memp, key=lambda i: e[i])


def spin_arrow(ax, x, y, up, col, xoff=0.0, L=4.4):
    hi = mtrans.offset_copy(ax.transData, fig=ax.figure, x=xoff, y=L, units='points')
    lo = mtrans.offset_copy(ax.transData, fig=ax.figure, x=xoff, y=-L, units='points')
    head, tail = (hi, lo) if up else (lo, hi)
    ax.annotate('', xy=(x, y), xycoords=head, xytext=(x, y), textcoords=tail, annotation_clip=False,
                arrowprops=dict(arrowstyle='-|>,head_length=0.32,head_width=0.15', lw=0.6, color=col, shrinkA=0, shrinkB=0))


def level_column(ax, xc, w, v, M, mode, thr=0.4, segmax=0.3):
    e, occ, f = v['e'], v['occ'], v['fM']
    groups = []
    for i in pick_levels(v):
        if groups and e[i] - e[groups[-1][-1]] < thr:
            groups[-1].append(i)
        else:
            groups.append([i])
    for g in groups:
        seg = min(w / len(g), segmax); xs = xc - len(g) * seg / 2
        for k, i in enumerate(g):
            x0 = xs + k * seg + 0.1 * seg; x1 = x0 + 0.8 * seg; xm = (x0 + x1) / 2
            col = MC[M] if f[i] >= 0.3 else 'black'
            if occ[i] > 0.5:
                ax.plot([x0, x1], [e[i]] * 2, color=col, lw=1.1, solid_capstyle='butt')
                if mode == 'R':
                    spin_arrow(ax, xm, e[i], True, col, xoff=-1.7); spin_arrow(ax, xm, e[i], False, col, xoff=1.7)
                else:
                    spin_arrow(ax, xm, e[i], mode == 'A', col)
            else:
                ax.plot([x0, x1], [e[i]] * 2, color=col, lw=0.8, ls=(0, (2, 1)), alpha=0.8)


def figureS6(data_dir, opt, t3, span=12.5):
    names = {-1: ('Anion', (2, 4)), 0: ('Neutral', (1, 3)), 1: ('Cation', (2, 4))}
    fig, axs = plt.subplots(3, 3, figsize=(7.2, 8.6), gridspec_kw=dict(wspace=0.38, hspace=0.32))
    for r, M in enumerate(METALS):
        for j, q in enumerate((-1, 0, 1)):
            a = axs[r, j]; w = 0.46
            for x, m in enumerate(names[q][1]):
                ch = orbital_channels(M, (q, m))
                if 'R' in ch:
                    level_column(a, x, 2 * w + 0.06, ch['R'], M, 'R')
                else:
                    for dx, s, t, md in ((-w / 2 - 0.03, 'ALPHA', 'α', 'A'), (w / 2 + 0.03, 'BETA', 'β', 'B')):
                        level_column(a, x + dx, w, ch[s], M, md)
                        a.text(x + dx, 0.01, t, transform=a.get_xaxis_transform(), ha='center', va='bottom',
                               fontsize=7, color='0.35')
            lo = min(v['e'][pick_levels(v)].min() for m in names[q][1]
                     for v in orbital_channels(M, (q, m)).values()) - 1.4
            a.set_ylim(lo, lo + span); a.set_xlim(-0.56, 1.56)
            a.set_xticks([0, 1]); a.set_xticklabels([SPIN_NAME[m] for m in names[q][1]])
            if r == 0:
                a.set_title(names[q][0], fontsize=9)
            if j == 0:
                a.set_ylabel(f'{pgs.mlab(M)}\nOrbital energy (eV)')
            a.text(-0.3, 1.02, 'abcdefghi'[3 * r + j], transform=a.transAxes, fontweight='bold', fontsize=9)
    return fig


# ---------------------------------------------------------------- Figure S7: adiabatic IP, EA, gap
def figureS7(data_dir, opt, t3):
    """PBE (each start): lowest spin state of each charge at its own geometry. CAM-B3LYP: Table 3."""
    spins = {1: (2, 4), 0: (1, 3), -1: (2, 4)}
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    sets = [('center', 'PBE, centered start', 'o', '--'), ('md', 'PBE, broken-symmetry start', 's', ':'),
            ('cam', 'CAM-B3LYP', '*', '-')]
    for s, lab, mk, ls in sets:
        vals = {'IP': [], 'EA': [], 'gap': []}
        for M in METALS:
            if s == 'cam':
                ip, ea = t3[M]['IP_adiabatic'], t3[M]['EA_adiabatic']
            else:
                low = {q: min(opt[M, (q, m), s]['E_Ha'] for m in spins[q]) for q in (1, 0, -1)}
                ip, ea = (low[1] - low[0]) * HA, (low[0] - low[-1]) * HA
            vals['IP'].append(ip); vals['EA'].append(ea); vals['gap'].append(ip - ea)
        for key, col in (('IP', 'black'), ('EA', '#8b1e3f'), ('gap', '#1f4e9b')):
            ax.plot(range(3), vals[key], ls=ls, marker=mk, ms=6, lw=1.3, color=col,
                    mfc='white' if mk != '*' else col, label=f'{key}, {lab}')
    ax.set_xticks(range(3)); ax.set_xticklabels([pgs.mlab(M) for M in METALS])
    ax.set_ylabel('Energy (eV)'); ax.set_xlim(-0.3, 2.3)
    ax.legend(fontsize=6.5, ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.12))
    return fig


# ---------------------------------------------------------------- Figure S8: PDOS
def pdos_metal(M, window=(-6.0, 6.0), fwhm=0.2, scale=10):
    order = [(0, 1), (0, 3), (1, 2), (1, 4), (-1, 2), (-1, 4)]
    grid = np.linspace(*window, 2000)
    fig, axes = plt.subplots(3, 2, figsize=(7.2, 5.6), sharex=True)
    for i, (fm, ax) in enumerate(zip(order, axes.ravel())):
        P = cp.load_pdos(form_dir('5_TDDFT_excited_states', M, fm))
        for spin, sign in (('ALPHA', 1), ('BETA', -1)):
            if spin not in P['pdos']:
                continue
            total = np.zeros_like(grid)
            for kind, dd in P['pdos'][spin].items():
                dk = dos(dd['e'] - P['homo'], dd['proj'].sum(axis=1), grid, fwhm); total += dk
                if kind == 'C':
                    ax.fill_between(grid, 0, sign * dk, color='dimgray', alpha=0.35, label='C' if sign > 0 else None)
                else:
                    ax.plot(grid, sign * scale * dk, color=MC[M], lw=1.5,
                            label=f'{kind} ×{scale}' if sign > 0 else None)
            ax.plot(grid, sign * total, color='black', lw=0.5, label='Total' if sign > 0 else None)
        ax.axvline(0, color='k', ls='--', lw=0.5, label='HOMO' if i == 0 else None)
        ax.axvline(P['lumo'] - P['homo'], color='k', ls=':', lw=1.8, label='LUMO' if i == 0 else None)
        if P['open_shell']:
            ax.axhline(0, color='k', lw=0.6)
        ax.set_xlim(*window)
        ax.set_title(f"{pgs.mlab(M)} {pgs.FORM[fm][0]}")
        if i % 2 == 0:
            ax.set_ylabel('DOS (states/eV)')
        if i >= 4:
            ax.set_xlabel('E − E$_{HOMO}$ (eV)')
        if i == 0:
            ax.legend(loc='upper left', fontsize=6)
    fig.tight_layout()
    return fig


def figureS8a(data_dir, opt, t3):
    return pdos_metal('Be')


def figureS8b(data_dir, opt, t3):
    return pdos_metal('Mg')


def figureS8c(data_dir, opt, t3):
    return pdos_metal('Ca')


FIGURES = ['Figure1', 'Figure2', 'Figure3', 'Figure4', 'Figure5', 'Figure6', 'Figure7', 'Figure8',
           'FigureS1', 'FigureS2', 'FigureS3', 'FigureS4', 'FigureS5', 'FigureS6', 'FigureS7',
           'FigureS8a', 'FigureS8b', 'FigureS8c']

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', default=os.path.join(ROOT, '6_analysis', 'data'))
    ap.add_argument('--out', default=os.path.join(ROOT, '6_analysis', 'figures'))
    ap.add_argument('--cubes', default=os.path.join(ROOT, '7_orbital_cubes'))
    ap.add_argument('--only', nargs='*', default=FIGURES)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    opt, t3 = pgs.load(args.data)
    for name in args.only:
        func = globals()['figure' + name[6:]]
        try:
            fig = func(args.data, opt, t3, args.cubes) if name == 'FigureS5' else func(args.data, opt, t3)
        except (ImportError, FileNotFoundError, IndexError) as err:
            print(f'skipped {name}: {err}')
            continue
        fig.savefig(os.path.join(args.out, name + '.png'), dpi=DPI)
        plt.close(fig)
        print('saved', name + '.png')
