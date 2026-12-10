#!/usr/bin/env python
"""Ground-state figures of the paper (Figures 1-7), the PBE isomers (Figure S1) and the PBE versions of
Figures 4 and 5, redrawn from 6_analysis/data (run make_tables.py first).

    python 6_analysis/scripts/plot_ground_state.py

Written to 6_analysis/figures/:
    fig1_energy_diagram.png      Delta E of all forms, PBE (centered and broken-symmetry starts) and CAM-B3LYP (Table 1)
    fig2_structures.png          CAM-B3LYP structures, a pentagon toward the reader, metal displaced to the right
    fig3_metal_offsets.png       metal offset from the cage center, PBE (both starts) and CAM-B3LYP
    fig4_mc_distances.png        metal-carbon distance distributions, CAM-B3LYP (sigma = 0.03 A)
    fig5_cc_bonds.png            C-C bond-length distributions, CAM-B3LYP (sigma = 0.004 A)
    fig6_charge_spin_offset.png  Mulliken charge, |spin| on the metal and metal offset, CAM-B3LYP (Table 2)
    fig7_reorganization.png      (a) four-point scheme, (b) hole and electron reorganization energies (Table 3)
    figS1_pbe_isomers.png        PBE forms whose two starts end in different minima (|Delta E| >= 0.01 eV)
    figS_mc_distances_PBE.png, figS_cc_bonds_PBE.png   Figures 4 and 5 for PBE (lower of the two starts)
and to 6_analysis/data/:
    cc_bonds.csv                 mean and spread of the 6-6 and 5-6 bond lengths of every form

The Mg cation doublet is taken at the neutral-singlet geometry R0 everywhere (paper, Section 3.4).
Requirements: numpy, matplotlib.
"""
import argparse, csv, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
HA = 27.211386
METALS = ['Be', 'Mg', 'Ca']
METAL_COLOR = {'Be': '#2A78D6', 'Mg': '#EB6834', 'Ca': '#1BAF7A'}
# colours of the energy diagram, offset and charge figures: low and high spin in different hues
FORM = {(0, 1): ('neutral singlet', 'black'), (0, 3): ('neutral triplet', '#8e44ad'),
        (1, 2): ('cation doublet', '#c0392b'), (1, 4): ('cation quartet', '#f39c12'),
        (-1, 2): ('anion doublet', '#1f5fbf'), (-1, 4): ('anion quartet', '#27ae60')}
ORDER = [(-1, 2), (-1, 4), (0, 1), (0, 3), (1, 2), (1, 4)]
SPIN_LETTER = {1: 'S', 2: 'D', 3: 'T', 4: 'Q'}
CHARGE_NAME = {-1: 'anion', 0: 'neutral', 1: 'cation'}
SIG_MC, SIG_CC, BOND = 0.03, 0.004, 1.65            # Angstrom

plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8, 'legend.fontsize': 7,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': False,
                     'axes.spines.right': False, 'legend.frameon': False, 'savefig.dpi': 400,
                     'savefig.bbox': 'tight', 'hatch.linewidth': 0.8})
mlab = lambda M: f'{M}@C$_{{60}}$'


# ----------------------------------------------------------------------------- data
def load(data_dir):
    rows = list(csv.DictReader(open(os.path.join(data_dir, 'optimizations.csv'))))
    for r in rows:
        r['charge'], r['mult'] = int(r['charge']), int(r['mult'])
        for k in ('E_Ha', 'offset_A', 'min_MC_A', 'q_metal', 'spin_metal'):
            r[k] = float(r[k]) if r[k] else None
    opt = {}
    for r in rows:
        meth = {'centered': 'center', 'broken_symmetry': 'md'}.get(r['start'], 'cam')
        opt[r['metal'], (r['charge'], r['mult']), meth] = r
    t3 = {r['metal']: {k: float(v) for k, v in r.items() if k != 'metal'}
          for r in csv.DictReader(open(os.path.join(data_dir, 'table3_ip_ea.csv')))}
    return opt, t3


def read_xyz(path):
    L = open(path).read().rstrip('\n').split('\n'); n = int(L[0])
    return np.array([l.split()[0] for l in L[2:2 + n]]), np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])


def structure(data_dir, M, fm, meth):
    form = f'{M}C60_q{fm[0]}_m{fm[1]}'
    fn = f'CAM_{form}.xyz' if meth == 'cam' else f'PBE_{form}_{meth}.xyz'
    return read_xyz(os.path.join(data_dir, 'structures', fn))


def pbe_lower(opt, M, fm):
    return min(('center', 'md'), key=lambda s: opt[M, fm, s]['E_Ha'])


def pentagons(C):
    d = np.linalg.norm(C[:, None] - C[None], axis=2)
    nb = [set(np.where((d[i] > 0.1) & (d[i] < BOND))[0]) for i in range(len(C))]
    rings = set()
    def walk(p):
        if len(p) == 5:
            if p[0] in nb[p[-1]]:
                rings.add(frozenset(p))
            return
        for j in nb[p[-1]]:
            if j not in p:
                walk(p + [j])
    for i in range(len(C)):
        walk([i])
    return [sorted(r) for r in rings]


def bonds(C):
    """6-6 and 5-6 bond lengths (5-6 bonds belong to a pentagon)."""
    d = np.linalg.norm(C[:, None] - C[None], axis=2)
    in_pent = {frozenset((r[a], r[b])) for r in pentagons(C) for a in range(5) for b in range(5) if d[r[a], r[b]] < BOND and a != b}
    b56, b66 = [], []
    for i in range(60):
        for j in range(i + 1, 60):
            if d[i, j] < BOND:
                (b56 if frozenset((i, j)) in in_pent else b66).append(d[i, j])
    return np.array(b66), np.array(b56)


def rotation(a, b):
    a = a / np.linalg.norm(a); b = b / np.linalg.norm(b); c = np.dot(a, b)
    if c > 1 - 1e-12:
        return np.eye(3)
    if c < -1 + 1e-12:
        p = np.cross(a, [1, 0, 0] if abs(a[0]) < 0.9 else [0, 1, 0]); p /= np.linalg.norm(p)
        return 2 * np.outer(p, p) - np.eye(3)
    k = np.cross(a, b); s = np.linalg.norm(k); k /= s
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + s * K + (1 - c) * K @ K


def align(sym, xyz, M):
    """Cage center at the origin, a pentagon toward the viewer (+z), the metal displaced to the right (+x)."""
    xyz = xyz - xyz[sym == 'C'].mean(axis=0)
    C = xyz[sym == 'C']; v = xyz[sym == M][0]
    rings = pentagons(C)
    normals = [C[r].mean(axis=0) / np.linalg.norm(C[r].mean(axis=0)) for r in rings]
    off = np.linalg.norm(v) > 0.05
    k = int(np.argmin([abs(np.dot(n, v / np.linalg.norm(v))) for n in normals])) if off else 0
    xyz = xyz @ rotation(normals[k], np.array([0.0, 0.0, 1.0])).T
    Cz = xyz[sym == 'C']; m_ang = np.arctan2(*xyz[sym == M][0][[1, 0]])
    best = None
    for i in rings[k]:
        ang = np.pi / 2 - np.arctan2(Cz[i, 1], Cz[i, 0])
        dev = abs((m_ang + ang + np.pi) % (2 * np.pi) - np.pi) if off else 0
        if best is None or dev < best[0]:
            best = (dev, ang)
    a = best[1]
    R2 = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    return xyz @ R2.T


def draw_cage(ax, sym, xyz, M, marker=40):
    y = align(sym, xyz, M); C = y[sym == 'C']; m = y[sym == M][0]
    d = np.linalg.norm(C[:, None] - C[None], axis=2); zmin, zmax = C[:, 2].min(), C[:, 2].max()
    for p in range(60):
        for q in range(p + 1, 60):
            if d[p, q] < BOND:
                w = ((C[p, 2] + C[q, 2]) / 2 - zmin) / (zmax - zmin)      # front half darker
                ax.plot(C[[p, q], 0], C[[p, q], 1], color=(0.15, 0.15, 0.4), lw=0.25 + 0.6 * w, alpha=0.25 + 0.65 * w)
    ax.plot(0, 0, '+', color='k', ms=4, mew=0.8, zorder=5)
    ax.scatter(m[0], m[1], s=marker, color=METAL_COLOR[M], edgecolor='k', lw=0.5, zorder=6)
    ax.set_aspect('equal'); ax.set_xlim(-4.2, 4.2); ax.set_ylim(-4.2, 4.2); ax.axis('off')


def gauss(x, centers, sig):
    return np.exp(-0.5 * ((x[:, None] - np.asarray(centers)[None]) / sig) ** 2).sum(1) / (sig * np.sqrt(2 * np.pi))


def charge_axis(ax):
    """x axis of the per-form bar charts: spin letters, charge names under each pair, separators."""
    ax.set_xticks(range(6)); ax.set_xticklabels([SPIN_LETTER[fm[1]] for fm in ORDER]); ax.tick_params(axis='x', length=0)
    for k, q in enumerate((-1, 0, 1)):
        ax.text(2 * k + 0.5, -0.2, CHARGE_NAME[q], transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=7)
    for k in (1, 2):
        ax.axvline(2 * k - 0.5, color='0.7', lw=0.6, zorder=0)
    ax.set_xlim(-0.6, 5.6)


# ----------------------------------------------------------------------------- figures
def fig1(opt):
    meths = [('PBE\nC', 'center'), ('PBE\nBS', 'md'), ('CAM-\nB3LYP', 'cam')]
    X, HALF, SAME = [0.0, 1.3, 2.6], 0.32, 0.01
    E = {}
    for M in METALS:
        ref = {'pbe': min(opt[M, (0, 1), s]['E_Ha'] for s in ('center', 'md')), 'cam': opt[M, (0, 1), 'cam']['E_Ha']}
        for fm in FORM:
            for _, s in meths:
                E[M, fm, s] = (opt[M, fm, s]['E_Ha'] - ref['cam' if s == 'cam' else 'pbe']) * HA
    lims = {}
    for q in (1, 0, -1):
        v = [e for (M, fm, s), e in E.items() if fm[0] == q]
        lims[q] = (min(v) - 0.45, max(v) + 0.5)
    fig = plt.figure(figsize=(7.2, 6.2))
    gs = fig.add_gridspec(3, 3, height_ratios=[lims[q][1] - lims[q][0] for q in (1, 0, -1)], hspace=0.08, wspace=0.06)
    for ci, M in enumerate(METALS):
        for ri, q in enumerate((1, 0, -1)):
            ax = fig.add_subplot(gs[ri, ci]); spins = sorted(m for (qq, m) in FORM if qq == q)
            for xi, (_, s) in enumerate(meths):
                lev = sorted((E[M, (q, m), s], m) for m in spins)
                for k, (e, m) in enumerate(lev):
                    ax.hlines(e, X[xi] - HALF, X[xi] + HALF, color=FORM[q, m][1], lw=2.5,
                              linestyles=(0, (3, 1.2)) if s == 'md' else 'solid')
                    up = k == len(lev) - 1
                    ax.annotate(f'{e:+.2f}'.replace('-', '−'), (X[xi], e), xytext=(0, 2 if up else -2),
                                textcoords='offset points', ha='center', va='bottom' if up else 'top', fontsize=6.5)
            for m in spins:                       # line joining the two PBE starts
                a, b = E[M, (q, m), 'center'], E[M, (q, m), 'md']
                ax.plot([X[0] + HALF, X[1] - HALF], [a, b], color=FORM[q, m][1], lw=0.6, ls='-' if abs(a - b) > SAME else ':')
            ax.set_ylim(*lims[q]); ax.set_xlim(X[0] - 0.75, X[-1] + 0.75)
            ax.tick_params(axis='y', labelleft=ci == 0); ax.set_xticks(X)
            ax.set_xticklabels([l for l, _ in meths] if ri == 2 else []); ax.tick_params(axis='x', length=0)
            for sp in ax.spines.values():
                sp.set_visible(True)
            if ri == 0:
                ax.set_title(mlab(M))
            if ci == 0:
                ax.set_ylabel(CHARGE_NAME[q])
    fig.supylabel('E − E(neutral singlet) (eV)', fontsize=8, x=0.005)
    fig.legend(handles=[Line2D([], [], color=c, lw=2.5, label=l) for l, c in FORM.values()], loc='lower center', ncol=3,
               bbox_to_anchor=(0.5, 0.045))
    fig.legend(handles=[Line2D([], [], color='0.3', lw=2.5, label='centered start (C) / CAM-B3LYP'),
                        Line2D([], [], color='0.3', lw=2.5, ls=(0, (3, 1.2)), label='broken-symmetry start (BS)'),
                        Line2D([], [], color='0.3', lw=0.6, label='different minima'),
                        Line2D([], [], color='0.3', lw=0.6, ls=':', label='same minimum')],
               loc='lower center', ncol=4, bbox_to_anchor=(0.5, -0.005))
    fig.subplots_adjust(bottom=0.17, top=0.95, left=0.11, right=0.99)
    return fig


def fig2(data_dir):
    fig, axes = plt.subplots(3, 6, figsize=(7.2, 4.3))
    for i, M in enumerate(METALS):
        for j, fm in enumerate(ORDER):
            ax = axes[i, j]; sym, xyz = structure(data_dir, M, fm, 'cam'); draw_cage(ax, sym, xyz, M)
            C = xyz[sym == 'C']; off = np.linalg.norm(xyz[sym == M][0] - C.mean(0))
            ax.text(0, -4.3, f'{off:.2f} Å', ha='center', va='top', fontsize=7)
            if i == 0:
                ax.set_title(FORM[fm][0].replace(' ', '\n'))
        axes[i, 0].text(-5.3, 0, mlab(M), rotation=90, ha='center', va='center', fontsize=8, color=METAL_COLOR[M],
                        fontweight='bold')
    fig.subplots_adjust(left=0.05, right=0.995, top=0.9, bottom=0.04, wspace=0.03, hspace=0.25)
    return fig


def fig3(opt):
    W, SHIFT = 0.27, {'center': -0.27, 'md': 0.0, 'cam': 0.27}
    ymax = max(opt[M, fm, s]['offset_A'] for M in METALS for fm in ORDER for s in SHIFT)
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
    for ax, M in zip(axes, METALS):
        for i, fm in enumerate(ORDER):
            col = FORM[fm][1]
            for s, dx in SHIFT.items():
                v = opt[M, fm, s]['offset_A']
                kw = dict(facecolor=col if s == 'cam' else 'white', edgecolor=col, linewidth=0.8)
                ax.bar(i + dx, v, W, hatch='/////' if s == 'md' else None, **kw)
        ax.set_ylim(0, ymax * 1.08); charge_axis(ax); ax.set_title(mlab(M))
    axes[0].set_ylabel('Metal offset (Å)')
    fig.legend(handles=[Patch(facecolor='white', edgecolor='0.25', label='PBE, centered start'),
                        Patch(facecolor='white', edgecolor='0.25', hatch='/////', label='PBE, broken-symmetry start'),
                        Patch(facecolor='0.25', edgecolor='0.25', label='CAM-B3LYP')], loc='lower center', ncol=3,
               bbox_to_anchor=(0.5, -0.02))
    fig.subplots_adjust(bottom=0.3, wspace=0.06)
    return fig


def fig4(data_dir, opt, func='cam'):
    order = [(0, 1), (1, 2), (-1, 2), (0, 3), (1, 4), (-1, 4)]
    r = np.linspace(1.5, 5.6, 1500)
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.2), sharex=True)
    for ax, fm in zip(axes.ravel(), order):
        for M in METALS:
            s = 'cam' if func == 'cam' else pbe_lower(opt, M, fm)
            sym, xyz = structure(data_dir, M, fm, s)
            d = np.linalg.norm(xyz[sym == 'C'] - xyz[sym == M][0], axis=1)
            ax.plot(r, gauss(r, d, SIG_MC), color=METAL_COLOR[M], lw=0.9, label=mlab(M))
        ax.set_title(FORM[fm][0]); ax.set_ylim(bottom=0); ax.set_xlim(r[0], r[-1])
    for ax in axes[:, 0]:
        ax.set_ylabel('C atoms per Å')
    for ax in axes[1]:
        ax.set_xlabel('Metal–C distance (Å)')
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=3, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(hspace=0.3, wspace=0.25, bottom=0.15)
    return fig


def fig5(data_dir, opt, func='cam', table=None):
    b = np.linspace(1.355, 1.49, 1200)
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.6), sharey=True)
    for ax, M in zip(axes, METALS):
        for k, fm in enumerate(ORDER[::-1]):
            s = 'cam' if func == 'cam' else pbe_lower(opt, M, fm)
            sym, xyz = structure(data_dir, M, fm, s)
            b66, b56 = bonds(xyz[sym == 'C'])
            if table is not None:
                table.append([M, fm[0], fm[1], 'CAM-B3LYP' if func == 'cam' else f'PBE ({s})', len(b66), f'{b66.mean():.4f}',
                              f'{b66.std():.4f}', len(b56), f'{b56.mean():.4f}', f'{b56.std():.4f}'])
            y = gauss(b, np.r_[b66, b56], SIG_CC); y = 0.85 * y / y.max()
            ax.fill_between(b, k, k + y, color=METAL_COLOR[M], alpha=0.35, lw=0); ax.plot(b, k + y, color=METAL_COLOR[M], lw=0.8)
        ax.set_title(mlab(M), color=METAL_COLOR[M]); ax.set_xlim(1.355, 1.49); ax.set_ylim(0, 6.45)
        ax.set_xlabel('C–C bond length (Å)'); ax.set_yticks([])
        for xx, t in ((1.383, '6-6'), (1.450, '5-6')):
            ax.text(xx, 6.12, t, ha='center', fontsize=7)
        ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0)
    axes[0].set_yticks([k + 0.3 for k in range(6)]); axes[0].set_yticklabels([FORM[fm][0] for fm in ORDER[::-1]])
    fig.subplots_adjust(wspace=0.06)
    return fig


def fig6(opt):
    rows = [('q_metal', 'q(M) (|e|)'), ('spin_metal', '|spin on M|'), ('offset_A', 'Metal offset (Å)')]
    fig, axes = plt.subplots(3, 3, figsize=(7.2, 5.0), sharey='row')
    for j, M in enumerate(METALS):
        for i, (k, lab) in enumerate(rows):
            ax = axes[i, j]
            for x, fm in enumerate(ORDER):
                v = opt[M, fm, 'cam'][k]; v = abs(v) if k == 'spin_metal' else v
                ax.bar(x, v, 0.75, color=FORM[fm][1], edgecolor='0.3', lw=0.4)
            if i == 2:
                charge_axis(ax)
            else:
                ax.set_xticks([]); ax.set_xlim(-0.6, 5.6)
                for kk in (1, 2):
                    ax.axvline(2 * kk - 0.5, color='0.7', lw=0.6, zorder=0)
            if i == 0:
                ax.set_title(mlab(M))
            if j == 0:
                ax.set_ylabel(lab)
    for i, (k, _) in enumerate(rows):
        top = max(abs(opt[M, fm, 'cam'][k]) for M in METALS for fm in ORDER)
        axes[i, 0].set_ylim(0, 1.1 * top)
    fig.subplots_adjust(hspace=0.12, wspace=0.08, bottom=0.12)
    return fig


def fig7(t3):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(width_ratios=[1, 1.15]))
    # (a) schematic: neutral and cation parabolas (illustration, not data)
    x = np.linspace(-1.6, 3.6, 300); R0, Rp = 0.0, 1.6
    E0 = 0.35 * (x - R0) ** 2; Ep = 0.35 * (x - Rp) ** 2 + 2.4
    a.plot(x, E0, color='black', lw=1.0); a.plot(x, Ep, color='#c0392b', lw=1.0)
    e0p = 0.35 * (R0 - Rp) ** 2 + 2.4; ep0 = 0.35 * (Rp - R0) ** 2
    a.annotate('', (R0, e0p), (R0, 0), arrowprops=dict(arrowstyle='->', color='navy', lw=0.9))
    a.text(R0 + 0.08, 1.4, 'IP$_{vert}$', color='navy', fontsize=7)
    a.plot([R0 - 0.35, Rp + 0.3], [2.4, 2.4], color='#c0392b', ls='--', lw=0.5)
    a.annotate('', (R0 - 0.2, 2.4), (R0 - 0.2, e0p), arrowprops=dict(arrowstyle='<->', color='#c0392b', lw=0.8))
    a.text(R0 - 0.3, (2.4 + e0p) / 2, '$\\lambda_{ion}$', color='#c0392b', ha='right', va='center', fontsize=7)
    a.plot([R0, Rp + 0.3], [0, 0], color='k', ls='--', lw=0.5)
    a.annotate('', (Rp + 0.15, 0), (Rp + 0.15, ep0), arrowprops=dict(arrowstyle='<->', color='0.3', lw=0.8))
    a.text(Rp + 0.25, ep0 / 2, '$\\lambda_{neutral}$', color='0.3', va='center', fontsize=7)
    a.scatter([R0, Rp], [0, 2.4], color=['black', '#c0392b'], s=10, zorder=5)
    a.text(-1.5, 1.2, 'neutral, E$_0$', fontsize=7); a.text(1.9, 4.6, 'cation, E$_+$', color='#c0392b', fontsize=7)
    a.set_xticks([R0, Rp]); a.set_xticklabels(['R$_0$', 'R$_+$']); a.set_yticks([]); a.set_ylabel('Energy')
    a.set_xlim(-1.6, 3.6); a.set_ylim(-0.3, 5.2)
    # (b) data, Table 3
    xt, xl, x0 = [], [], 0.0
    for M in METALS:
        c = METAL_COLOR[M]
        for k, (key, lab) in enumerate((('lambda_plus', 'λ$_+$\nhole'), ('lambda_minus', 'λ$_-$\nelectron'))):
            xx = x0 + 0.95 * k; n, i = t3[M][key + '_neutral'], t3[M][key + '_ion']
            b.bar(xx, n, 0.8, color=c, edgecolor=c, lw=0.6)
            b.bar(xx, i, 0.8, bottom=n if i >= 0 else 0, color='white', edgecolor=c, hatch='/////', lw=0.6)
            tot = t3[M][key]
            b.text(xx, max(n, n + i, 0) + 0.01, '≈ 0' if abs(tot) < 0.005 else f'{tot:.2f}', ha='center', va='bottom',
                   fontsize=7, fontweight='bold')
            xt.append(xx); xl.append(lab)
        b.text(x0 + 0.475, 0.385, mlab(M), ha='center', fontsize=8, fontweight='bold', color=c)
        x0 += 2.6
    b.axhline(0, color='k', lw=0.6); b.set_xticks(xt); b.set_xticklabels(xl); b.tick_params(axis='x', length=0)
    b.set_ylim(-0.06, 0.42); b.set_ylabel('Reorganization energy (eV)')
    b.legend(handles=[Patch(facecolor='0.4', label='neutral relaxes'), Patch(facecolor='white', edgecolor='0.4', hatch='/////',
                      label='ion relaxes')], loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=2)
    for ax, t in ((a, 'a'), (b, 'b')):
        ax.text(-0.1, 1.04, t, transform=ax.transAxes, fontweight='bold', fontsize=9)
    fig.subplots_adjust(wspace=0.28)
    return fig


def figS1(data_dir, opt, same=0.01):
    pairs = [(M, fm) for M in METALS for fm in ORDER
             if abs(opt[M, fm, 'center']['E_Ha'] - opt[M, fm, 'md']['E_Ha']) * HA >= same]
    fig, axes = plt.subplots(2, len(pairs), figsize=(7.2, 3.8), squeeze=False)
    for j, (M, fm) in enumerate(pairs):
        low = min(opt[M, fm, s]['E_Ha'] for s in ('center', 'md'))
        for i, s in enumerate(('center', 'md')):
            ax = axes[i, j]; sym, xyz = structure(data_dir, M, fm, s); draw_cage(ax, sym, xyz, M, marker=30)
            r = opt[M, fm, s]
            ax.text(0, -4.3, f"{(r['E_Ha'] - low) * HA:+.3f} eV\n{r['offset_A']:.2f} Å", ha='center', va='top', fontsize=6.5)
        axes[0, j].set_title(f"{mlab(M)}\n{FORM[fm][0]}", fontsize=7)
    for i, t in enumerate(('centered start', 'broken-symmetry start')):
        axes[i, 0].text(-5.2, 0, t, rotation=90, ha='center', va='center', fontsize=7)
    fig.subplots_adjust(left=0.04, right=0.995, top=0.86, bottom=0.08, wspace=0.05, hspace=0.45)
    return fig


def make_all(data_dir):
    opt, t3 = load(data_dir)
    table = []
    figs = {'fig1_energy_diagram.png': fig1(opt), 'fig2_structures.png': fig2(data_dir), 'fig3_metal_offsets.png': fig3(opt),
            'fig4_mc_distances.png': fig4(data_dir, opt), 'fig5_cc_bonds.png': fig5(data_dir, opt, table=table),
            'fig6_charge_spin_offset.png': fig6(opt), 'fig7_reorganization.png': fig7(t3),
            'figS1_pbe_isomers.png': figS1(data_dir, opt), 'figS_mc_distances_PBE.png': fig4(data_dir, opt, 'pbe'),
            'figS_cc_bonds_PBE.png': fig5(data_dir, opt, 'pbe', table=table)}
    with open(os.path.join(data_dir, 'cc_bonds.csv'), 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['metal', 'charge', 'mult', 'functional', 'n_66', 'r66_mean_A', 'r66_sd_A', 'n_56', 'r56_mean_A', 'r56_sd_A'])
        w.writerows(table)
    return figs


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', default=os.path.normpath(os.path.join(HERE, '..', 'data')))
    ap.add_argument('--out', default=os.path.normpath(os.path.join(HERE, '..', 'figures')))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    for name, fig in make_all(args.data).items():
        fig.savefig(os.path.join(args.out, name)); plt.close(fig); print('saved', name)
    print('wrote cc_bonds.csv')
