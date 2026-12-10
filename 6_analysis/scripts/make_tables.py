#!/usr/bin/env python
"""Tables 1-3 of the paper, and the data behind Figures 1, 3 and 6, from the CP2K outputs of steps 1-3 and 5.

First unpack the archives of steps 1, 2, 3 and 5 inside their own folders, for example

    cd 2_CAM-B3LYP_optimization && tar -xf be_c60.tar.bz2 && tar -xf mg_c60.tar.bz2 && tar -xf ca_c60.tar.bz2

then run, from the repository root,

    python 6_analysis/scripts/make_tables.py

Written to 6_analysis/data/:
    optimizations.csv          every final optimization: PBE (both starts) and CAM-B3LYP, with energy, <S^2>,
                               metal offset, shortest metal-carbon distance, Mulliken charge and spin of the metal
    table1_relative_energies.csv   Table 1, Delta E (eV) relative to the neutral singlet (eq 1)
    table2_descriptors.csv     Table 2, CAM-B3LYP descriptors
    vertical_6x6.csv           all 6 x 6 single-point energies per metal (step 3)
    structures/                final structure of every optimization (CAM_<form>.xyz, PBE_<form>_<center|md>.xyz)
    table3_ip_ea.csv           Table 3, IP, EA, gaps, exciton binding energies, reorganization energies (eqs 2-6)

Choices that follow the paper:
  * PBE in Table 1: the lower of the two starts (centered, broken symmetry).
  * Mg cation doublet: taken at the neutral-singlet geometry R0 (Section 3.4). Its energy in Table 1 is the
    400 Ry ground state at R0 (5_TDDFT_excited_states/mg_c60/MgC60_q1_m2_R0/gs.log); its charge and spin in Table 2
    come from the 1000 Ry single point at R0 (3_vertical_energies_6x6/mg_c60/geom_MgC60_q0_m1/MgC60_q1_m2/sp.log).
  * Table 3 uses the step-3 single points (Mg: 1000 Ry), and R+ = R0 for Mg.
  * KS gap and lowest excitation E1 of the neutral singlet come from step 5 (td-k*-1.pdos and td.log).
"""
import argparse, csv, glob, os, re, sys
import numpy as np

HA = 27.211386                                   # eV per hartree
METALS = ['Be', 'Mg', 'Ca']
FORMS = [(0, 1), (0, 3), (1, 2), (1, 4), (-1, 2), (-1, 4)]      # Table order
LABEL = {(0, 1): 'q0 S', (0, 3): 'q0 T', (1, 2): 'q+1 D', (1, 4): 'q+1 Q', (-1, 2): 'q-1 D', (-1, 4): 'q-1 Q'}

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument('--data', default=os.path.normpath(os.path.join(HERE, '..', '..')),
                help='folder that holds the unpacked step folders 1_..., 2_..., 3_..., 5_... (default: repository root)')
ap.add_argument('--out', default=os.path.normpath(os.path.join(HERE, '..', 'data')))
args = ap.parse_args()
S1, S2, S3, S5 = (os.path.join(args.data, s) for s in
                  ('1_PBE_optimization', '2_CAM-B3LYP_optimization', '3_vertical_energies_6x6', '5_TDDFT_excited_states'))
os.makedirs(args.out, exist_ok=True)


# ----------------------------------------------------------------------------- readers
def name(M, q, m):
    return f'{M}C60_q{q}_m{m}'


def energy(log):
    """Last 'ENERGY| Total FORCE_EVAL' energy (hartree); None if the run did not finish its SCF.
    CP2K 2024 prints the unit as [a.u.], CP2K 2025 as [hartree]."""
    t = open(log, errors='replace').read()
    e = re.findall(r'ENERGY\| Total FORCE_EVAL \( QS \) energy \[[^\]]+\]:?\s+(-?\d+\.\d+)', t)
    return float(e[-1]) if e else None


def s2(log):
    v = re.findall(r'Ideal and single determinant S\*\*2 :\s+\S+\s+(\S+)', open(log, errors='replace').read())
    return float(v[-1]) if v else None


def mulliken_metal(log, M):
    """(net charge, spin moment) of the metal in the last Mulliken block of the log."""
    L = open(log, errors='replace').read().splitlines()
    st = [i for i, l in enumerate(L) if 'Mulliken Population Analysis' in l]
    if not st:
        return None, None
    i0 = st[-1]; uks = 'Spin moment' in L[i0 + 2]
    for l in L[i0 + 3:i0 + 80]:
        p = l.split()
        if len(p) > 3 and p[0].isdigit() and p[1] == M:
            return (float(p[-2]), float(p[-1])) if uks else (float(p[-1]), 0.0)
    return None, None


def xyz_frame(path, last=True):
    L = open(path).read().rstrip('\n').split('\n'); n = int(L[0])
    fr = L[-n:] if last else L[2:2 + n]
    return np.array([l.split()[0] for l in fr]), np.array([[float(v) for v in l.split()[1:4]] for l in fr])


def metal_geometry(el, xyz, M):
    """(offset of the metal from the centroid of the 60 carbons, shortest metal-carbon distance), in Angstrom."""
    C = xyz[el == 'C']; r = xyz[el == M][0]
    return float(np.linalg.norm(r - C.mean(0))), float(np.linalg.norm(C - r, axis=1).min())


def final_files(d):
    """(log, trajectory) of an optimization folder: a continuation (opt_cont.log) takes precedence over opt.log.
    Subfolders run1/, run2/, ... hold earlier attempts and are not read."""
    b = os.path.basename(d)
    for log, pos in ((f'{d}/opt_cont.log', f'{d}/{b}_cont-pos-1.xyz'), (f'{d}/opt.log', f'{d}/{b}-pos-1.xyz')):
        if os.path.exists(log):
            return log, pos
    return None, None


# ----------------------------------------------------------------------------- optimizations
rows = []
for M in METALS:
    m = M.lower() + '_c60'
    for q, mu in FORMS:
        runs = [('PBE', 'centered', f'{S1}/{m}/{name(M, q, mu)}_center'),
                ('PBE', 'broken_symmetry', f'{S1}/{m}/{name(M, q, mu)}_md'),
                ('CAM-B3LYP', 'from_lower_PBE', f'{S2}/{m}/{name(M, q, mu)}')]
        for func, start, d in runs:
            log, pos = final_files(d)
            if log is None:
                if (M, q, mu, func) == ('Mg', 1, 2, 'CAM-B3LYP'):
                    # taken at R0 (no step-2 optimization; see 4_convergence_tests)
                    log = f'{S5}/mg_c60/MgC60_q1_m2_R0/gs.log'
                    el, x = xyz_frame(f'{S5}/mg_c60/MgC60_q1_m2_R0/R0.xyz')
                    qsp = mulliken_metal(f'{S3}/mg_c60/geom_MgC60_q0_m1/MgC60_q1_m2/sp.log', 'Mg')
                    sp1000 = f'{S3}/mg_c60/geom_MgC60_q0_m1/MgC60_q1_m2/sp.log'
                    rows.append(dict(metal=M, charge=q, mult=mu, functional=func, start='R0 (neutral-singlet geometry)',
                                     converged='', E_Ha=energy(log), S2=s2(sp1000), offset_A=metal_geometry(el, x, M)[0],
                                     min_MC_A=metal_geometry(el, x, M)[1], q_metal=qsp[0], spin_metal=qsp[1],
                                     log=os.path.relpath(log, args.data)))
                    continue
                sys.exit(f'missing output in {d}: unpack the archives first')
            txt = open(log, errors='replace').read()
            el, x = xyz_frame(pos)
            off, rmc = metal_geometry(el, x, M); qm, sm = mulliken_metal(log, M)
            rows.append(dict(metal=M, charge=q, mult=mu, functional=func, start=start,
                             converged='GEOMETRY OPTIMIZATION COMPLETED' in txt, E_Ha=energy(log), S2=s2(log),
                             offset_A=off, min_MC_A=rmc, q_metal=qm, spin_metal=sm, log=os.path.relpath(log, args.data)))


def fmt(v, nd=6):
    return '' if v is None else (f'{v:.{nd}f}' if isinstance(v, float) else v)


def write(fname, cols, data, nd=6):
    with open(os.path.join(args.out, fname), 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(cols)
        for r in data:
            w.writerow([fmt(r[c], nd) for c in cols])
    print('wrote', os.path.join(os.path.relpath(args.out, args.data), fname))


# ----------------------------------------------------------------------------- final structures
# data/structures/CAM_<form>.xyz (Mg cation doublet: R0) and PBE_<form>_<center|md>.xyz, last frame of each final run
os.makedirs(os.path.join(args.out, 'structures'), exist_ok=True)
for r in rows:
    form = name(r['metal'], r['charge'], r['mult'])
    if r['functional'] == 'CAM-B3LYP':
        fn = f'CAM_{form}.xyz'
        src = (f'{S5}/mg_c60/MgC60_q1_m2_R0/R0.xyz' if r['start'].startswith('R0')
               else final_files(os.path.join(S2, r['metal'].lower() + '_c60', form))[1])
    else:
        st = 'center' if r['start'] == 'centered' else 'md'
        fn = f'PBE_{form}_{st}.xyz'
        src = final_files(os.path.join(S1, r['metal'].lower() + '_c60', f'{form}_{st}'))[1]
    el, x = xyz_frame(src)
    with open(os.path.join(args.out, 'structures', fn), 'w') as fh:
        fh.write(f"{len(el)}\n{form} {r['functional']} {r['start']}, E = {r['E_Ha']:.8f} Ha, from {os.path.relpath(src, args.data)}\n")
        fh.writelines(f'{e:2s} {a:14.8f} {b:14.8f} {c:14.8f}\n' for e, (a, b, c) in zip(el, x))

write('optimizations.csv', ['metal', 'charge', 'mult', 'functional', 'start', 'converged', 'E_Ha', 'S2', 'offset_A',
                            'min_MC_A', 'q_metal', 'spin_metal', 'log'], rows)
get = lambda M, q, mu, func, start=None: [r for r in rows if (r['metal'], r['charge'], r['mult'], r['functional']) ==
                                           (M, q, mu, func) and (start is None or r['start'] == start)]

# ----------------------------------------------------------------------------- Table 1
t1 = []
for q, mu in FORMS:
    r = dict(form=LABEL[q, mu])
    for M in METALS:
        pbe = lambda q, mu: min(x['E_Ha'] for x in get(M, q, mu, 'PBE'))
        r[f'{M}_PBE'] = (pbe(q, mu) - pbe(0, 1)) * HA
        r[f'{M}_CAM'] = (get(M, q, mu, 'CAM-B3LYP')[0]['E_Ha'] - get(M, 0, 1, 'CAM-B3LYP')[0]['E_Ha']) * HA
    t1.append(r)
write('table1_relative_energies.csv', ['form'] + [f'{M}_{f}' for M in METALS for f in ('PBE', 'CAM')], t1, 4)

# ----------------------------------------------------------------------------- Table 2
t2 = []
for M in METALS:
    for q, mu in FORMS:
        r = get(M, q, mu, 'CAM-B3LYP')[0]
        t2.append(dict(form=f'{M} {LABEL[q, mu]}', d_A=r['offset_A'], r_MC_A=r['min_MC_A'], q_M=r['q_metal'],
                       spin_M=abs(r['spin_metal']) if r['spin_metal'] is not None else None,
                       S2=r['S2'] if mu > 1 else None))          # singlets are restricted
write('table2_descriptors.csv', ['form', 'd_A', 'r_MC_A', 'q_M', 'spin_M', 'S2'], t2, 4)

# ----------------------------------------------------------------------------- 6 x 6 single points
vert = []
E6 = {}
for M in METALS:
    m = M.lower() + '_c60'
    for g in FORMS:
        for f in FORMS:
            log = f'{S3}/{m}/geom_{name(M, *g)}/{name(M, *f)}/sp.log'
            e = energy(log) if os.path.exists(log) else None
            E6[M, g, f] = e
            vert.append(dict(metal=M, geometry_of=LABEL[g], form=LABEL[f], E_Ha=e,
                             log=os.path.relpath(log, args.data) if e is not None else ''))
write('vertical_6x6.csv', ['metal', 'geometry_of', 'form', 'E_Ha', 'log'], vert)


# ----------------------------------------------------------------------------- Table 3
def ks_gap_and_E1(M):
    d = f'{S5}/{M.lower()}_c60/{name(M, 0, 1)}'
    eps, occ = [], []
    for f in sorted(glob.glob(f'{d}/td-k*-1.pdos')):
        a = np.atleast_2d(np.loadtxt(f, comments='#')); eps += list(a[:, 1]); occ += list(a[:, 2])
    eps, occ = np.array(eps), np.array(occ)
    gap = (eps[occ < 0.5].min() - eps[occ > 0.5].max()) * HA
    e1 = float(re.findall(r'^\s+TDDFPT\|\s+1\s+(-?\d+\.\d+)', open(f'{d}/td.log', errors='replace').read(), re.M)[0])
    return gap, e1


N, P, A = (0, 1), (1, 2), (-1, 2)
t3 = []
for M in METALS:
    E = lambda g, f: E6[M, g, f]
    Rp = N if M == 'Mg' else P                      # Mg cation doublet at R0
    IPv = (E(N, P) - E(N, N)) * HA; IPa = (E(Rp, P) - E(N, N)) * HA
    EAv = (E(N, N) - E(N, A)) * HA; EAa = (E(N, N) - E(A, A)) * HA
    gap, e1 = ks_gap_and_E1(M)
    lp_ion, lp_neu = (E(N, P) - E(Rp, P)) * HA, (E(Rp, N) - E(N, N)) * HA
    lm_ion, lm_neu = (E(N, A) - E(A, A)) * HA, (E(A, N) - E(N, N)) * HA
    t3.append(dict(metal=M, IP_vertical=IPv, IP_adiabatic=IPa, EA_vertical=EAv, EA_adiabatic=EAa,
                   E_fund_vertical=IPv - EAv, KS_gap=gap, E1=e1, E_b=IPv - EAv - e1,
                   lambda_plus=lp_ion + lp_neu, lambda_plus_ion=lp_ion, lambda_plus_neutral=lp_neu,
                   lambda_minus=lm_ion + lm_neu, lambda_minus_ion=lm_ion, lambda_minus_neutral=lm_neu))
write('table3_ip_ea.csv', list(t3[0]), t3, 4)
