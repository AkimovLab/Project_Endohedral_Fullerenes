"""Readers for CP2K output files. Nothing here plots; every figure script imports from this file."""
import glob, os, re
import numpy as np

HARTREE = 27.211386

# ----------------------------------------------------------------------------- ground state / optimisation
def find_opt_log(calc_dir):
    """Newest *.out / *.log in calc_dir that contains 'GEOMETRY OPTIMIZATION COMPLETED' (None if none)."""
    logs = sorted(glob.glob(os.path.join(calc_dir, '*.out')) + glob.glob(os.path.join(calc_dir, '*.log')),
                  key=os.path.getmtime, reverse=True)
    for p in logs:
        with open(p, errors='replace') as fh:
            if 'GEOMETRY OPTIMIZATION COMPLETED' in fh.read():
                return p
    return None


def last_total_energy(log):
    """Last 'ENERGY| Total FORCE_EVAL ( QS ) energy' in the log, in Hartree."""
    e = None
    with open(log, errors='replace') as fh:
        for line in fh:
            if line.startswith(' ENERGY| Total FORCE_EVAL'):
                e = float(line.split()[-1])
    return e


def last_s2(log):
    """Last 'Ideal and single determinant S**2' -> single-determinant <S^2> (None for closed shell)."""
    s2 = None
    with open(log, errors='replace') as fh:
        for line in fh:
            if 'Ideal and single determinant S**2' in line:
                s2 = float(line.split()[-1])
    return s2


def last_mulliken_charges(log):
    """Last 'Mulliken Population Analysis' block -> list of (element, net charge)."""
    blocks, cur, inside, uks = [], None, False, False
    with open(log, errors='replace') as fh:
        for line in fh:
            if 'Mulliken Population Analysis' in line:
                cur, inside, uks = [], True, False; continue
            if not inside:
                continue
            if 'Spin moment' in line:
                uks = True
            p = line.split()
            if len(p) >= 5 and p[0].isdigit() and p[1].isalpha():
                cur.append((p[1], float(p[-2] if uks else p[-1])))
            elif line.lstrip().startswith('# Total charge'):
                blocks.append(cur); inside = False
    return blocks[-1] if blocks else None


def last_xyz_frame(calc_dir):
    """Last frame of the newest *-pos-1.xyz -> (elements, coordinates [Angstrom])."""
    trajs = sorted(glob.glob(os.path.join(calc_dir, '*-pos-1.xyz')), key=os.path.getmtime, reverse=True)
    if not trajs:
        return None, None
    with open(trajs[0]) as fh:
        lines = fh.read().splitlines()
    nat = int(lines[0])
    frame = lines[-nat:]
    el = [l.split()[0] for l in frame]
    xyz = np.array([[float(x) for x in l.split()[1:4]] for l in frame])
    return el, xyz


def metal_geometry(el, xyz, metal):
    """(offset, shortest M-C): offset = |r_M - centroid of the C atoms|, both in Angstrom."""
    el = np.array(el)
    c = xyz[el == 'C']; m = xyz[el == metal][0]
    return float(np.linalg.norm(m - c.mean(axis=0))), float(np.linalg.norm(c - m, axis=1).min())


# ----------------------------------------------------------------------------- TDDFPT
def read_tddfpt(log):
    """(E [eV], oscillator strength f) from the 'TDDFPT|' excitation table (last table in the file)."""
    states = {}
    with open(log, errors='replace') as fh:
        for line in fh:
            if not line.lstrip().startswith('TDDFPT|'):
                continue
            parts = line.split('|', 1)[1].split()
            if len(parts) < 6 or not parts[0].isdigit():
                continue
            try:
                vals = [float(p) for p in parts]
            except ValueError:
                continue
            states[int(vals[0])] = (vals[1], vals[-1])
    if not states:
        raise ValueError(f'No TDDFPT excitations found in {log}')
    E, f = map(np.array, zip(*[states[k] for k in sorted(states)]))
    return E, f


_row_re = re.compile(r'^\s+(\d+)\s*(\((?:alp|bet)\))?\s+(\d+)\s*(\((?:alp|bet)\))?\s+(-?\d+\.\d+)\s*$')
_state_re = re.compile(r'^\s+(\d+)\s+(\d+\.\d+) eV\s*$')


def read_excitation_analysis(log):
    """'Excitation analysis' block -> {state: [(spin, occupied MO i, virtual MO a, amplitude X_ia), ...]}."""
    out, cur, inside = {}, None, False
    with open(log, errors='replace') as fh:
        for line in fh:
            if 'Excitation analysis' in line:
                out, cur, inside = {}, None, True; continue
            if not inside:
                continue
            s = line.strip()
            if out and s and set(s) == {'-'}:
                inside = False; continue
            m = _state_re.match(line)
            if m:
                cur = int(m.group(1)); out[cur] = []; continue
            m = _row_re.match(line)
            if m and cur is not None:
                spin = 'BETA' if m.group(2) == '(bet)' else 'ALPHA'
                out[cur].append((spin, int(m.group(1)), int(m.group(3)), float(m.group(5))))
    return out


def read_nto_eigenvalues(log):
    """'Natural Orbital analysis' block -> {state: [lambda_1, lambda_2, ...]}."""
    out, cur = {}, None
    with open(log, errors='replace') as fh:
        for line in fh:
            if 'Natural Orbital analysis' in line:
                out, cur = {}, None
            m = re.search(r'STATE NR\.\s+(\d+)\s+([\d.]+) eV', line)
            if m:
                cur = int(m.group(1)); out[cur] = []; continue
            m = re.search(r'Particle-Hole state:\s*\d+\s+Spin:\s*\d+\s+Eigenvalue:\s*([\d.]+)', line)
            if m and cur is not None:
                out[cur].append(float(m.group(1)))
    return out


# ----------------------------------------------------------------------------- PDOS
def read_pdos_file(path):
    """One CP2K .pdos file -> (kind, MO index, eigenvalue [eV], occupation, component names, projections)."""
    with open(path) as fh:
        head = fh.readline(); cols = fh.readline()
    kind = re.search(r'atomic kind (\S+)', head).group(1)
    names = cols.replace('#', '').split()
    comps = names[names.index('Occupation') + 1:]
    data = np.atleast_2d(np.loadtxt(path, comments='#'))
    return kind, data[:, 0].astype(int), data[:, 1] * HARTREE, data[:, 2], comps, data[:, 3:]


def load_pdos(calc_dir, project='td'):
    """All <project>-[ALPHA_|BETA_]k*-1.pdos files of a run.

    Returns dict(pdos[spin][kind], homo, lumo, e_top, open_shell, n_occ[spin],
                 mo_frac[spin][MO][kind] = fraction of that MO on that atomic kind)  or None.
    """
    pdos = {}
    for path in sorted(glob.glob(os.path.join(calc_dir, f'{project}-*k[0-9]*-1.pdos'))):
        m = re.search(r'-(?:(ALPHA|BETA)_)?k\d+-1\.pdos$', os.path.basename(path))
        if not m:
            continue
        spin = m.group(1) or 'ALPHA'
        kind, mo, e, occ, comps, proj = read_pdos_file(path)
        pdos.setdefault(spin, {})[kind] = dict(mo=mo, e=e, occ=occ, comps=comps, proj=proj)
    if not pdos:
        return None
    e_occ, e_vir = [], []
    for spin in pdos:
        k = next(iter(pdos[spin].values()))
        e_occ += list(k['e'][k['occ'] > 1e-3]); e_vir += list(k['e'][k['occ'] <= 1e-3])
    homo, lumo = max(e_occ), min(e_vir)
    e_top = max(max(next(iter(pdos[s].values()))['e']) for s in pdos)
    mo_frac, n_occ = {}, {}
    for spin in pdos:
        tot = sum(d['proj'].sum(axis=1) for d in pdos[spin].values())
        mos = next(iter(pdos[spin].values()))['mo']
        mo_frac[spin] = {int(mo): {k: pdos[spin][k]['proj'][i].sum() / tot[i] for k in pdos[spin]}
                         for i, mo in enumerate(mos)}
        n_occ[spin] = int((next(iter(pdos[spin].values()))['occ'] > 1e-3).sum())
    return dict(pdos=pdos, homo=homo, lumo=lumo, e_top=e_top, open_shell='BETA' in pdos,
                mo_frac=mo_frac, n_occ=n_occ)
