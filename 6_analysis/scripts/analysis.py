"""Small numerical helpers used by the excited-state figures."""
import numpy as np

EPS_FACTOR = 28700.0     # M^-1 cm^-1 eV: eps(E) = EPS_FACTOR * sum_i f_i g(E - E_i), g normalised to 1 in eV


def gaussian(grid, centers, fwhm):
    """Unit-area Gaussians g(E - E_i) on grid; shape (len(grid), len(centers))."""
    s = fwhm / (2 * np.sqrt(2 * np.log(2)))
    d = grid[:, None] - np.asarray(centers)[None, :]
    return np.exp(-d**2 / (2 * s**2)) / (s * np.sqrt(2 * np.pi))


def extinction(E, f, grid, fwhm=0.3):
    """Molar extinction coefficient eps(E) in M^-1 cm^-1 from excitation energies E [eV] and oscillator strengths f."""
    return EPS_FACTOR * (gaussian(grid, E, fwhm) * np.asarray(f)[None, :]).sum(axis=1)


def dos(levels, weights, grid, fwhm=0.2):
    """Gaussian-broadened (projected) density of states in states/eV."""
    return (gaussian(grid, levels, fwhm) * np.asarray(weights)[None, :]).sum(axis=1)


def hole_particle_weights(exc, nto, E, f, pd, metal, n_states=None):
    """Per excited state: weight of the hole and of the particle on the metal.

        hole%(M)     = 100 * sum_ia X_ia^2 w_M(i) / sum_ia X_ia^2
        particle%(M) = 100 * sum_ia X_ia^2 w_M(a) / sum_ia X_ia^2

    X_ia = amplitude of the occupied i -> virtual a transition (CP2K 'Excitation analysis'),
    w_M(k) = fraction of MO k on the metal (CP2K PDOS: metal projection / sum over all kinds).
    The sums run over the transitions CP2K prints; 'cover' = printed sum X^2 that has PDOS data / printed sum X^2.
    Returns a list of dicts: state, E, f, lambda1, n_nto, hole, particle, cover, main (i, a, spin, weight).
    """
    out = []
    for st in sorted(exc)[:n_states]:
        hole = part = cov = 0.0
        wsum = sum(a * a for *_, a in exc[st])
        for spin, i, a_mo, amp in exc[st]:
            w = amp * amp
            fi, fa = pd['mo_frac'][spin].get(i), pd['mo_frac'][spin].get(a_mo)
            if fi is None or fa is None:
                continue
            cov += w; hole += w * fi.get(metal, 0.0); part += w * fa.get(metal, 0.0)
        spin, i, a_mo, amp = max(exc[st], key=lambda t: abs(t[3]))
        lam = nto.get(st, [np.nan])
        out.append(dict(state=st, E=E[st - 1], f=f[st - 1], lambda1=lam[0], n_nto=len(lam),
                        hole=100 * hole / cov if cov else np.nan, particle=100 * part / cov if cov else np.nan,
                        cover=cov / wsum if wsum else np.nan, main=(i, a_mo, spin, amp * amp / wsum)))
    return out
