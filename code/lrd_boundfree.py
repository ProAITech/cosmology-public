# -*- coding: utf-8 -*-
"""Workbench section 119, dated note of 7 December 2026: is a dense cocoon grey across Halpha, Hbeta and Pabeta?

Entry 119 tested the Thomson-scattering cocoon of the little red dots by assuming that light crossing one cocoon gets the same
scattered share and wing in every hydrogen line, because Thomson scattering is grey.  Sneppen et al. (2026, A&A, 'Inside the
cocoon', arXiv:2601.18864) argue that in gas dense enough to make the Balmer break, bound-free absorption by hydrogen in excited
levels removes the most-scattered photons, most strongly for lines just above a photoionisation edge, so the wing widths differ.
This script estimates the bound-free opacity per hydrogen atom at Halpha (6563 A), Hbeta (4861 A) and Pabeta (12818 A) from levels
n = 2-8 with hydrogenic Kramers cross-sections, sigma_n(nu) = 7.91e-18 n (nu_n/nu)^3 cm^2 for nu >= nu_n (Gaunt factor 1), and
Boltzmann (LTE) populations relative to n = 2, at 5,000-12,000 K.  The ordering, not the absolute value, is the point.  No data.
Run from code/:  python3 lrd_boundfree.py   (writes lrd_boundfree.json)
"""
import json, math

RY_EV, K_EV = 13.6057, 8.617333e-5
LINES = {'Halpha': 6562.8, 'Hbeta': 4861.3, 'Pabeta': 12818.1}


def nu_edge_A(n):               # wavelength of the photoionisation edge of level n, Angstrom
    return 911.27 * n * n


def kappa(lam, T, nmax=8):
    """Bound-free opacity per atom in level 2 (units of 7.91e-18 cm^2), LTE populations g_n exp(-E_n/kT) relative to n = 2."""
    tot, parts = 0.0, {}
    E2 = RY_EV * (1 - 1 / 4)
    for n in range(2, nmax + 1):
        if lam > nu_edge_A(n):
            continue
        En = RY_EV * (1 - 1 / n ** 2)
        pop = (n * n / 4.0) * math.exp(-(En - E2) / (K_EV * T))
        sig = n * (lam / nu_edge_A(n)) ** 3
        parts[n] = pop * sig
        tot += pop * sig
    return tot, parts


def main():
    out = {}
    for T in (5000, 8000, 10000, 12000):
        row = {}
        for name, lam in LINES.items():
            k, parts = kappa(lam, T)
            row[name] = dict(kappa=round(k, 5), by_level={str(n): round(v, 5) for n, v in parts.items()})
        ka = row['Halpha']['kappa']
        for name in LINES:
            row[name]['relative_to_Halpha'] = round(row[name]['kappa'] / ka, 3)
        out[str(T)] = row
        print(T, {n: row[n]['relative_to_Halpha'] for n in LINES})
    out['observed_GN28074'] = {'W_km_s': {'Halpha': 1110, 'Hbeta': 4688, 'Pabeta': 1424},
                               'source': 'Brazzini et al. 2025 (Workbench section 119, ref 486)'}
    json.dump(out, open('lrd_boundfree.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
