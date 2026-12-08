# -*- coding: utf-8 -*-
"""Log note (8 December 2026), under the dark-energy item: could photons turning into axion-like particles (ALPs) in the
intergalactic magnetic field dim distant supernovae enough to fake changing dark energy (Csaki, Kaloper & Terning 2002,
hep-ph/0111311), with the fields the inquiry's Faraday growth would need (Entry 201: 0.18-0.59 nG volume-filling primordial,
or 39-53 nG in filaments at z = 0)?

A calculation; no data are read.  Natural units throughout, converted to kpc^-1 (1 eV = 1.5637e26 kpc^-1).
  mixing          Delta_ag = g B_T / 2                      (B in eV^2: 1 G = 1.953e-2 eV^2)
  plasma term     Delta_pl = -omega_pl^2 / (2E),  omega_pl^2 = 4 pi alpha n_e / m_e   (omega_pl = 3.69e-11 eV (n_e/cm^-3)^1/2)
  check: Delta_ag = 1.52e-2 kpc^-1 (g / 1e-11 GeV^-1)(B / uG), and Delta_pl = 1.1e-10 kpc^-1 (E/TeV)^-1 (n_e/1e-3 cm^-3),
         the forms used by Mirizzi, Raffelt & Serpico 2007 (arXiv:0704.3044).
  one domain (length L, random field direction, unpolarized light):  P = (1/3) (2 Delta_ag / Delta_osc)^2 sin^2(Delta_osc L / 2)
         with Delta_osc^2 = (Delta_pl - Delta_a)^2 + 4 Delta_ag^2; the 1/3 is 1/2 for polarization times <sin^2 psi> = 2/3.
  resonance (m_a = omega_pl somewhere on the path), Landau-Zener in the non-adiabatic limit:
         P = (1/3) 2 pi Delta_ag^2 / |d Delta_pl / dl|,  with |d Delta_pl/dl| = |Delta_pl| / lambda, lambda the density-gradient scale.
Cosmology: flat, Omega_m 0.31, H0 67.7; n_e(z) = 2.2e-7 (1+z)^3 cm^-3 times the overdensity; B = B0 (1+z)^2 (frozen in);
domains of 1 comoving Mpc; photon energy E = 2.25 eV (V band) times (1+z) along the path.
Couplings: g < 6-8e-13 GeV^-1 for m_a < 1e-12 eV (Reynolds et al. 2020, arXiv:1907.05475, Chandra NGC 1275);
           g < 1e-12 GeV^-1 from distance duality with DESI DR2 (Dhawan & Moertsell 2025, arXiv:2506.22599).
Generous choices: every domain of the filament path, and two density crossings per domain, are taken to be resonant.
Run from code/:  ../.venv/bin/python -I alp_dimming.py      Writes alp_dimming.json.
"""
import json, os
import numpy as np

EV_KPC = 1.5637e26                      # 1 eV in kpc^-1
GAUSS_EV2 = 1.953e-2                    # 1 gauss in eV^2 (natural Heaviside-Lorentz units)
C_KMS, H0, OM = 299792.458, 67.7, 0.31
MPC_KPC = 1000.0


def d_ag(g_gev, B_gauss):
    """mixing term in kpc^-1 for coupling g (GeV^-1) and transverse field B (G)"""
    return 0.5 * (g_gev * 1e-9) * (B_gauss * GAUSS_EV2) * EV_KPC


def d_pl(ne_cm3, E_ev):
    """|plasma term| in kpc^-1"""
    wpl2 = (3.69e-11) ** 2 * ne_cm3
    return wpl2 / (2 * E_ev) * EV_KPC


def path(zs, n=4000):
    """proper path elements (kpc) and redshifts out to zs"""
    z = np.linspace(0, zs, n + 1); zm = 0.5 * (z[1:] + z[:-1]); dz = np.diff(z)
    Hz = H0 * np.sqrt(OM * (1 + zm) ** 3 + 1 - OM)
    dl = C_KMS / Hz / (1 + zm) * dz * MPC_KPC       # proper length, kpc
    return zm, dl


def dimming(zs, g, B0_gauss, delta, frac, resonant, E0=2.25, L0_mpc=1.0):
    zm, dl = path(zs)
    B = B0_gauss * (1 + zm) ** 2; ne = 2.2e-7 * (1 + zm) ** 3 * delta; E = E0 * (1 + zm)
    L = L0_mpc * MPC_KPC / (1 + zm)                 # proper domain length, kpc
    a, p = d_ag(g, B), d_pl(ne, E)
    nd = frac * dl / L                              # domains crossed in this step
    if resonant:
        P_one = (1 / 3) * 2 * np.pi * a ** 2 / (p / L)   # lambda = L
        P = np.sum(2 * nd * P_one)
    else:
        osc = np.sqrt(p ** 2 + 4 * a ** 2)
        P_one = (1 / 3) * (2 * a / osc) ** 2 * np.where(osc * L > 20, 0.5, np.sin(osc * L / 2) ** 2)
        P = np.sum(nd * P_one)
    P = min(P, 1 / 3)
    return dict(P=float(P), dm=float(-2.5 * np.log10(1 - P)), domains=float(np.sum(nd)),
                mix_over_plasma_z0=float(a[0] / p[0]), osc_L_z0=float(p[0] * L[0]))


def main():
    # unit checks against the quoted forms
    chk = dict(d_ag_1e11_1uG=d_ag(1e-11, 1e-6), d_pl_TeV_1e3=d_pl(1e-3, 1e12))
    cases = {'primordial 0.18 nG': (0.18e-9, 1.0, 1.0), 'primordial 0.59 nG': (0.59e-9, 1.0, 1.0),
             'filaments 39 nG, overdensity 10': (39e-9, 10.0, 0.1), 'filaments 53 nG, overdensity 10': (53e-9, 10.0, 0.1),
             'filaments 53 nG, overdensity 50': (53e-9, 50.0, 0.1)}
    out = dict(checks=chk, cases={})
    for name, (B0, dlt, fr) in cases.items():
        for g in (6e-13, 1e-12):
            for res in (False, True):
                for zs in (0.5, 1.0):
                    key = f'{name} | g {g:.0e} | {"resonant" if res else "off resonance"} | z {zs}'
                    out['cases'][key] = dimming(zs, g, B0, dlt, fr, res)
    # what the coupling would have to be for 0.05 mag at z = 1 in the most favourable case (resonant, 53 nG filaments)
    gs = np.logspace(-13, -9, 400); dm = np.array([dimming(1.0, g, 53e-9, 10.0, 0.1, True)['dm'] for g in gs])
    out['g_for_0.05mag_resonant_filaments'] = float(gs[np.argmax(dm >= 0.05)]) if (dm >= 0.05).any() else None
    dmn = np.array([dimming(1.0, g, 53e-9, 10.0, 0.1, False)['dm'] for g in gs])
    out['g_for_0.05mag_offresonance_filaments'] = float(gs[np.argmax(dmn >= 0.05)]) if (dmn >= 0.05).any() else None
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'alp_dimming.json'), 'w'), indent=1)
    print(json.dumps(chk))
    for k, v in out['cases'].items():
        print(f'{k:75s} dm {v["dm"]:.2e} mag  (domains {v["domains"]:.0f}, mix/plasma {v["mix_over_plasma_z0"]:.1e}, plasma phase per domain {v["osc_L_z0"]:.0f})')
    print('g for 0.05 mag at z = 1: resonant filaments', out['g_for_0.05mag_resonant_filaments'], '; off resonance', out['g_for_0.05mag_offresonance_filaments'])


if __name__ == '__main__':
    main()
