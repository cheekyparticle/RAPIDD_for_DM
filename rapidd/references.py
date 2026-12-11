"""
References of the direct detection limits and of the neutrino fogs, and their reference-count tables.

A published limit (or a neutrino fog) sigma_lim(m_DM) is compared with a model through the ratio of expected event
numbers

    R = N_model / N_ref(sigma_lim),

with N_ref(sigma) = sigma * N_ref/sigma the expected signal of the reference model of the limit, computed with the
inputs of the collaboration (or of the fog paper): reference signal model, nuclear or atomic responses, halo,
efficiency or window. N_ref/sigma depends only on the DM mass and on these fixed inputs: it is precomputed in the
tables lib/reference_counts/<reference>.dat (write_reference_table, or python -m rapidd.references <reference|all>)
and read with reference_table. N_model is the rate of the model integrated with the same efficiency or window
(window_counts), with the halo of the model. The model is excluded if R > 1, and the limit on any cross section
sigma_X of the model (at fixed coupling ratios) is sigma_X / R. The comparison is exact when the spectrum of the
model has the shape of the reference one.

Units: N_ref/sigma in events/kg/day per cm^2, at rho = 0.3 GeV/cm^3 and j_chi = 1/2 (the spin of the published
limits).
"""
import functools
import os
import subprocess
import sys
from dataclasses import dataclass

import numpy as np

from .core import base_dir, halo_path, read_halo, loaded_halo

# private normalization of the live computation (N_ref/sigma does not depend on it)
_SIGMA_NORM = 1e-40     # cm^2
REFERENCE_COUNTS_DIR = os.path.join(base_dir, '..', 'lib', 'reference_counts')
RHO_REF = 0.3           # GeV/cm^3
JCHI_REF = 0.5


@dataclass(frozen=True)
class Reference:
    """Inputs of a published limit or of a neutrino fog.

    name : registry key (and table name)
    target : 'Xe', 'F', ...
    limits : the limits of the reference (columns of the table): 'SI', 'SD_n', 'SD_p' (DM-nucleon), 'e' (DM-electron)
    signal : {limit: reference signal model}
    responses : nuclear, atomic or crystal responses of the reference signal model
    halo : path of the halo table (rho = 0.3 GeV/cm^3)
    window : efficiency or window (a key of WINDOWS)
    notes : approximations with respect to the published analysis
    source : arXiv / DOI of the limit or of the fog
    mass_range : DM masses [GeV] of the table
    """
    name: str
    target: str
    limits: tuple
    signal: dict
    responses: str
    halo: str
    window: str
    notes: str
    source: str
    mass_range: tuple = (0.5, 1e15)


FOG_XE_WINDOW = (1e-4, 200.)     # keV: E_th, E_max of the runNuFloor_*.py scripts of NeutrinoFog


def _flat_counts(spectrum, window, points=3000):
    E = np.geomspace(window[0], window[1], points)
    return np.trapezoid(spectrum(E), E)


def _shifted_loglog(x, E, dRdE, shift):
    """dR/dE' on the grid x [keV] of E' = E + shift: power-law (log-log) interpolation between the positive points
    of the spectrum, 0 outside them (more accurate than a linear interpolation for the convex spectra near the end
    point)"""
    Es, y = np.asarray(E, dtype=float) + shift, np.asarray(dRdE, dtype=float)
    out = np.zeros_like(x)
    pos = y > 0.
    if pos.sum() < 2:
        return out
    sel = (x >= Es[pos][0]) & (x <= Es[pos][-1])
    out[sel] = np.exp(np.interp(np.log(x[sel]), np.log(Es[pos]), np.log(y[pos])))
    return out


def _xenonnt_counts(rate):
    from .core import XE_DEEXCITATION_ENERGIES
    from .electron import ELECTRON_TARGET_SHELLS, XENONNT_DME_ROI
    names = ELECTRON_TARGET_SHELLS["Xe"]
    x = np.geomspace(XENONNT_DME_ROI[0], XENONNT_DME_ROI[1], 2000)
    tot = sum(_shifted_loglog(x, rate['E'], y, XE_DEEXCITATION_ENERGIES[names.index(s)] * 1e6)
              for s, y in rate['dRdE_shell'].items())
    return np.trapezoid(tot, x)


def _damicm_counts(rate):
    from .electron import DAMICM_DME_EFFICIENCIES, difrate_dQ
    RQ = difrate_dQ(rate, Q_max=max(DAMICM_DME_EFFICIENCIES))['dRdQ']
    return sum(eff * RQ[Q - 1] for Q, eff in DAMICM_DME_EFFICIENCIES.items())


def _ds50_counts(rate):
    from .core import AR_BINDING_ENERGIES
    from .electron import ELECTRON_TARGET_SHELLS, ds50_window_efficiency
    names = ELECTRON_TARGET_SHELLS["Ar"]
    x = np.geomspace(1e-3, 25., 3000)
    tot = sum(_shifted_loglog(x, rate['E'], y, AR_BINDING_ENERGIES[names.index(s)] * 1e6)
              for s, y in rate['dRdE_shell'].items())
    return np.trapezoid(tot * ds50_window_efficiency(x), x)


def _ionization_counts(rate):
    """the whole ionization signal of an atomic target (n_e >= 1): the rate integrated over ln E (as
    electron.total_rate_electron)"""
    E, dRdE = np.asarray(rate['E']), np.asarray(rate['dRdE'])
    return np.trapezoid(E * dRdE, np.log(E))


def _crystal_ionization_counts(rate):
    """the whole ionization signal of a crystal target: sum over Q >= 1 of R_Q (Ramanathan-Kurinsky 100 K yield)"""
    from .electron import difrate_dQ
    return float(np.sum(difrate_dQ(rate, Q_max=20)['dRdQ']))


_ELECTRON_WINDOWS = {"n_e >= 1 (whole ionization signal)": _ionization_counts,
                     "Q >= 1 (whole ionization signal)": _crystal_ionization_counts,
                     "XENONnT E_ER in [0.04, 0.7] keV": _xenonnt_counts,
                     "DAMIC-M sum_Q eps_Q R_Q": _damicm_counts,
                     "DarkSide-50 4 - 170 e-": _ds50_counts}


def _nucleon_window(name):
    from . import chiral_eft as ce
    return {"LZ_NR_2024.dat": ce.lz_counts, "step at 3.29 keV": ce.pico60_counts,
            "XENONnT_NR_2025.dat": ce.xenonnt2025_counts, "XENONnT_NR_2026.dat": ce.xenonnt2026_counts,
            "flat [1e-4, 200] keV": lambda f: _flat_counts(f, FOG_XE_WINDOW)}[name]


WINDOWS = {
    "LZ_NR_2024.dat": "LZ 2024 NR efficiency lib/efficiency_tables/LZ_NR_2024.dat (chiral_eft.lz_counts)",
    "step at 3.29 keV": "PICO-60 step efficiency, 1 above the 3.29 keV Seitz threshold up to 500 keV "
                        "(chiral_eft.pico60_counts)",
    "XENONnT_NR_2025.dat": "XENONnT (2025) NR efficiency lib/efficiency_tables/XENONnT_NR_2025.dat, 0.51 - 5 keV "
                           "(chiral_eft.xenonnt2025_counts)",
    "XENONnT_NR_2026.dat": "XENONnT (2026) S2-only NR efficiency lib/efficiency_tables/XENONnT_NR_2026.dat, "
                           "0.5 - 5 keV (chiral_eft.xenonnt2026_counts)",
    "flat [1e-4, 200] keV": "efficiency 1 for 1e-4 < E_R < 200 keV (E_th, E_max of the runNuFloor_*.py scripts of "
                            "NeutrinoFog)",
    "n_e >= 1 (whole ionization signal)": "efficiency 1 over the whole ionization signal: the rate integrated over "
                                          "the electron recoil energy, all the shells of the responses",
    "Q >= 1 (whole ionization signal)": "efficiency 1 over the whole ionization signal: sum_{Q >= 1} R_Q with the "
                                        "Ramanathan-Kurinsky 100 K charge yield (Delta E from 1.1 to 50 eV)",
    "XENONnT E_ER in [0.04, 0.7] keV": "E_ER = E_e + E_deexcitation of the shell in [0.04, 0.7] keV_ee, efficiency 1 "
                                       "(the ER signal efficiency has not been reported yet by XENONnT)",
    "DAMIC-M sum_Q eps_Q R_Q": "sum_{Q=2,3,4} eps_Q R_Q, eps_Q = 0.38, 0.65, 0.79 (pattern efficiencies), R_Q with the "
                               "Ramanathan-Kurinsky 100 K charge yield (lib/crystal_responses/Si_ionization_p100K.dat)",
    "DarkSide-50 4 - 170 e-": "4 - 170 e- (0.06 - 21 keV_er), E_er = E_e + E_b converted to electrons with the "
                              "DarkSide-50 ionization response (arXiv:2107.08087, Fano factor 0.10; "
                              "electron.ds50_window_efficiency)",
}

_LZ_HALO = halo_path
_PICO60_HALO = os.path.join(base_dir, '..', 'lib', 'halo_table', 'halo_table_SHM_PICO60.dat')
_OHARE2021_HALO = os.path.join(base_dir, '..', 'lib', 'halo_table', 'halo_table_SHM_OHare2021.dat')

REFERENCES = {
    "LZ2024": Reference(
        name="LZ2024", target="Xe", limits=("SI", "SD_n", "SD_p"),
        signal={"SI": "Helm", "SD_n": "HMS2020", "SD_p": "HMS2020"},
        responses="Helm form factor (SI: isoscalar O_1, sigma = mu_N^2 c^2/pi with (m_p + m_n)/2); HMS2020 central "
                  "structure factors with the two-body currents (SD: axial-vector coupling to one nucleon, "
                  "sigma = 3 mu_N^2 c^2/(16 pi))",
        halo=_LZ_HALO, window="LZ_NR_2024.dat",
        notes="the inputs of the LZ 2024 limits; also used for the XLZD projection, whose efficiency is not "
              "published (approximation)",
        source="arXiv:2410.17036"),
    "PICO60": Reference(
        name="PICO60", target="F", limits=("SD_p",), signal={"SD_p": "Fitz2012"},
        responses="Fitz2012 one-body NREFT responses of 19F (Sigma' + Sigma'' of arXiv:1203.3542, O_4 on protons, "
                  "sigma = 3 mu_p^2 c^2/(16 pi))",
        halo=_PICO60_HALO, window="step at 3.29 keV",
        notes="the nucleation efficiency of PICO-60 is published only as a figure: approximation by a step at the "
              "3.29 keV Seitz threshold; halo: SHM of arXiv:1902.04031 Sec. VI (v0 = 220, vesc = 544, "
              "vEarth = 232 km/s)",
        source="arXiv:1902.04031"),
    "XENONnT_2025": Reference(
        name="XENONnT_2025", target="Xe", limits=("SI", "SD_n"),
        signal={"SI": "Helm", "SD_n": "Klos2013"},
        responses="Helm form factor (SI: isoscalar O_1, sigma = mu_N^2 c^2/pi with (m_p + m_n)/2); Klos2013 "
                  "structure factors with the two-body currents, central value of the band (the 'median' of the "
                  "paper; SD: axial-vector coupling to the neutron, sigma = 3 mu_N^2 c^2/(16 pi))",
        halo=_LZ_HALO, window="XENONnT_NR_2025.dat",
        notes="the inputs stated in the paper (Lewin-Smith Helm SI, Klos et al. 2013 SD, SHM of arXiv:2105.00599); "
              "integrated efficiency instead of the 4D binned likelihood (cS2, S1 BDT, S2 BDT, S2/dt), nominal "
              "yields (median YBe L_y, Q_y: the yield gives a 34% signal-efficiency uncertainty at 6 GeV), "
              "power-constrained limits of Fig. 3; the spectra of the collaboration (wimprates v0.5.0, the "
              "wimp_si JSONs of the data release) give an SI N_ref 10% lower at 3 GeV, 4.6% at 6 GeV, 2.7% at "
              "12 GeV (halo normalization and Earth velocity of wimprates)",
        source="arXiv:2409.17868"),
    "XENONnT_2026": Reference(
        name="XENONnT_2026", target="Xe", limits=("SI", "SD_n"),
        signal={"SI": "Helm", "SD_n": "HMS2020"},
        responses="as LZ2024: Helm form factor (SI), HMS2020 central structure factors with the two-body currents "
                  "(SD_n)",
        halo=_LZ_HALO, window="XENONnT_NR_2026.dat",
        notes="the inputs stated in the paper (Lewin-Smith Helm SI, the SD form factor of Hoferichter, Menendez, "
              "Schwenk arXiv:2007.08529 taken as the HMS2020 central value, SHM of arXiv:2105.00599); integrated "
              "efficiency instead of the binned cS2 likelihood, nominal charge yield (t_qy = 0), power-constrained "
              "limits of Fig. 4 (3 - 8 GeV); the published SD_n limit is the SI one times 1.557e5 at all masses, "
              "while the HMS2020 spectrum gives N_SI/N_SD = 1.39e5 (3 GeV) - 1.51e5 (8 GeV); the spectra of the "
              "collaboration (wimprates v0.5.0) give an SI N_ref 10% lower at 3 GeV, 4.2% at 6 GeV",
        source="arXiv:2601.11296"),
    "Fog_Xe_OHare2021": Reference(
        name="Fog_Xe_OHare2021", target="Xe", limits=("SI", "SD_n", "SD_p"),
        signal={"SI": "Helm", "SD_n": "HMS2020", "SD_p": "HMS2020"},
        responses="as LZ2024: Helm form factor (SI), HMS2020 central structure factors with the two-body currents "
                  "(SD), all the xenon isotopes",
        halo=_OHARE2021_HALO, window="flat [1e-4, 200] keV",
        notes="coarse reference: LZ form factors, not O'Hare's Gaussian SD form factor (nor the single isotope 131Xe "
              "of the SI fog); halo of NeutrinoFog WIMPFuncs.MeanInverseSpeed_SHM (sig_v = 167, v_esc = 533, "
              "v_lab = 245.6 km/s, lib/halo_table/README.md)",
        source="arXiv:2109.03116 (github.com/cajohare/NeutrinoFog)", mass_range=(0.01, 1e15)),
}

_DME_SIGNAL = "heavy mediator: O_1 contact, F_DM = 1, sigma_e = mu^2 c_1^2/(16 pi m_chi^2 m_e^2)"
_DME_MASSES = (5e-4, 100.)
REFERENCES.update({
    "XENONnT_2026_e": Reference(
        name="XENONnT_2026_e", target="Xe", limits=("e",), signal={"e": _DME_SIGNAL},
        responses="Essig2017", halo=_LZ_HALO, window="XENONnT E_ER in [0.04, 0.7] keV",
        notes="Essig2017: the ionization form factors of arXiv:1206.2644, 1703.00910 (wimprates v0.5.0 tables, "
              "lib/atomic_responses/Essig2017), 5 outer shells 4s ... 5p, as the collaboration (wimprates); ER signal "
              "efficiency not yet reported by XENONnT: efficiency 1 until it is",
        source="arXiv:2601.11296", mass_range=_DME_MASSES),
    "DAMICM2025": Reference(
        name="DAMICM2025", target="Si", limits=("e",), signal={"e": _DME_SIGNAL},
        responses="QCDark1", halo=_LZ_HALO, window="DAMIC-M sum_Q eps_Q R_Q",
        notes="QCDark1: the Si form factor of arXiv:2306.14944 (github.com/asingal14/QCDark efdb7d1, "
              "results/Si_final.hdf5) with the analytic MTF screening of Cappellini et al. (PRB 47, 9892) and the "
              "QCDark1 quadrature (references.qcdark1_reference_rate), as the collaboration; QCDark has no licence: the form factor is not shipped, only this table (generated with "
              "RAPIDD_QCDARK1_DIR, lib/crystal_responses/README.md); charge diffusion, pattern details and Earth "
              "shielding are not modelled",
        source="arXiv:2503.14617", mass_range=_DME_MASSES),
    "DarkSide50": Reference(
        name="DarkSide50", target="Ar", limits=("e",), signal={"e": _DME_SIGNAL},
        responses="Catena2019", halo=_LZ_HALO, window="DarkSide-50 4 - 170 e-",
        notes="Catena2019: the argon W_1 of arXiv:1912.08204 (lib/atomic_responses), the tables used by the "
              "collaboration (arXiv:1802.06998); all the argon shells",
        source="arXiv:2207.11968", mass_range=_DME_MASSES),
})
ELECTRON_REFERENCES = ("XENONnT_2026_e", "DAMICM2025", "DarkSide50")

# DM-electron neutrino fogs of B. Carew, A. R. Caddell, T. N. Maity, C. A. J. O'Hare, arXiv:2312.04303 (heavy
# mediator, SHM of arXiv:2105.00599, the paper's ref. 100): coarse references with the responses of the limit of the
# same target, efficiency 1 over the whole ionization signal
for _target, _responses, _experiment in (("Xe", "Essig2017", "XENONnT"), ("Si", "QCDark1", "DAMIC-M"),
                                         ("Ar", "Catena2019", "DarkSide-50")):
    _name = "Fog_e_Carew2023_%s" % _target
    REFERENCES[_name] = Reference(
        name=_name, target=_target, limits=("e",), signal={"e": _DME_SIGNAL}, responses=_responses, halo=_LZ_HALO,
        window="Q >= 1 (whole ionization signal)" if _target == "Si" else "n_e >= 1 (whole ionization signal)",
        notes="coarse reference: responses of the %s limit (%s%s), not the AMPSCI / DarkELF responses of "
              "arXiv:2312.04303" % (_experiment, _responses,
                                    ", QCDark1 quadrature and Ramanathan-Kurinsky 100 K yield" if _target == "Si"
                                    else ", all the tabulated shells"),
        source="arXiv:2312.04303", mass_range=_DME_MASSES)
FOG_E_REFERENCES = ("Fog_e_Carew2023_Xe", "Fog_e_Carew2023_Si", "Fog_e_Carew2023_Ar")

# references that reuse the inputs of another one
ALIASES = {"XLZD": "LZ2024"}


def resolve(reference):
    """Registry name of a reference (or of an alias, e.g. 'XLZD' -> 'LZ2024'); KeyError if unknown"""
    if reference in REFERENCES:
        return reference
    if reference in ALIASES:
        return ALIASES[reference]
    raise KeyError("unknown reference %s: choose from %s" % (reference, sorted(REFERENCES) + sorted(ALIASES)))


def window_counts(reference, spectrum):
    """Expected signal per unit exposure [events/kg/day] in the efficiency or window of the reference: for a
    DM-nucleon reference spectrum is dR/dE_R(E [keV]) [events/kg/day/keV], for a DM-electron reference the output of
    rapidd.electron.difrate_electron for its target"""
    ref = REFERENCES[resolve(reference)]
    if ref.window in _ELECTRON_WINDOWS:
        return float(_ELECTRON_WINDOWS[ref.window](spectrum))
    return float(_nucleon_window(ref.window)(spectrum))


def is_electron_reference(reference):
    return REFERENCES[resolve(reference)].window in _ELECTRON_WINDOWS


_XENONNT_SHELLS = ("4s", "4p", "4d", "5s", "5p")


def electron_reference_rate(reference, mDM, sigma):
    """difrate_electron of the reference signal model (heavy mediator, O_1 contact with sigma_e = sigma [cm^2],
    rho = 0.3 GeV/cm^3) with the responses of the reference and the loaded halo. The DM-electron coefficients are
    restored; the responses of the reference stay loaded."""
    import warnings
    from .core import Ce_LR_val
    from .electron import (CrystalTruncationWarning, QMaxTruncationWarning, Ce_val, coeff_from_sigma_e,
                           difrate_electron, set_any_Ecoeff)
    ref = REFERENCES[resolve(reference)]
    if ref.responses == "QCDark1":
        return qcdark1_reference_rate(mDM, sigma)
    saved = [(Ce_val(op), Ce_LR_val(op)) for op in range(16)]
    try:
        for op in range(16):
            set_any_Ecoeff(0., op)
            set_any_Ecoeff(0., op, interaction="long-range")
        set_any_Ecoeff(coeff_from_sigma_e(sigma, mDM), 1)
        shells = _XENONNT_SHELLS if ref.name == "XENONnT_2026_e" else None
        if ref.responses == "Catena2019" and _loaded_responses(ref.target) is None:
            from .core import read_atomic_responses
            read_atomic_responses(response_index=1, target=ref.target)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', CrystalTruncationWarning)
            warnings.simplefilter('ignore', QMaxTruncationWarning)
            return difrate_electron(RHO_REF, mDM, JCHI_REF, shells=shells, target=ref.target,
                                    responses=ref.responses)
    finally:
        for op, (cs, cl) in enumerate(saved):
            set_any_Ecoeff(cs, op)
            set_any_Ecoeff(cl, op, interaction="long-range")


@functools.lru_cache(maxsize=2)
def _qcdark1_screened_table(directory):
    """W_1 / eps_MTF^2 of the QCDark1 tables (qcdark1_to_rapidd.py) as (q, Delta E)"""
    return np.loadtxt(os.path.join(directory, "Si_W1_screened.txt"), comments="//").T


def qcdark1_reference_rate(mDM, sigma, halo=None):
    """
    Heavy-mediator dR/dDelta E of silicon with the QCDark1 form factor and MTF screening (the tables of
    rapidd.electron.qcdark1_dir) and the quadrature of QCDark1 and DAMIC-M: Simpson's rule on the q grid of the
    tables (d_rate of github.com/asingal14/QCDark, examples/damicm_dme_limit_rapidd.py), with the QCDark constants,
    eta(v_min) interpolated linearly in the halo table halo (the loaded one if None), rho = 0.3 GeV/cm^3 and
    sigma_e = sigma [cm^2]. The quadrature of difrate_electron (log-log interpolation of W_1 in q, accurate for
    smooth responses) gives a 4 - 6% lower rate with the jagged QCDark1 form factor. Returns a rate dict for
    window_counts / electron.difrate_dQ: E [keV], dRdE [events/kg/day/keV], target 'Si'.
    """
    from scipy.integrate import simpson
    from .core import CRYSTAL_CELL_MASS_AU, amu
    from .electron import qcdark1_dir
    alpha, m_e, c_kms, ev_cm = 1. / 137.03599908, 5.1099894e5, 299792.458, 50677.3093773
    kg_ev, sec_per_year = 5.609588e35, 60. * 60. * 24 * 365.25
    W = _qcdark1_screened_table(os.path.abspath(qcdark1_dir()))
    h = np.loadtxt(halo if halo is not None else (loaded_halo() or halo_path), skiprows=1)
    q = (0.01 + 0.02 * np.arange(W.shape[0])) * alpha * m_e
    E = 0.1 * np.arange(W.shape[1])
    m = mDM * 1e9
    mu = m * m_e / (m + m_e)
    vmin = q[:, None] / (2. * m) + E[None, :] / q[:, None]
    eta = np.interp(vmin * c_kms, h[:, 0], h[:, 1], left=h[0, 1], right=0.) * c_kms
    I = simpson(q[:, None] * eta * W, x=q, axis=0)
    M_cell = CRYSTAL_CELL_MASS_AU['Si'] * amu * 1e9
    rho_n, sig_n = RHO_REF * 1e9 / ev_cm**3, sigma * ev_cm**2
    with np.errstate(divide='ignore', invalid='ignore'):
        r = np.where(E > 0, (rho_n / m) * sig_n / (8. * mu**2) * I / M_cell / E, 0.)
    per_kg_year_ev = r * ev_cm * c_kms * 1e5 * sec_per_year * kg_ev
    return {'E': E[1:] * 1e-3, 'dRdE': per_kg_year_ev[1:] / 365.25 * 1e3, 'target': 'Si'}


def _loaded_responses(target):
    from .core import loaded_atomic_responses, loaded_crystal_responses, CRYSTAL_TARGETS
    if target in CRYSTAL_TARGETS:
        return loaded_crystal_responses(target)
    return loaded_atomic_responses(target, 1)


def _restore_responses(target, previous):
    """re-read the response tables previous (a directory of _loaded_responses; None: the default tables of RAPIDD)
    if others are loaded now"""
    from .core import CRYSTAL_TARGETS, atomic_resp_dir, crystal_resp_dir, read_atomic_responses, read_crystal_responses
    if previous is None:
        previous = crystal_resp_dir if target in CRYSTAL_TARGETS else os.path.join(atomic_resp_dir, 'atomic_response_1')
    if os.path.abspath(previous) == os.path.abspath(_loaded_responses(target) or ""):
        return
    if target in CRYSTAL_TARGETS:
        read_crystal_responses(previous, target)
    else:
        read_atomic_responses(os.path.dirname(previous), 1, target)


def reference_per_sigma(reference, limit, mDM):
    """N_ref/sigma [events/kg/day per cm^2] of a limit of the reference at the DM mass mDM [GeV], computed live with
    the reference signal model, responses, halo and window of the reference (rho = 0.3 GeV/cm^3, j_chi = 1/2).
    The loaded halo table and the RAPIDD coefficients are restored. Used by the table generator and the tests: MadDM
    reads the tables (reference_table)."""
    from .chiral_eft import reference_spectrum
    name = resolve(reference)
    ref = REFERENCES[name]
    if limit not in ref.limits:
        raise KeyError("%s has no limit %s: %s" % (name, limit, ref.limits))
    previous = loaded_halo()
    electron = is_electron_reference(name)
    previous_responses = _loaded_responses(ref.target) if electron else None
    read_halo(ref.halo)
    try:
        if electron:
            spectrum = electron_reference_rate(name, mDM, _SIGMA_NORM)
        else:
            spectrum = reference_spectrum(name, limit, mDM, _SIGMA_NORM, JCHI_REF, RHO_REF)
        return window_counts(name, spectrum) / _SIGMA_NORM
    finally:
        read_halo(previous if previous is not None else halo_path)
        if electron:
            _restore_responses(ref.target, previous_responses)


########################################################################################
# Tables
########################################################################################
def reference_table_path(reference):
    return os.path.join(REFERENCE_COUNTS_DIR, "%s.dat" % resolve(reference))


def _first_nonzero_mass(name, limit, masses):
    """Bisection of the first DM mass with a nonzero reference signal, between the last zero and the first nonzero
    of masses (None if all zero)"""
    values = [reference_per_sigma(name, limit, m) for m in masses]
    nz = [i for i, v in enumerate(values) if v > 0]
    if not nz:
        return None
    i = nz[0]
    if i == 0:
        return masses[0]
    lo, hi = masses[i - 1], masses[i]
    for _ in range(50):
        mid = np.sqrt(lo * hi)
        if reference_per_sigma(name, limit, mid) > 0:
            hi = mid
        else:
            lo = mid
        if hi / lo - 1. < 1e-7:
            break
    return hi


def default_masses(reference, points=None):
    """Log grid of DM masses [GeV] over the mass range of the reference (default: at least 300 points and 50 per
    decade), with a dense grid above the first nonzero mass of each limit (where N_ref/sigma is steep)"""
    ref = REFERENCES[resolve(reference)]
    lo, hi = ref.mass_range
    if points is None:
        points = max(300, int(round(50. * np.log10(hi / lo))))
    base = np.geomspace(lo, hi, points)
    extra = []
    for limit in ref.limits:
        m0 = _first_nonzero_mass(ref.name, limit, np.geomspace(lo, hi, 120))
        if m0 is not None:
            extra.append(m0 * (1. + np.geomspace(1e-5, 2., 400)))
            extra.append([m0 * (1. - 1e-6)])
    m = np.unique(np.concatenate([base] + [np.asarray(e) for e in extra]))
    return m[(m >= lo) & (m <= hi)]


def _rapidd_commit():
    root = os.path.abspath(os.path.join(base_dir, '..'))
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True,
                                check=True).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain", "--", "rapidd", "lib/nuclear_responses",
                                "lib/atomic_responses", "lib/crystal_responses", "lib/halo_table",
                                "lib/efficiency_tables"], cwd=root, capture_output=True, text=True).stdout.strip()
        return commit + (" (with uncommitted changes)" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _header(ref):
    lines = ["N_ref(sigma)/sigma [events/kg/day per cm^2] of the reference %s" % ref.name,
             "source: %s" % ref.source,
             "target: %s" % ref.target,
             "reference signal model per limit: %s" % ", ".join("%s: %s" % (k, ref.signal[k]) for k in ref.limits),
             "responses: %s" % ref.responses,
             "halo: %s (rho = 0.3 GeV/cm^3)" % os.path.basename(ref.halo),
             "efficiency / window: %s = %s" % (ref.window, WINDOWS[ref.window]),
             "DM spin: j_chi = 1/2",
             "notes: %s" % ref.notes,
             "generator: python -m rapidd.references %s (rapidd.references.write_reference_table)" % ref.name,
             "RAPIDD commit: %s" % _rapidd_commit(),
             "interpolation: log-log in mDM; 0 below the first nonzero mass, no value above the grid",
             "columns: mDM [GeV] %s" % " ".join(ref.limits)]
    return "\n".join(lines)


def write_reference_table(reference, masses=None, path=None):
    """Write the table N_ref/sigma (reference_per_sigma) of every limit of the reference on the DM masses (default:
    default_masses) to path (default: lib/reference_counts/<reference>.dat). Returns the path."""
    name = resolve(reference)
    ref = REFERENCES[name]
    masses = default_masses(name) if masses is None else np.asarray(masses, dtype=float)
    data = np.column_stack([masses] + [[reference_per_sigma(name, k, m) for m in masses] for k in ref.limits])
    path = reference_table_path(name) if path is None else path
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    np.savetxt(path, data, fmt="%.9e", header=_header(ref))
    load_reference_table.cache_clear()
    return path


@functools.lru_cache(maxsize=None)
def load_reference_table(reference):
    """{'mDM': masses, 'limits': limits, 'values': array (masses x limits)} of the shipped table of the reference"""
    name = resolve(reference)
    t = np.atleast_2d(np.loadtxt(reference_table_path(name)))
    return {"mDM": t[:, 0], "limits": REFERENCES[name].limits, "values": t[:, 1:]}


def reference_table(reference, limit, mDM):
    """N_ref/sigma [events/kg/day per cm^2] of a limit of the reference at the DM mass mDM [GeV], interpolated
    log-log in the shipped table: 0 below the first nonzero mass (and below the grid if the table starts at 0), nan
    above the grid (or below it if the table starts with a nonzero value), never negative nor inf"""
    t = load_reference_table(reference)
    v = t["values"][:, t["limits"].index(limit)]
    m = t["mDM"]
    mDM = float(mDM)
    if not (np.isfinite(mDM) and mDM > 0.) or mDM > m[-1]:
        return float("nan")
    positive = v > 0.
    if not positive.any():
        return 0.
    i0 = int(np.argmax(positive))
    if mDM < m[0] and i0 == 0:
        return float("nan")
    if mDM < m[i0]:
        return 0.
    mm, vv = np.log(m[positive]), np.log(v[positive])
    return float(np.exp(np.interp(np.log(mDM), mm, vv)))


def tables_to_write(argv):
    """references of the generator arguments (['all'] for all of them); with 'all', those needing the QCDark1 tables
    (not shipped) are skipped when RAPIDD_QCDARK1_DIR is not set"""
    from .electron import QCDARK1_DIR_ENV
    if argv != ["all"]:
        return [resolve(name) for name in argv]
    names = list(REFERENCES)
    if not os.environ.get(QCDARK1_DIR_ENV):
        skipped = [n for n in names if REFERENCES[n].responses == "QCDark1"]
        print("skipped (set %s to the QCDark1 tables, lib/crystal_responses/README.md): %s"
              % (QCDARK1_DIR_ENV, ", ".join(skipped)))
        names = [n for n in names if n not in skipped]
    return names


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        print("usage: python -m rapidd.references <reference|all> ...  (references: %s)" % ", ".join(REFERENCES))
        return 1
    for name in tables_to_write(argv):
        print("%s -> %s" % (name, write_reference_table(name)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
