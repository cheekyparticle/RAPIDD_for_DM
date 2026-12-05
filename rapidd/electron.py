"""DM-electron scattering in Xenon and Argon (target="Xe" or "Ar") for the NREFT operators of arXiv:1912.08204
(Catena, Emken, Spaldin, Tarantino).

Conventions
-----------
- Amplitude: M = sum_i c_i(q) <O_i>, c_i(q) = c_i^s + (q_ref/q)^2 c_i^l, with q_ref = alpha m_e,
  dimensionless c_i^s (contact) and c_i^l (long-range). Operators O_1, O_3 ... O_15 of Tab. I
  (DM spin 1/2); O_2, O_16 and O_17 ... O_20 do not enter the DM responses of the paper.
- jchi is the DM spin (MadDM dm_spin = 2 jchi + 1): the operators with S_chi vanish for jchi = 0.
- The rate is dR/dlnE = n_chi/(128 pi mchi^2 m_e^2) int dq q sum_j R_j W_j (Eqs. (ionization
  spectrum) and (RW)), with the atomic responses W_1 ... W_4 of the 11 Xenon shells (target="Xe",
  default) or of the 5 Argon shells (target="Ar": rates only, no detector response).
- The q integral is truncated at q_max = Q_MAX_GEV = 1 MeV ~ 2 m_e (end of the atomic response
  tables, as in DarkARC, DarkART and arXiv:1912.08204): above it the NREFT and the non-relativistic
  electron wave functions are not valid. For mDM > 0.3 GeV a QMaxTruncationWarning gives the
  fraction of the contact rates of O_3, O_5, O_6, O_13, O_14, O_15 coming from q > 1 MeV (see
  QMAX_LOST_FRACTION); O_1 and O_4 (the operators used by MadDM) are not affected.
- Units: masses in GeV, energies in keV, rates in events/kg/day(/keV), rhoDM in GeV/cm^3.
- The halo table must contain halo(vmin, 2) (i >= 2) for the operators depending on v_el^perp.
- W_2: by default with the sign corrected in arXiv:2405.04855 (Liang et al.); set_w2_sign("Catena")
  uses the sign of arXiv:1912.08204 (affects O_7, O_8, O_12, O_13, O_14).

Silicon (target="Si", crystal)
------------------------------
- Rate of R. Catena, T. Emken, M. Matas, N. A. Spaldin, E. Urdshals, arXiv:2105.02233 (Eq. R_crystal_2D): the
  atomic formula with the unit cell (2 Si atoms) as target, the deposited energy Delta E in
  vmin = Delta E/q + q/(2 mchi) and the first crystal response W_1 only, from the QCDark2 RPA dielectric functions
  (C. Dreyer, R. Essig, M. Fernandez-Serra, M. Hott, A. Singal, arXiv:2603.12326, github.com/meganhott/QCDark2):
  W_1 = Delta E q^2 V_cell Im eps/(pi^2 alpha), with the normalization of DarkELF (S. Knapen, J. Kozaczuk, T. Lin,
  arXiv:2104.12786, Eq. 16) (lib/crystal_responses, read with read_crystal_responses). Grid: q = 0.01 ... 25.01 alpha m_e (93 keV),
  Delta E = 0 ... 50 eV (valence and 3s, 3p bands; no Si 2p).
- Couplings: only c_1, c_4, c_6, c_9, c_10, c_11 (contact and long-range), whose DM response is R_1 alone. The other
  operators need the crystal responses W_2 ... W_5, not available: UnsupportedCrystalCouplingError.
- Screening, following R. Catena and N. A. Spaldin, arXiv:2402.06817 (RPA, non-spin-polarised material): the
  couplings to the electron density (c_1, c_11) are screened, W_1 from Im[-1/eps] with local field effects (as in
  QCDark2); the couplings to the electron spin (c_4, c_6, c_9, c_10) are not screened and use the
  independent-particle response, W_1 from Im eps without local field effects (neglected in arXiv:2402.06817).
  screening=False uses Im eps (with local field effects) for the density couplings (unscreened literature).
- Truncation: CrystalTruncationWarning when the rate near q = 25 alpha m_e or Delta E = 50 eV is not negligible.
- Ionization: number Q of electron-hole pairs with the probabilities p_Q(Delta E) of K. Ramanathan and N. Kurinsky
  (arXiv:2004.10709, 100 K, table p100K.dat of the arXiv source), see difrate_dQ.

Inelastic DM (delta = m_chi2 - m_chi1 [keV], all the targets)
--------------------------------------------------------------
- chi_1 + e -> chi_2 + e with delta > 0 (endothermic) or delta < 0 (exothermic, de-excitation of chi_1 = the heavier
  state). Energy conservation reads Delta E + delta = q.v - q^2/(2 mchi), with Delta E = E_B + E_e (atoms) or the
  deposited energy (crystals): the rate is the elastic one with Delta E -> Delta E + delta on the DM side only,
  vmin = |(Delta E + delta)/q + q/(2 mchi)| and v_el^perp . q = Delta E + delta - q^2/(2 m_e) in the DM responses,
  while the atomic and crystal responses stay at the physical Delta E > 0.
- The Galilean invariant v_el^perp = v - q/(2 mu) - k/m_e of arXiv:1912.08204 does not depend on delta and its
  longitudinal part is kept explicitly: the couplings c_i are those of the elastic case, without the delta dependent
  (imaginary) couplings of the transverse basis of arXiv:1409.0536 used for the DM-nucleus rate (set_any_N_EFT_coeff).
  Couplings matched in that basis must be converted back (remove the delta/q^2 terms) before set_any_Ecoeff.
- Exothermic: Delta E + delta < 0 is allowed (energy released by the DM), vmin = 0 at q* = sqrt(2 mchi |Delta E +
  delta|): the spectrum extends to Delta E ~ |delta| + mu v^2/2 and the rate moves to larger q. The q integral stops at
  the end of the tables (1 MeV for atoms, 25 alpha m_e for silicon), so InelasticQMaxWarning is issued for the atomic
  targets when q* at the lowest Delta E is beyond 1 MeV (for silicon CrystalTruncationWarning measures the rate at the
  edges of the tables). The QMaxTruncationWarning fractions refer to the elastic rate.
- The kinematics uses m_chi1 (corrections O(delta/mchi)); mchi + delta > 0 is required.
"""
import warnings

import numpy as np

import os

from .core import (set_any_Ecoeff, set_w2_sign, w2_sign, read_atomic_responses, difrate_electron_dEr_all, difrate_dS2,
                   calc_halo, read_halo, Ce_val, M_ELECTRON, XE_SHELLS, N_SHELL_XE, N_ATOMIC_RESP,
                   ELECTRON_OPERATORS, ELECTRON_INTERACTIONS, ELECTRON_TARGETS, ELECTRON_TARGET_SHELLS, AR_SHELLS,
                   ELECTRON_TARGET_BINDING_ENERGIES,
                   CRYSTAL_TARGETS, CRYSTAL_OPERATORS, CRYSTAL_DENSITY_OPERATORS, CRYSTAL_SPIN_OPERATORS,
                   CRYSTAL_Q_EDGE_AME, CRYSTAL_DE_EV, crystal_resp_dir, crystal_unsupported_coeffs,
                   difrate_electron_crystal, read_crystal_responses, crystal_responses_loaded)
from .core import halo_path as core_halo_path
from .stats import poisson_upper_limit

ALPHA_EM = 7.2973525643e-3                   # fine-structure constant (CODATA 2022)
E_CHARGE = np.sqrt(4. * np.pi * ALPHA_EM)    # electron charge (natural units)
GEV2_TO_CM2 = 3.893793721e+8 * 1.e-36        # (hbar c)^2: GeV^-2 -> cm^2, as in phys_consts.h
XE_SHELLS_PAPER = ("4s", "4p", "4d", "5s", "5p")  # Xenon shells used in arXiv:1912.08204
AR_SHELLS_PAPER = AR_SHELLS                       # Argon: all the occupied shells, as in arXiv:1912.08204
ELECTRON_MODELS = ("anapole", "magnetic_dipole", "electric_dipole")
ELECTRON_EXPERIMENTS = ("Xenon10", "Xenon1T")

# halo parameters of arXiv:1912.08204 (App. E)
PAPER_HALO = {'rhoDM': 0.4, 'v0': 220., 'vesc': 544., 've': 244.}


########################################################################################
# Truncation of the q integral at q_max = 1 MeV
########################################################################################
Q_MAX_GEV = 1.0e-3            # end of the q grid of the atomic responses (as Q_MAX_GEV in atomic_resp.h)
QMAX_WARNING_MASS = 0.3       # GeV: above it QMaxTruncationWarning is issued
QMAX_OPERATORS = (3, 5, 6, 13, 14, 15)
# Indicative fraction of the rate from q > 1 MeV for a single contact coefficient (Xenon, shells 3s ... 5p,
# rho and halo of arXiv:1912.08204, E_e < 9.7 keV), from DarkART tables extended in q up to 5.29 MeV
# (> the kinematic end point at 1 GeV): mDM [GeV] -> {operator: lost fraction}. O_1 and O_4 lose less
# than 2e-4 at 1 GeV. O_3 and O_5 (equal for jchi = 1/2), O_13 and O_14 coincide.
QMAX_LOST_FRACTION = {
    0.3: {3: 0.0001, 5: 0.0001, 6: 0.0018, 13: 0.0018, 14: 0.0018, 15: 0.0019},
    0.4: {3: 0.0010, 5: 0.0010, 6: 0.0149, 13: 0.0147, 14: 0.0147, 15: 0.0164},
    0.5: {3: 0.0038, 5: 0.0038, 6: 0.0428, 13: 0.0414, 14: 0.0414, 15: 0.0549},
    0.7: {3: 0.0153, 5: 0.0153, 6: 0.1293, 13: 0.1219, 14: 0.1219, 15: 0.1865},
    1.0: {3: 0.0389, 5: 0.0389, 6: 0.2695, 13: 0.2514, 14: 0.2514, 15: 0.3797},
}


class QMaxTruncationWarning(UserWarning):
    '''The DM-electron rate misses the contribution of q > Q_MAX_GEV = 1 MeV ~ 2 m_e'''


_qmax_warned = set()


def qmax_lost_fraction(op, mDM):
    '''
    Indicative fraction of the contact rate of op lost with q <= 1 MeV (QMAX_LOST_FRACTION,
    interpolated linearly in ln mDM; 0 for the operators not in QMAX_OPERATORS).
    Returns (fraction, is_lower_bound): above 1 GeV the value at 1 GeV, a lower bound.
    '''
    if op not in QMAX_OPERATORS:
        return 0., False
    ms = np.array(sorted(QMAX_LOST_FRACTION))
    fs = np.array([QMAX_LOST_FRACTION[m][op] for m in ms])
    if mDM >= ms[-1]:
        return float(fs[-1]), mDM > ms[-1]
    if mDM <= ms[0]:
        return float(fs[0]) * (mDM / ms[0])**4, False
    return float(np.interp(np.log(mDM), np.log(ms), fs)), False


def _qmax_mass_bin(mDM):
    '''Bin of mDM between the masses of QMAX_LOST_FRACTION (one warning per bin)'''
    return int(np.searchsorted(sorted(QMAX_LOST_FRACTION), mDM))


def check_qmax_truncation(mDM, target="Xe"):
    '''
    Warn (QMaxTruncationWarning) if mDM > QMAX_WARNING_MASS and a contact coefficient of O_3, O_5,
    O_6, O_13, O_14 or O_15 is set: the q integral stops at q = 1 MeV ~ 2 m_e, where the NREFT and
    the non-relativistic wave functions lose validity, and these rates grow with q. Issued once per
    (target, operators, mass bin of QMAX_LOST_FRACTION). Returns the operators concerned.
    '''
    if mDM <= QMAX_WARNING_MASS:
        return ()
    ops = tuple(op for op in QMAX_OPERATORS if Ce_val(op) != 0.)
    if not ops:
        return ops
    key = (target, ops, _qmax_mass_bin(mDM))
    if key in _qmax_warned:
        return ops
    _qmax_warned.add(key)
    lost = []
    for op in ops:
        f, lower = qmax_lost_fraction(op, mDM)
        lost.append("O_%d %s%.2g%%" % (op, "> " if lower else "~", 100. * f))
    warnings.warn("DM-electron rate for mDM = %g GeV with contact coefficients of %s: the q integral is truncated "
                  "at q = 1 MeV ~ 2 m_e (end of the atomic response tables), where the NREFT and the "
                  "non-relativistic electron wave functions lose validity. Indicative fraction of the rate "
                  "from q > 1 MeV for each operator alone (Xenon, contact): %s."
                  % (mDM, ", ".join("O_%d" % op for op in ops), ", ".join(lost)),
                  QMaxTruncationWarning, stacklevel=3)
    return ops


########################################################################################
# Silicon (crystal) target
########################################################################################
ELECTRON_RATE_TARGETS = ELECTRON_TARGETS + CRYSTAL_TARGETS
# Ramanathan-Kurinsky ionization probabilities at 100 K (arXiv:2004.10709, supplemental p100K.dat): Delta E [eV],
# p_n for n = 1 ... 20 electron-hole pairs
SI_IONIZATION_TABLE = os.path.join(crystal_resp_dir, "Si_ionization_p100K.dat")
CRYSTAL_EDGE_WARNING = 0.02    # CrystalTruncationWarning above this fraction of the rate at the q or Delta E edge
CRYSTAL_E_EDGE_EV = 45.        # Delta E edge region: 45 < Delta E <= 50 eV


class InelasticQMaxWarning(UserWarning):
    '''Exothermic DM-electron rate: the q where vmin = 0 is beyond the end of the atomic response tables (1 MeV)'''


_inelastic_qmax_warned = set()


def check_inelastic_delta(mDM, delta):
    '''ValueError unless mchi2 = mDM + delta > 0 (mDM [GeV], delta [keV])'''
    if not np.isfinite(delta):
        raise ValueError("delta must be finite")
    if mDM + delta * 1e-6 <= 0:
        raise ValueError("The mass of chi_2, mDM + delta = %g GeV, must be > 0" % (mDM + delta * 1e-6))


def check_inelastic_qmax(mDM, delta, target="Xe"):
    '''
    Warn (InelasticQMaxWarning) for an exothermic splitting (delta < 0) if q* = sqrt(2 mDM (|delta| - E_B)), the
    q where vmin = 0 for the lowest deposited energy (E_e = 0) of the outermost shell, is beyond the q range of the
    atomic tables (Q_MAX_GEV = 1 MeV): the most populated part of the halo then contributes at q > 1 MeV, where the
    rate is not computed (and the non-relativistic treatment is not valid). Issued once per (target, mDM, delta).
    Returns q* [GeV] (0 if delta >= 0 or |delta| below the smallest binding energy).
    '''
    if delta >= 0:
        return 0.
    EB = min(ELECTRON_TARGET_BINDING_ENERGIES[target])  # GeV
    dE_dm = EB - abs(delta) * 1e-6
    if dE_dm >= 0:
        return 0.
    qstar = np.sqrt(2. * mDM * abs(dE_dm))
    key = (target, float(mDM), float(delta))
    if qstar > Q_MAX_GEV and key not in _inelastic_qmax_warned:
        _inelastic_qmax_warned.add(key)
        warnings.warn("Exothermic DM-electron rate in %s for mDM = %g GeV, delta = %g keV: vmin = 0 at q* = %.3g MeV, "
                      "beyond the end of the atomic response tables (q = 1 MeV ~ 2 m_e, limit of the non-relativistic "
                      "treatment); the rate from q > 1 MeV is not included and can be a large part of the total."
                      % (target, mDM, delta, qstar * 1e3), InelasticQMaxWarning, stacklevel=3)
    return float(qstar)


class UnsupportedCrystalCouplingError(ValueError):
    '''A coupling needing the crystal responses W_2 ... W_5 (not available) is set for a crystal target'''


class CrystalTruncationWarning(UserWarning):
    '''The crystal rate misses q > 25 alpha m_e or Delta E > 50 eV (end of the tables)'''


_crystal_warned = set()


def check_crystal_couplings(target="Si"):
    '''
    Raise UnsupportedCrystalCouplingError if a coefficient (contact or long-range) of O_3, O_5, O_7, O_8, O_12 ...
    O_15 is set: their DM responses need the crystal responses W_2 ... W_5 (arXiv:2105.02233), not available for
    the QCDark2 silicon response (only W_1, which cannot be combined with other W_j without breaking their
    cancellations). Supported: c_1, c_4, c_6, c_9, c_10, c_11.
    '''
    ops = crystal_unsupported_coeffs()
    if ops:
        raise UnsupportedCrystalCouplingError(
            "DM-electron rate in %s: the couplings %s need the crystal responses W_2 ... W_5, not available (only "
            "W_1 from the QCDark2 dielectric function). Supported: %s."
            % (target, ", ".join("c_%d" % o for o in ops), ", ".join("c_%d" % o for o in CRYSTAL_OPERATORS)))


def crystal_edge_fractions(rate):
    '''
    Fractions of the total rate of difrate_electron (crystal target) from the last 10% of the q grid
    (q > 22.5 alpha m_e) and from 45 < Delta E <= 50 eV: indicators of the rate lost at q > 25 alpha m_e and
    Delta E > 50 eV (not computed). Returns (q_fraction, E_fraction).
    '''
    tot = np.sum(rate['dRdE'])
    if tot <= 0:
        return 0., 0.
    return (float(np.sum(rate['dRdE_qedge']) / tot),
            float(np.sum(rate['dRdE'][rate['E'] * 1e3 > CRYSTAL_E_EDGE_EV]) / tot))


def check_crystal_truncation(rate, mDM):
    '''
    Warn (CrystalTruncationWarning) if more than CRYSTAL_EDGE_WARNING of the crystal rate comes from the edge of the
    tables (crystal_edge_fractions): the rate from q > 25 alpha m_e ~ 93 keV and Delta E > 50 eV (Si 2p and
    above) is missing (heavy mediator, large mDM; e.g. contact c_6, growing as q^4, has 22% of its rate from
    q > 22.5 alpha m_e at 1 GeV, while contact c_1 has 0.8% and 1.6% at the q and Delta E edges). The fractions
    are indicators, not estimates of the missing rate. Issued once per (target, edge, quarter decade of mDM).
    Returns (q_fraction, E_fraction).
    '''
    fq, fE = crystal_edge_fractions(rate)
    for kind, f, what in (("q", fq, "q in [22.5, 25] alpha m_e (the tables stop at q = 25 alpha m_e ~ 93 keV)"),
                          ("E", fE, "Delta E in [45, 50] eV (the tables stop at Delta E = 50 eV, no Si 2p; the rate per "
                                    "e-h pair for Q <= 10 is not affected)")):
        if f <= CRYSTAL_EDGE_WARNING:
            continue
        key = (rate['target'], kind, int(np.floor(4. * np.log10(mDM))))
        if key in _crystal_warned:
            continue
        _crystal_warned.add(key)
        warnings.warn("DM-electron rate in %s for mDM = %g GeV: %.2g%% of the rate comes from %s; the rate beyond "
                      "the end of the tables is not included (indicatively of the same order)."
                      % (rate['target'], mDM, 100. * f, what), CrystalTruncationWarning, stacklevel=4)
    return fq, fE


def _difrate_crystal(rhoDM, mDM, jchi, shells, resp, m_e, target, screening, delta=0.0):
    if shells is not None:
        raise ValueError(f"{target} is a crystal target: shells must be None")
    if resp not in (None, 1) and list(np.atleast_1d(resp)) != [1]:
        raise ValueError(f"{target} is a crystal target: only R_1 W_1 (resp = 1 or None)")
    check_crystal_couplings(target)
    if not crystal_responses_loaded(target):
        read_crystal_responses(target=target)
    E, rate, edge = difrate_electron_crystal(rhoDM, mDM, jchi, m_e, screening=screening, target=target, delta=delta)
    E_keV = E[1:] * 1e6
    dRdE = rate[1:] / 1e6
    res = {'E': E_keV, 'dRdE': dRdE, 'dRdlnE': E_keV * dRdE, 'dRdE_qedge': edge[1:] / 1e6,
           'E_GeV': E[1:], 'target': target, 'screening': bool(screening), 'delta': float(delta)}
    check_crystal_truncation(res, mDM)
    return res


def read_ionization_table(path=SI_IONIZATION_TABLE):
    '''Ionization probabilities: Delta E [eV] (n_E) and p_Q(Delta E) (Q_max x n_E), Q = 1 ... Q_max'''
    t = np.loadtxt(path)
    return t[:, 0], t[:, 1:].T


def difrate_dQ(rate, Q_max=10, table=SI_IONIZATION_TABLE):
    '''
    Rate per number Q of electron-hole pairs [events/kg/day], Q = 1 ... Q_max, from dR/dDelta E of difrate_electron
    (crystal target): R_Q = sum_i dR/dDelta E(Delta E_i) dDelta E p_Q(Delta E_i) on the Delta E grid (0.1 eV), with
    p_Q linearly interpolated in the ionization table (default: Ramanathan-Kurinsky 100 K, arXiv:2004.10709) and
    Delta E restricted to its range (1.1 ... 50 eV), as recoil_spectrum of QCDark2.
    Returns {'Q': array, 'dRdQ': array}.
    '''
    if rate.get('target') not in CRYSTAL_TARGETS:
        raise ValueError("difrate_dQ needs the rate of a crystal target (target='Si')")
    Et, p = read_ionization_table(table)
    if Q_max > p.shape[0]:
        raise ValueError("Q_max must be <= %d (columns of the ionization table)" % p.shape[0])
    E_eV = np.round(rate['E'] * 1e3, 5)
    sel = (E_eV >= Et.min()) & (E_eV <= Et.max())
    w = rate['dRdE'][sel] * 1e-3 * CRYSTAL_DE_EV   # events/kg/day/eV * eV
    dRdQ = np.array([np.sum(w * np.interp(E_eV[sel], Et, p[n])) for n in range(Q_max)])
    return {'Q': np.arange(1, Q_max + 1), 'dRdQ': dRdQ}


def q_ref(m_e=M_ELECTRON):
    '''Reference momentum q_ref = alpha m_e [GeV] of the long-range couplings'''
    return ALPHA_EM * m_e


def reduced_mass(m1, m2):
    return m1 * m2 / (m1 + m2)


def write_paper_halo(table_path, profile="SHM", i=2):
    '''
    Write the halo table of arXiv:1912.08204 (SHM with v0 = 220 km/s, vesc = 544 km/s and
    Earth speed v_E = 244 km/s) with the integrals up to halo(vmin, i).
    The local density of the paper is PAPER_HALO['rhoDM'] = 0.4 GeV/cm^3.
    '''
    calc_halo(table_path, profile=profile, vesc=PAPER_HALO['vesc'], v0=PAPER_HALO['v0'],
              ve=PAPER_HALO['ve'], i=i)


def _shell_indices(shells, target="Xe"):
    if target not in ELECTRON_TARGETS:
        raise ValueError(f"Unknown DM-electron target {target}: choose from {ELECTRON_RATE_TARGETS}")
    names = ELECTRON_TARGET_SHELLS[target]
    if shells is None:
        return list(range(len(names)))
    idx = []
    for s in shells:
        if isinstance(s, str):
            if s not in names:
                raise ValueError(f"Unknown {target} shell {s}: choose from {names}")
            idx.append(names.index(s))
        else:
            if not 0 <= int(s) < len(names):
                raise ValueError(f"Shell index {s} out of range [0, {len(names) - 1}]")
            idx.append(int(s))
    return sorted(set(idx))


def resp_mask(resp=None):
    '''Bit mask of the terms R_j W_j: None -> all, j -> only R_j W_j, iterable -> the listed ones'''
    if resp is None:
        return 2**N_ATOMIC_RESP - 1
    js = [resp] if np.ndim(resp) == 0 else list(resp)
    mask = 0
    for j in js:
        if not 1 <= int(j) <= N_ATOMIC_RESP:
            raise ValueError(f"Response index {j} must be in [1, {N_ATOMIC_RESP}]")
        mask |= 1 << (int(j) - 1)
    return mask


def difrate_electron(rhoDM, mDM, jchi=0.5, shells=None, resp=None, m_e=M_ELECTRON, target="Xe", screening=True,
                     delta=0.0):
    '''
    Differential ionization rate of Xenon, Argon or silicon for the DM-electron coefficients set with
    set_any_Ecoeff (contact and long-range). Requires read_halo and read_atomic_responses (with
    the same target). For mDM > 0.3 GeV and contact O_3, O_5, O_6, O_13, O_14, O_15 a
    QMaxTruncationWarning is issued (q <= 1 MeV, see check_qmax_truncation).

    Parameters
    ----------
    rhoDM : float
        Local DM density [GeV/cm^3].
    mDM : float
        DM mass [GeV].
    jchi : float
        DM spin (1/2 for the operators of arXiv:1912.08204, 0 for scalar DM).
    shells : iterable of str/int or None
        Shells to include (names as in XE_SHELLS / AR_SHELLS or indices). None: all the shells
        (Xenon: 11, as in MadDM; Argon: 5); XE_SHELLS_PAPER: the 5 outer Xenon shells used in
        arXiv:1912.08204 (for Argon the paper uses all the shells, AR_SHELLS_PAPER).
    resp : int, iterable of int or None
        Keep only the terms R_j W_j with j in resp (None: all). Single terms can be negative.
    m_e : float
        Electron mass [GeV].
    target : {"Xe", "Ar", "Si"}
        Target (default Xenon). "Si": silicon crystal (see the module docstring), with the deposited energy
        Delta E in place of E, no shells, only c_1, c_4, c_6, c_9, c_10, c_11 (UnsupportedCrystalCouplingError
        otherwise); the crystal responses are read if needed.
    screening : bool
        Silicon only: RPA screening of the density couplings c_1, c_11 (default); False: unscreened.
    delta : float
        DM mass splitting m_chi2 - m_chi1 [keV] (0: elastic, > 0: endothermic, < 0: exothermic), as in
        difrate_dER; mDM + delta > 0. See "Inelastic DM" in the module docstring (InelasticQMaxWarning).

    Returns
    -------
    For "Si": dict with E (Delta E [keV], 0.1 ... 50 eV), dRdE [events/kg/day/keV], dRdlnE, dRdE_qedge (part of
    dRdE from q > 22.5 alpha m_e), E_GeV, target, screening (see difrate_dQ for the rate per e-h pair).
    For "Xe" and "Ar": dict with
        k, E : outgoing electron momentum and energy [keV] (GRIDSIZE_K points)
        dRdE, dRdlnE : total over the selected shells [events/kg/day/keV], [events/kg/day]
        dRdE_shell, dRdlnE_shell : dict shell name -> array, for the selected shells
        E_GeV, rate_shell : grids [GeV] (GRIDSIZE_K+1) and per-shell dR/dE [events/kg/day/GeV]
            of all the shells of the target (zero for the shells not selected), input of
            difrate_dS2 (Xenon only)
        target : the target
    '''
    if mDM <= 0 or rhoDM < 0:
        raise ValueError("mDM must be > 0 and rhoDM >= 0")
    check_inelastic_delta(mDM, delta)
    if target in CRYSTAL_TARGETS:
        return _difrate_crystal(rhoDM, mDM, jchi, shells, resp, m_e, target, screening, delta)
    idx = _shell_indices(shells, target)
    check_qmax_truncation(mDM, target)
    check_inelastic_qmax(mDM, delta, target)
    names = ELECTRON_TARGET_SHELLS[target]
    k, E, rate_shell = difrate_electron_dEr_all(rhoDM, mDM, jchi, m_e, resp_mask=resp_mask(resp), target=target,
                                                delta=delta)
    keep = np.zeros(len(names), dtype=bool)
    keep[idx] = True
    rate_shell = np.where(keep[:, None], rate_shell, 0.)
    E_keV = E[:-1] * 1e6
    dRdE_shell = {names[s]: rate_shell[s] / 1e6 for s in idx}
    dRdE = rate_shell.sum(axis=0) / 1e6
    return {'k': k[:-1] * 1e6, 'E': E_keV, 'dRdE': dRdE, 'dRdlnE': E_keV * dRdE,
            'dRdE_shell': dRdE_shell,
            'dRdlnE_shell': {s: E_keV * r for s, r in dRdE_shell.items()},
            'E_GeV': E, 'rate_shell': rate_shell, 'target': target, 'delta': float(delta)}


def total_rate_electron(rhoDM, mDM, jchi=0.5, shells=None, resp=None, m_e=M_ELECTRON, rate=None, target="Xe",
                        delta=0.0):
    '''
    Total ionization rate [events/kg/day]: integral of dR/dlnE over ln E on the grid of
    difrate_electron (trapezoidal rule in ln E, from E = 0.01 eV to the kinematic end point).
    If rate (the output of difrate_electron) is given, the other arguments are ignored.
    The XENON10 response integrates the same spectrum (power-law interpolation between the grid
    points, from the first to the last point of the grid).
    target: "Xe" (default), "Ar" or "Si" (trapezoidal rule in Delta E for silicon). delta: DM mass splitting [keV].
    '''
    if rate is None:
        rate = difrate_electron(rhoDM, mDM, jchi=jchi, shells=shells, resp=resp, m_e=m_e, target=target, delta=delta)
    if rate.get('target') in CRYSTAL_TARGETS:  # linear Delta E grid: trapezoidal rule in Delta E
        return float(np.trapezoid(rate['dRdE'], rate['E']))
    return float(np.trapezoid(rate['dRdlnE'], np.log(rate['E'])))


def electron_signal(experiment, rhoDM=None, mDM=None, jchi=0.5, shells=None, m_e=M_ELECTRON, rate=None, delta=0.0):
    '''
    S2 signal of the DM-electron scattering for the coefficients set.

    Parameters
    ----------
    experiment : {"Xenon10", "Xenon1T"} (case insensitive)
        Xenon10: 7 S2 bins (15 kg day, arXiv:1703.00910 detector model).
        Xenon1T: S2-only data release response (s2_response_er.csv) and the mass
        dependent ROI of 5d_results_dmelectron.dat (signal = -1 outside 0.02-5 GeV).
    rhoDM, mDM, jchi, shells, m_e, delta : see difrate_electron (mDM is always needed).
    rate : dict or None
        Output of difrate_electron (computed if None).

    Returns
    -------
    dict of difrate_dS2: S2, dRdS2, signal, n_obs (+ dRdS2_shell for Xenon10, n_bkg for
    Xenon1T), plus the rate used.
    '''
    names = {e.lower(): e for e in ELECTRON_EXPERIMENTS}
    if str(experiment).lower() not in names:
        raise ValueError(f"experiment must be one of {ELECTRON_EXPERIMENTS} (case insensitive)")
    experiment = names[str(experiment).lower()]
    if mDM is None:
        raise ValueError("mDM is needed")
    if rate is None:
        if rhoDM is None:
            raise ValueError("rhoDM is needed when rate is not given")
        rate = difrate_electron(rhoDM, mDM, jchi=jchi, shells=shells, m_e=m_e, delta=delta)
    if rate.get('target', "Xe") != "Xe":
        raise ValueError("The detector responses (XENON10, XENON1T) need the Xenon rate (target='Xe')")
    res = difrate_dS2(experiment, rate['E_GeV'], rate['rate_shell'], mDM)
    res['rate'] = rate
    return res


########################################################################################
# Models of arXiv:1912.08204 (Sec. IV and App. D)
########################################################################################

def sigma_e_from_coeff(coeff, mDM, m_e=M_ELECTRON):
    '''Reference cross section sigma_e = mu^2 c^2/(16 pi mDM^2 m_e^2) [cm^2] (Eq. (reference
    cross section)) of a dimensionless coefficient c'''
    mu = reduced_mass(mDM, m_e)
    return mu**2 * coeff**2 / (16. * np.pi * mDM**2 * m_e**2) * GEV2_TO_CM2


def coeff_from_sigma_e(sigma_e, mDM, m_e=M_ELECTRON):
    '''Dimensionless coefficient c >= 0 with reference cross section sigma_e [cm^2]'''
    if sigma_e < 0:
        raise ValueError("sigma_e must be >= 0")
    mu = reduced_mass(mDM, m_e)
    return np.sqrt(16. * np.pi * mDM**2 * m_e**2 * sigma_e / GEV2_TO_CM2) / mu


def set_dark_photon_coeff(mDM, sigma_e, interaction="contact", m_e=M_ELECTRON):
    '''
    Dark photon model: only O_1, with c_1^s (heavy mediator, "contact") or c_1^l (light
    mediator, "long-range") fixed by the reference cross section sigma_e [cm^2]. In terms of
    the Lagrangian parameters c_1^s = 4 mDM m_e g_D e eps/m_A'^2, c_1^l = 4 mDM m_e g_D e eps/q_ref^2.
    Returns the coefficient set.
    '''
    if interaction not in ELECTRON_INTERACTIONS:
        raise ValueError(f"interaction must be one of {ELECTRON_INTERACTIONS}")
    if mDM <= 0:
        raise ValueError("mDM must be > 0")
    c1 = coeff_from_sigma_e(sigma_e, mDM, m_e)
    set_any_Ecoeff(c1, 1, interaction=interaction)
    return c1


def electron_model_coeffs(model, mDM, coupling, m_e=M_ELECTRON, g_e=2.0):
    '''
    NREFT coefficients of the anapole, magnetic dipole and electric dipole DM models of
    arXiv:1912.08204 (Sec. IV.B, App. D), with e = sqrt(4 pi alpha) and q_ref = alpha m_e.

    Parameters
    ----------
    model : {"anapole", "magnetic_dipole", "electric_dipole"}
        anapole (Majorana DM): c_8^s = 8 e m_e mDM g/L^2, c_9^s = -4 g_e e m_e mDM g/L^2;
        magnetic_dipole (Dirac DM): c_1^s = 4 e m_e g/L, c_4^s = 8 g_e e mDM g/L,
            c_5^l = 16 e m_e^2 mDM/q_ref^2 g/L, c_6^l = -8 g_e e m_e^2 mDM/q_ref^2 g/L;
        electric_dipole (Dirac DM): c_11^l = 16 e mDM m_e^2/q_ref^2 g/L.
    mDM : float
        DM mass [GeV].
    coupling : float
        g/Lambda^2 [GeV^-2] for the anapole, g/Lambda [GeV^-1] for the dipoles.
    m_e : float
        Electron mass [GeV].
    g_e : float
        Electron g-factor (2 in arXiv:1912.08204).

    Returns
    -------
    dict (operator, interaction) -> coefficient
    '''
    if mDM <= 0:
        raise ValueError("mDM must be > 0")
    e, qr2 = E_CHARGE, q_ref(m_e)**2
    if model == "anapole":
        return {(8, "contact"): 8. * e * m_e * mDM * coupling,
                (9, "contact"): -4. * g_e * e * m_e * mDM * coupling}
    if model == "magnetic_dipole":
        return {(1, "contact"): 4. * e * m_e * coupling,
                (4, "contact"): 8. * g_e * e * mDM * coupling,
                (5, "long-range"): 16. * e * m_e**2 * mDM / qr2 * coupling,
                (6, "long-range"): -8. * g_e * e * m_e**2 * mDM / qr2 * coupling}
    if model == "electric_dipole":
        return {(11, "long-range"): 16. * e * mDM * m_e**2 / qr2 * coupling}
    raise ValueError(f"Model {model} not implemented. Choose from {ELECTRON_MODELS}.")


def set_any_E_EFT_coeff(model, mDM, coupling, m_e=M_ELECTRON, g_e=2.0, operators=None):
    '''
    Set the DM-electron coefficients of a model of arXiv:1912.08204 (see electron_model_coeffs).
    The other coefficients are not changed (call reset_coefficients first).
    operators: if given, set only the coefficients of these operators (e.g. to compute the
    contribution of a single operator, as in Fig. 9 of the paper).
    Returns the dict (operator, interaction) -> coefficient set.
    '''
    coeffs = electron_model_coeffs(model, mDM, coupling, m_e=m_e, g_e=g_e)
    if operators is not None:
        coeffs = {key: val for key, val in coeffs.items() if key[0] in operators}
    for (op, interaction), val in coeffs.items():
        set_any_Ecoeff(val, op, interaction=interaction)
    return coeffs


########################################################################################
# Exclusion limits (90% CL), using the scaling rate ~ coupling^2
########################################################################################

def electron_limit(signal, coupling=1.0, cl=0.9):
    '''
    Upper limit on a coupling g, given the signal computed for the value coupling, assuming
    rate ~ g^2 (one coefficient, or a model with a single overall coupling).

    Xenon10 (7 bins): Poisson limit without background in each bin independently, keeping the
    strongest one (as in arXiv:1912.08204). Xenon1T (ROI of the S2-only data release):
    Poisson limit with the expected background subtracted (as rapidd.stats.poisson_likelihood_limit).
    Returns np.inf if there is no signal and np.nan if the mass is outside the Xenon1T table.

    Parameters
    ----------
    signal : dict
        Output of electron_signal (or difrate_dS2).
    coupling : float
        Coupling used to compute the signal.
    cl : float
        Confidence level.
    '''
    sig = np.atleast_1d(np.asarray(signal['signal'], dtype=float))
    obs = np.atleast_1d(np.asarray(signal['n_obs']))
    if 'n_bkg' in signal:  # Xenon1T ROI
        if sig[0] < 0:
            return np.nan
        if sig[0] <= 0:
            return np.inf
        n_up = poisson_upper_limit(obs[0], cl) - signal['n_bkg']
        if n_up <= 0:
            return 0.
        return abs(coupling) * np.sqrt(n_up / sig[0])
    pos = sig > 0
    if not np.any(pos):
        return np.inf
    n_up = poisson_upper_limit(obs[pos], cl)
    return abs(coupling) * float(np.min(np.sqrt(n_up / sig[pos])))


def electron_limits_vs_mass(experiment, masses, set_coefficients, rhoDM=PAPER_HALO['rhoDM'], jchi=0.5,
                            shells=None, m_e=M_ELECTRON, cl=0.9, delta=0.0):
    '''
    Limits on a coupling as a function of the DM mass.

    Parameters
    ----------
    experiment : {"Xenon10", "Xenon1T"}
    masses : iterable of float
        DM masses [GeV].
    set_coefficients : callable
        set_coefficients(mDM) sets the coefficients for a unit coupling (after
        reset_coefficients, which is called here), e.g.
        lambda m: set_any_Ecoeff(1., 8) or lambda m: set_any_E_EFT_coeff("anapole", m, 1.).
    rhoDM, jchi, shells, m_e, delta : see difrate_electron (delta: DM mass splitting [keV], the same at all the
        masses).
    cl : float
        Confidence level.

    Returns
    -------
    np.ndarray of the limits on the coupling (np.inf: no signal, np.nan: mass outside the table).
    '''
    from .core import reset_coefficients
    limits = []
    for m in masses:
        reset_coefficients()
        set_coefficients(m)
        sig = electron_signal(experiment, rhoDM=rhoDM, mDM=m, jchi=jchi, shells=shells, m_e=m_e, delta=delta)
        limits.append(electron_limit(sig, coupling=1.0, cl=cl))
    reset_coefficients()
    return np.array(limits)


########################################################################################
# Halo of the published DM-electron limits (heavy mediator, F_DM = 1)
########################################################################################
# Experiments whose published sigma_e limits MadDM rescales to the RAPIDD responses and to the halo of the card
# (the same quantity as R_E of the DM-nucleon limits, rapidd.chiral_eft.experiment_counts):
#     sigma_e^card(m) = sigma_e^RAPIDD(m) S(m; halo of the limit) / S(m; halo of the card),
# with sigma_e^RAPIDD the limit rescaled to the RAPIDD responses at the halo of the collaboration (or the published
# limit, for DarkSide-50, whose argon responses are those of RAPIDD) and S the heavy-mediator signal of RAPIDD in
# the signal window of the experiment (dme_limit_signal).
DME_LIMIT_EXPERIMENTS = ("XENONnT", "DAMIC-M", "DarkSide-50")
# Halo table of the published limits (reference_halo='published' in dme_halo_ratio; rho = 0.3 GeV/cm^3 for all):
# the three collaborations use the SHM with the conventions of arXiv:2105.00599 (v0 = 238, vesc = 544 km/s),
# the default table core.halo_path:
#   XENONnT S2-only (arXiv:2601.11296): wimprates with the astrophysical parameters of arXiv:2105.00599;
#   DAMIC-M (arXiv:2503.14617): Maxwell-Boltzmann distribution with the parameters recommended in arXiv:2105.00599;
#   DarkSide-50 (arXiv:2207.11968): Standard Halo Model, v_esc = 544 km/s, v_LSR = 238 km/s, rho = 0.3 GeV/cm^3.
DME_REFERENCE_HALOS = {e: core_halo_path for e in DME_LIMIT_EXPERIMENTS}
# Signal windows: XENONnT, E_ER = E_e + E_deexcitation in the region of interest [0.04, 0.7] keV (5 outer shells,
# as examples/xenonnt_dme_limit_rapidd_ff.py); DAMIC-M, sum_{Q=2..4} eps_Q R_Q with the pattern efficiencies
# (as examples/damicm_dme_limit_rapidd.py); DarkSide-50, the analysis window 4 - 170 e- of arXiv:2207.11968 (0.06 -
# 21 keV_er), with the deposited energy E_er = E_e + E_b (all the argon shells) converted to the number of electrons
# with the DarkSide-50 ionization response (ds50_mean_electrons) and its fluctuations (ds50_window_efficiency).
# Near the end point of the spectrum the ratio depends on the threshold: a sharp cut at 0.06 keV would change it by
# a factor 2-4 at 20-30 MeV, where DarkSide-50 is the strongest limit.
XENONNT_DME_ROI = (0.04, 0.7)                  # keV
# DarkSide-50 ionization response of electronic recoils (arXiv:2107.08087, Eq. 6 and Sec. IV: Thomas-Imel box model
# with gamma = C_box/F, C_box = 9.2 V/cm, F = 200 V/cm, rho = 54.4 /keV, p0 = 0.11, p1 = 1.71; S2/g2 = N_i + 1) and
# the Fano factor 0.10 of its 37Ar fit (Sec. III). It gives 4.0 e- at 0.06 keV and 168 e- at 21 keV, the edges of the
# window of arXiv:2207.11968.
DS50_IONIZATION = {'gamma': 9.2 / 200., 'rho': 54.4, 'p0': 0.11, 'p1': 1.71, 'fano': 0.10}
DS50_DME_WINDOW = (4, 170)                     # electrons
DAMICM_DME_EFFICIENCIES = {2: 0.38, 3: 0.65, 4: 0.79}
_DME_SIGMA_REF = 1e-40                         # cm^2 (the ratios do not depend on it)
_dme_atomic_read = set()                       # targets whose W_1 was read by dme_limit_signal


def ds50_mean_electrons(E):
    '''Mean number of electrons S2/g2 of an electronic recoil of energy E [keV] in DarkSide-50: 1 + N_i, N_i = (1/gamma
    + p0 E^p1) ln(1 + gamma rho E) (arXiv:2107.08087, Eqs. 2, 6)'''
    p = DS50_IONIZATION
    E = np.maximum(np.asarray(E, dtype=float), 0.)
    return 1. + (1. / p['gamma'] + p['p0'] * E**p['p1']) * np.log1p(p['gamma'] * p['rho'] * E)


def ds50_window_efficiency(E):
    '''Probability that an electronic recoil of energy E [keV] gives N_e- in the window DS50_DME_WINDOW of
    arXiv:2207.11968: N_e- the nearest integer to a gaussian with the mean ds50_mean_electrons and variance fano x
    (mean - 1) (fluctuations of the ionization electrons N_i)'''
    from scipy.special import ndtr
    mu = ds50_mean_electrons(E)
    sig = np.sqrt(np.maximum(DS50_IONIZATION['fano'] * (mu - 1.), 1e-12))
    lo, hi = DS50_DME_WINDOW
    return ndtr((hi + 0.5 - mu) / sig) - ndtr((lo - 0.5 - mu) / sig)


def _shifted_spectrum(x, E, dRdE, shift):
    '''dR/dE' on the grid x [keV] of the energy E' = E + shift (linear interpolation, 0 outside the spectrum)'''
    return np.interp(x, np.asarray(E) + shift, dRdE, left=0., right=0.)


def dme_limit_signal(experiment, mDM, halo=None, m_e=M_ELECTRON):
    '''
    Heavy-mediator signal [events/kg/day] of RAPIDD (O_1 contact, sigma_e = 1e-40 cm^2, rho = 0.3 GeV/cm^3) in the
    signal window of a published DM-electron limit (DME_LIMIT_EXPERIMENTS), with the halo table halo (the loaded
    one if None, left loaded otherwise). The DM-electron coefficients set before the call are restored.
    '''
    from .core import Ce_LR_val, AR_BINDING_ENERGIES, XE_DEEXCITATION_ENERGIES
    if experiment not in DME_LIMIT_EXPERIMENTS:
        raise ValueError("experiment must be one of %s" % (DME_LIMIT_EXPERIMENTS,))
    saved = [(Ce_val(op), Ce_LR_val(op)) for op in range(16)]
    if halo is not None:
        read_halo(halo)
    try:
        for op in range(16):
            set_any_Ecoeff(0., op)
            set_any_Ecoeff(0., op, interaction="long-range")
        set_any_Ecoeff(coeff_from_sigma_e(_DME_SIGMA_REF, mDM, m_e), 1)
        if experiment == "DAMIC-M":
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', CrystalTruncationWarning)
                r = difrate_electron(0.3, mDM, m_e=m_e, target="Si")
            RQ = difrate_dQ(r, Q_max=max(DAMICM_DME_EFFICIENCIES))['dRdQ']
            return float(sum(eff * RQ[Q - 1] for Q, eff in DAMICM_DME_EFFICIENCIES.items()))
        target = "Xe" if experiment == "XENONnT" else "Ar"
        if target not in _dme_atomic_read:
            read_atomic_responses(response_index=1, target=target)
            _dme_atomic_read.add(target)
        shells = XE_SHELLS_PAPER if target == "Xe" else None
        r = difrate_electron(0.3, mDM, m_e=m_e, shells=shells, target=target)
        names = ELECTRON_TARGET_SHELLS[target]
        if target == "Xe":
            x, shift, eff = np.geomspace(*XENONNT_DME_ROI, 400), XE_DEEXCITATION_ENERGIES, 1.
        else:
            x, shift = np.geomspace(1e-3, 25., 1200), AR_BINDING_ENERGIES
            eff = ds50_window_efficiency(x)
        tot = sum(_shifted_spectrum(x, r['E'], y, shift[names.index(s)] * 1e6) for s, y in r['dRdE_shell'].items())
        return float(np.trapezoid(tot * eff, x))
    finally:
        for op, (cs, cl) in enumerate(saved):
            set_any_Ecoeff(cs, op)
            set_any_Ecoeff(cl, op, interaction="long-range")


def dme_halo_ratio(experiment, mDM, halo, reference_halo="published", m_e=M_ELECTRON):
    '''
    S(reference_halo) / S(halo) of dme_limit_signal: the factor that takes a DM-electron limit of experiment from
    the halo of the collaboration (reference_halo = 'published': DME_REFERENCE_HALOS; or a halo table) to the halo
    table halo (the halo of the model). 1 if the two tables are the same file; inf if the model has no signal in the
    window (no sensitivity), nan if the reference has none. Leaves loaded the halo table halo.
    '''
    if reference_halo == "published":
        reference_halo = DME_REFERENCE_HALOS[experiment]
    if os.path.abspath(halo) == os.path.abspath(reference_halo):
        read_halo(halo)
        return 1.
    s_ref = dme_limit_signal(experiment, mDM, reference_halo, m_e)
    s = dme_limit_signal(experiment, mDM, halo, m_e)
    if not s_ref > 0.:
        return float('nan')
    if not s > 0.:
        return float('inf')
    return s_ref / s
