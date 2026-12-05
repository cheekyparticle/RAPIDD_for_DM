'''Inelastic DM-electron scattering (delta = m_chi2 - m_chi1 [keV], endothermic > 0 and exothermic < 0): energy
conservation Delta E + delta = q.v - q^2/(2 mchi) on the DM side only (see the docstring of rapidd.electron).'''
import os
import warnings

import numpy as np
import pytest

import rapidd
from rapidd.electron import InelasticQMaxWarning

from conftest import GEV2_TO_CM2

M_E = rapidd.M_ELECTRON
C_KMS = 299792.458
SI_W1 = os.path.join(rapidd.core.crystal_resp_dir, "Si_W1_screened.txt")
DELTAS = (0.03, 0.01, -0.01, -0.1, -0.5)   # keV


def halo_vmax_c(path=rapidd.halo_path):
    '''Largest speed of the halo table (vesc + vE) in units of c'''
    return np.loadtxt(path, skiprows=1)[-1, 0] / C_KMS


@pytest.mark.parametrize("delta", DELTAS)
@pytest.mark.parametrize("resp", (1, 2, 3, 4))
def test_response_is_elastic_with_shifted_energy(default_halo, delta, resp):
    '''R_j(q, dE; delta) = R_j(q, dE + delta; 0): delta enters only through energy conservation'''
    for op, c in ((1, 0.3), (3, 0.2), (5, 0.1), (7, 0.4), (8, 0.3), (12, 0.2), (13, 0.1), (14, 0.2), (15, 0.1)):
        rapidd.set_any_Ecoeff(c, op)
    for q in (2e-6, 3e-5, 4e-4):
        for dE in (1.5e-8, 2e-7, 3e-6):
            a = rapidd.dm_response_electron(0.1, 0.5, resp=resp, q=q, dE=dE, return_v2=True, delta=delta)
            b = rapidd.dm_response_electron(0.1, 0.5, resp=resp, q=q, dE=dE + delta * 1e-6, return_v2=True)
            np.testing.assert_allclose(a, b, rtol=1e-12, atol=0.)


@pytest.mark.parametrize("delta", DELTAS)
def test_vperp_squared_at_threshold(default_halo, delta):
    '''Physical (v_el^perp)^2 >= 0: with c_7 alone R_1 = c_7^2/4 (v_el^perp)^2, which at v = vmin equals
    c_7^2/4 ((dE + delta)/q - q/(2 m_e))^2 (only the component along q is left), also for dE + delta < 0'''
    c7, mchi = 0.4, 0.1
    rapidd.set_any_Ecoeff(c7, 7)
    for q in np.geomspace(1e-6, 1e-3, 13):
        for dE in (1.5e-8, 2e-7, 3e-6):
            dEdm = dE + delta * 1e-6
            vmin = abs(dEdm / q + q / (2. * mchi))
            R0, Rv2 = rapidd.dm_response_electron(mchi, 0.5, resp=1, q=q, dE=dE, return_v2=True, delta=delta)
            R_at_vmin = (R0 + Rv2 * vmin**2) / GEV2_TO_CM2
            expected = c7**2 / 4. * (dEdm / q - q / (2. * M_E))**2
            assert R_at_vmin >= -1e-12 * abs(R0 / GEV2_TO_CM2)
            np.testing.assert_allclose(R_at_vmin, expected, rtol=1e-6, atol=1e-12 * abs(R0 / GEV2_TO_CM2))


@pytest.mark.parametrize("target", ("Xe", "Ar", "Si"))
def test_delta_zero_is_elastic(default_halo, target):
    rapidd.read_atomic_responses(target="Ar")
    rapidd.set_any_Ecoeff(1e-2, 1)
    a = rapidd.difrate_electron(0.4, 0.1, target=target)['dRdE']
    b = rapidd.difrate_electron(0.4, 0.1, target=target, delta=0.0)['dRdE']
    np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("target", ("Xe", "Ar"))
@pytest.mark.parametrize("delta", DELTAS)
@pytest.mark.parametrize("ops", ((1,), (4,), (3,), (7,), (8,), (13, 14), (5, 15)))
def test_atomic_rate_kinematics(default_halo, target, delta, ops):
    '''Per shell: no rate above the kinematic end point E_e + E_B + delta <= mchi vmax^2/2 (vmax of the halo),
    non-negative rate (also the v_el^perp dependent operators), and for exothermic DM a rate where the DM releases
    energy (E_e + E_B + delta < 0)'''
    rapidd.read_atomic_responses(target="Ar")
    for op in ops:
        rapidd.set_any_Ecoeff(1e-2, op)
    mchi = 0.1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", rapidd.electron.QMaxTruncationWarning)
        r = rapidd.difrate_electron(0.4, mchi, target=target, delta=delta)
    E = r['E_GeV'][:-1]
    EB = np.array(rapidd.core.ELECTRON_TARGET_BINDING_ENERGIES[target])
    dEdm = E[None, :] + EB[:, None] + delta * 1e-6
    end = mchi * halo_vmax_c()**2 / 2.
    rate = r['rate_shell']
    assert np.all(rate >= 0.)
    assert np.all(rate[dEdm > end] == 0.)
    assert np.any(rate[dEdm < 0.8 * end] > 0.)
    if ops == (1,) and np.any(dEdm < 0.):  # |delta| above the smallest binding energy
        assert delta < 0 and np.any(rate[dEdm < 0.] > 0.)
    if delta > 0 and ops == (1,):
        assert not np.any(dEdm < 0.)


def test_exothermic_enhances_endothermic_suppresses(default_halo):
    rapidd.set_any_Ecoeff(1e-2, 1)
    tot = {d: rapidd.total_rate_electron(0.4, 0.1, delta=d) for d in (0.02, 0.0, -0.02)}
    assert tot[0.02] < tot[0.0] < tot[-0.02]


def _si_q_integral(dE_eV, delta_keV, mchi, W, q_ame, vel, eta0):
    '''int dq q eta(vmin) W_1(q, Delta E) with vmin = |(Delta E + delta)/q + q/(2 mchi)| (independent of RAPIDD's C
    code: trapezoidal rule on the q grid of the table, eta linearly interpolated)'''
    q = q_ame * rapidd.electron.ALPHA_EM * M_E
    dEdm = dE_eV * 1e-9 + delta_keV * 1e-6
    vmin = np.abs(dEdm / q + q / (2. * mchi)) * C_KMS
    eta = np.interp(vmin, vel, eta0, right=0.)
    return np.trapezoid(q * eta * W, q)


@pytest.mark.parametrize("delta", (0.003, -0.005, -0.02))
def test_silicon_vmin_against_independent_integral(default_halo, delta):
    '''Silicon (O_1 contact, R_1 constant): the ratio of the rates with and without delta at each Delta E equals
    the ratio of the q integrals of eta(vmin) W_1 computed here from the tables, and the rate vanishes above the
    kinematic end point Delta E + delta > mchi vmax^2/2'''
    mchi = 0.05
    rapidd.set_any_Ecoeff(1e-2, 1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", rapidd.electron.CrystalTruncationWarning)
        r0 = rapidd.difrate_electron(0.3, mchi, target="Si")
        r = rapidd.difrate_electron(0.3, mchi, target="Si", delta=delta)
    assert np.all(r['dRdE'] >= 0.)
    end = mchi * halo_vmax_c()**2 / 2.
    assert np.all(r['dRdE'][r['E_GeV'] + delta * 1e-6 > end] == 0.)
    W = np.loadtxt(SI_W1, comments="//")
    q_ame = 0.01 + 0.02 * np.arange(W.shape[1])
    halo = np.loadtxt(rapidd.halo_path, skiprows=1)
    E_eV = np.round(r['E'] * 1e3, 6)
    for dE in (3., 6., 10., 15.):
        i = int(np.argmin(np.abs(E_eV - dE)))
        iE = int(round(dE / 0.1))
        I0 = _si_q_integral(dE, 0., mchi, W[iE], q_ame, halo[:, 0], halo[:, 1])
        I = _si_q_integral(dE, delta, mchi, W[iE], q_ame, halo[:, 0], halo[:, 1])
        if I0 <= 0 or r0['dRdE'][i] <= 0:
            continue
        np.testing.assert_allclose(r['dRdE'][i] / r0['dRdE'][i], I / I0, rtol=2e-3)


def test_silicon_exothermic_beyond_elastic_end_point(default_halo):
    '''Exothermic splitting: Delta E reaches |delta| + mchi vmax^2/2, beyond the elastic end point'''
    mchi = 0.01
    rapidd.set_any_Ecoeff(1e-2, 1)
    end_eV = mchi * halo_vmax_c()**2 / 2. * 1e9
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", rapidd.electron.CrystalTruncationWarning)
        r0 = rapidd.difrate_electron(0.3, mchi, target="Si")
        r = rapidd.difrate_electron(0.3, mchi, target="Si", delta=-0.01)
    E_eV = r['E'] * 1e3
    assert np.all(r0['dRdE'][E_eV > end_eV] == 0.)
    assert np.any(r['dRdE'][(E_eV > end_eV) & (E_eV < end_eV + 10.)] > 0.)
    assert np.all(r['dRdE'][E_eV > end_eV + 10. + 0.1] == 0.)


def test_delta_checks(default_halo):
    rapidd.set_any_Ecoeff(1e-2, 1)
    with pytest.raises(ValueError):
        rapidd.difrate_electron(0.4, 1e-3, delta=-1.0e3)   # mchi2 = 0
    with pytest.raises(ValueError):
        rapidd.difrate_electron(0.4, 0.1, delta=np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("error", InelasticQMaxWarning)
        rapidd.difrate_electron(0.4, 0.1, delta=-0.1)        # q* = 0.14 MeV
        rapidd.difrate_electron(0.4, 1.0, delta=0.1)         # endothermic
    with pytest.warns(InelasticQMaxWarning):
        rapidd.difrate_electron(0.4, 1.0, delta=-3.0)        # q* = 2.4 MeV > 1 MeV


def test_signal_and_limits_pass_delta(default_halo):
    rapidd.set_any_Ecoeff(1e-2, 1)
    s0 = rapidd.electron.electron_signal("Xenon10", rhoDM=0.4, mDM=0.1)
    s = rapidd.electron.electron_signal("Xenon10", rhoDM=0.4, mDM=0.1, delta=-0.02)
    assert s['rate']['delta'] == -0.02
    assert np.sum(s['signal']) > np.sum(s0['signal'])
