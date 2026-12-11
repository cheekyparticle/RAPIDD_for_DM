"""Chiral EFT structure factors (rapidd.chiral_eft): SI of Hoferichter, Klos, Menendez, Schwenk 2019 (HKMS), SD of
Hoferichter, Menendez, Schwenk 2020 (HMS) and Hu et al. 2022 (Hu2022), and the ratios R = N_model/N_ref of the
LZ and PICO-60 limits."""
import os

import numpy as np
import pytest

import rapidd
from rapidd import chiral_eft as ce
from rapidd.core import vev

CARD = {'rhoDM': 0.3, 'vmp': 238., 'vescape': 544., 'vSun_r': 11.1, 'vSun_phi': 12.2, 'vSun_theta': 7.3,
        'vEarth_mod': 29.8,
        'SPu': 0.0153, 'SPd': 0.0191, 'SPs': 0.0447, 'SPg': 1 - 0.0153 - 0.0191 - 0.0447,
        'SNu': 0.0110, 'SNd': 0.0273, 'SNs': 0.0447, 'SNg': 1 - 0.0110 - 0.0273 - 0.0447,
        'VPu': 2.0, 'VPd': 1.0, 'VNu': 1.0, 'VNd': 2.0,
        'AVPu': 0.842, 'AVPd': -0.427, 'AVPs': -0.085, 'AVNu': -0.427, 'AVNd': 0.842, 'AVNs': -0.085,
        'SigPu': 0.84, 'SigPd': -0.23, 'SigPs': -0.046, 'SigNu': -0.23, 'SigNd': 0.84, 'SigNs': -0.046}


@pytest.fixture(autouse=True)
def default_halo():
    rapidd.read_halo(rapidd.halo_path)
    rapidd.reset_coefficients()
    yield
    rapidd.reset_coefficients()


def test_oscillator_length_matches_tables():
    """b of the fits (hbar omega = 45 A^-1/3 - 25 A^-2/3 MeV) = tabulated b of HMS Tables 6-7 and 1605.08043 Table 4"""
    for A, b_fm in ((19, 1.7623), (40, 1.9399), (73, 2.1076), (129, 2.2873), (131, 2.2925), (136, 2.3051)):
        assert ce.oscillator_length(A) * ce.HBARC == pytest.approx(b_fm, abs=1e-4)
    for k, (A, Z, J) in ce.sd_isotopes().items():
        assert ce._sd_entry(A, Z)["b_fm"] == pytest.approx(ce.oscillator_length(A) * ce.HBARC, abs=1e-4)


def test_si_normalization_at_q0():
    """F_+^M(0) = A, F_-^M(0) = Z - N for all the isotopes"""
    for target, (Z, As, _) in ce.TARGETS.items():
        for A in As:
            R = ce.si_responses(target, A, 0.)
            assert R["m+"] == pytest.approx(A)
            assert R["m-"] == pytest.approx(2 * Z - A)
            if "L2" in R:
                assert R["L2"]["m+"] == 0. and R["L2"]["m-"] == 0.


def test_xenon_fits_agree_with_1605_08043():
    """The ChiralEFT4DM xenon M and Phi'' fits are those of Table 4 of arXiv:1605.08043 (spot checks)"""
    R = ce._si_fits("Xe")
    assert R["m+"]["131"][1] == -131.26 and R["m-"]["129"][2] == -12.3687
    assert R["phi+"]["132"][0] == -28.7972 and R["phi-"]["136"][4] == 0.00559688
    assert R["pi"]["128"][0] == -2.42605
    assert R["m+"]["131L2"][1] == 2.17516


def test_sd_normalization_reproduces_spin_expectation_values():
    """S_N(0) = (2J+1)(J+1)/(pi J) <S_N>^2 (HMS Eq. 69 and Table 4): within the rounding of <S_N> (3 digits)"""
    for name, (A, Z, J) in ce.sd_isotopes().items():
        S_p, S_n = ce.spin_expectation(A, Z)
        for aA, S in (((1., 0.), S_p), ((0., 1.), S_n)):
            val = ce.sd_structure_function(A, Z, 0., aA=aA, two_body="none")
            ref = (2 * J + 1) * (J + 1) / (np.pi * J) * S**2
            assert val == pytest.approx(ref, rel=2. * 0.0005 / abs(S) + 1e-3), (name, aA)


def test_c_D_band_of_HMS_table_5():
    assert ce.c_D_from_reduction(0.09, -0.30) == pytest.approx(-6.08, abs=0.01)
    assert ce.c_D_from_reduction(0.11, -0.20) == pytest.approx(0.30, abs=0.01)


def test_fermi_integrals_against_analytic_expressions():
    """I_1^sigma, I_2^sigma by quadrature vs the analytic expressions of Klos et al. (arXiv:1304.7684, App. B)"""
    rho = 0.10
    m = ce.M_PI
    k = (1.5 * np.pi**2 * rho * ce.HBARC**3)**(1. / 3.)
    I1, I2, IP, Ic6 = ce.fermi_integrals(rho, 0.)
    assert I1[0] == pytest.approx(1 - 3 * m**2 / k**2 + 3 * m**3 / k**3 * np.arctan(k / m), rel=1e-10)
    assert I2[0] == pytest.approx(I1[0], rel=1e-10)
    assert abs(IP[0]) < 1e-12 and abs(Ic6[0]) < 1e-12
    for Q in (0.05, 0.2, 0.5):
        at = np.arctan2(2 * m * k, m**2 + Q**2 / 4 - k**2)
        lg = np.log((m**2 + (k - Q / 2)**2) / (m**2 + (k + Q / 2)**2))
        I1a = (8 * k * Q * (48 * (k**2 + m**2)**2 + 32 * (k**2 - 3 * m**2) * Q**2 - 3 * Q**4) + 768 * m**3 * Q**3 * at
               + 3 * (16 * (k**2 + m**2)**2 - 8 * (k**2 - 5 * m**2) * Q**2 + Q**4) * (4 * (k**2 + m**2) - Q**2) * lg) \
            / (512 * k**3 * Q**3)
        I2a = (8 * k * (2 * k**2 - 3 * m**2) * Q + 24 * m**3 * Q * at + 3 * m**2 * (4 * k**2 - Q**2 + 4 * m**2) * lg) \
            / (16 * k**3 * Q)
        I1, I2, _, _ = ce.fermi_integrals(rho, Q)
        assert I1[0] == pytest.approx(I1a, rel=1e-10)
        assert I2[0] == pytest.approx(I2a, rel=1e-10)


def test_deltas_at_q0():
    """delta'(0) = delta''(0) = delta a(0), the reduction of the isovector coupling fixed by c_D"""
    for name, (rho, da0) in ce.TWO_BODY_SETTINGS.items():
        d1, d2 = ce.sd_deltas(np.array([0.]), name)
        assert d1[0] == pytest.approx(da0, abs=1e-10) and d2[0] == pytest.approx(da0, abs=1e-10)
    d1, d2 = ce.sd_deltas(np.array([0., 0.1]), "none")
    assert not d1.any() and not d2.any()
    # interpolation of the cached table vs direct evaluation
    q = np.array([0.0173, 0.1234, 0.3])
    rho, da0 = ce.TWO_BODY_SETTINGS["central"]
    da, daP = ce.delta_a(q, rho, ce.c_D_from_reduction(rho, da0))
    d1, d2 = ce.sd_deltas(q, "central")
    assert np.allclose(d1, -q**2 * ce.R2_A / 6 + da, atol=1e-5)
    assert np.allclose(d2, -ce.G_PI_NN * ce.F_PION / (ce.G_A * ce.M_N) * q**2 / (q**2 + ce.M_PI**2) + da + daP, atol=1e-5)


@pytest.mark.parametrize("target,basis,tol,tol0", [("Xe", "McElvain2022", 0.02, 1e-3), ("Ge", "Fitz2012", 0.025, 0.02),
                                                    ("Ar", "Fitz2012", 0.005, 1e-3), ("F", "Fitz2012", 0.005, 1e-3)])
def test_standard_SI_matches_one_body_NREFT(target, basis, tol, tol0):
    """Standard SI (c^M only): the chiral EFT and the NREFT shell-model O_1 rates of RAPIDD agree within 2%
    (shell-model shapes); at q = 0 both are normalized to A^2, except the Ge responses of Fitz2012, whose F_M(0) are
    the values of arXiv:1203.3542 rounded to 2 digits (e.g. 1000 instead of Z^2 = 1024 for 70Ge p p)"""
    E = np.array([0.5, 5., 20., 60.])
    c = 1e-8
    rapidd.set_any_Ncoeff(c * vev**2, 1, 'p')
    rapidd.set_any_Ncoeff(c * vev**2, 1, 'n')
    r_nreft = rapidd.difrate_dER(0.3, 100., E, target=target, basis=basis)
    r_chiral = ce.difrate_chiral(0.3, 100., E, ce.couplings_standard_SI(c), target=target)
    assert np.allclose(r_chiral / r_nreft, 1., atol=tol)
    assert r_chiral[0] / r_nreft[0] == pytest.approx(1., abs=tol0)


def test_axial_and_tensor():
    """TT = AA without two-body currents; the two-body currents only act on the isovector coupling"""
    E = np.array([1., 10., 40.])
    c = 1e-6
    for a in ((c, 0.), (0., c), (c, -0.5 * c)):
        aa_1b = ce.difrate_chiral(0.3, 50., E, ce.ChiralCouplings(c4A=a), "Xe", two_body="none")
        tt = ce.difrate_chiral(0.3, 50., E, ce.ChiralCouplings(c4T=a), "Xe")
        assert np.allclose(aa_1b, tt, rtol=1e-12)
    iso = ce.ChiralCouplings(c4A=(c, c))
    assert np.allclose(ce.difrate_chiral(0.3, 50., E, iso, "Xe"), ce.difrate_chiral(0.3, 50., E, iso, "Xe", "none"))
    # neutron-only coupling in xenon: the two-body currents reduce the rate (HMS Fig. 3)
    n = ce.ChiralCouplings(c4A=(0., c))
    ratio = ce.difrate_chiral(0.3, 50., E, n, "Xe") / ce.difrate_chiral(0.3, 50., E, n, "Xe", "none")
    assert np.all((ratio > 0.6) & (ratio < 0.8))
    # proton-only coupling in xenon: dominated by the two-body currents
    p = ce.ChiralCouplings(c4A=(c, 0.))
    assert np.all(ce.difrate_chiral(0.3, 50., E, p, "Xe") > 10 * ce.difrate_chiral(0.3, 50., E, p, "Xe", "none"))
    # no SD rate in argon (J = 0)
    assert not ce.difrate_chiral(0.3, 50., E, n, "Ar").any()


def test_mdm_couplings_reproduce_c1_c4():
    from rapidd.alpha_map import chiral_couplings_mdm, c1_dirac_mdm, c4_dirac_mdm
    alphaq = {'alpha_u': (1e-9, 2e-9, 1e-6, -3e-7), 'alpha_d': (2e-9, -1e-9, 5e-7, 2e-6), 'alpha_s': (3e-9, 0, 1e-7, 0),
              'alpha_c': (1e-8, 0, 0, 0), 'alpha_b': (-1, -1, -1, -1)}
    c = chiral_couplings_mdm(CARD, alphaq, 30.)
    c1 = c1_dirac_mdm(CARD, alphaq)
    c4 = c4_dirac_mdm(CARD, alphaq)
    assert c.cM[0] + c.cM[1] == pytest.approx(c1[0]) and c.cM[0] - c.cM[1] == pytest.approx(c1[1])
    assert c.c4A[0] + c.c4T[0] == pytest.approx(c4[0]) and c.c4A[1] + c.c4T[1] == pytest.approx(c4[1])
    assert c.cpi != 0. and c.cb != 0. and c.cPhi[0] != 0. and c.cMdot[0] != 0.


def test_helm_form_factor():
    """Helm form factor of Lewin & Smith (1996): F^2(0) = 1, first zero at q r_n = 4.493 (j_1(x) = 0)"""
    A = 131
    c, a, s = 1.23 * A**(1. / 3.) - 0.60, 0.52, 0.9
    rn = np.sqrt(c**2 + 7. / 3. * np.pi**2 * a**2 - 5. * s**2) / ce.HBARC
    assert ce.helm_form_factor_sq(0., A) == pytest.approx(1.)
    assert ce.helm_form_factor_sq(4.4934094579 / rn, A) < 1e-15
    # small q: F^2 ~ 1 - q^2 (r_n^2/5 + s^2) (Gaussian smearing)
    q = 1e-3
    assert ce.helm_form_factor_sq(q, A) == pytest.approx(1. - q**2 * (rn**2 / 5. + 2 * (0.9 / ce.HBARC)**2 / 2.), rel=1e-6)


def test_fermi_integrals_against_hu2022_closed_forms():
    """I^P and I_c6 by quadrature vs the closed forms of the Hu2022 notebook (DM_func.delta_2BC); I_1, I_2 are
    checked in test_fermi_integrals_against_analytic_expressions"""
    rho, m = 0.10, ce.M_PI
    k = (1.5 * np.pi**2 * rho * ce.HBARC**3)**(1. / 3.)
    for Q in (0.02, 0.1, 0.3, 0.55):
        lg = np.log((4 * m**2 + (2 * k - Q)**2) / (4 * m**2 + (2 * k + Q)**2))
        IP = -3. / (512 * k**3 * Q**3) * (8 * k * Q * (48 * (k**2 + m**2)**2 - 32 * k**2 * Q**2 - 3 * Q**4)
                                         + 3 * (4 * (k**2 + m**2) - Q**2) * (4 * m**2 + (2 * k - Q)**2)
                                         * (4 * m**2 + (2 * k + Q)**2) * lg)
        Ic6 = -9. / (128 * k**3 * Q) * (32 * k**3 * Q + 32 * k * m**2 * Q + 8 * k * Q**3
                                        + (16 * (k**2 + m**2)**2 + 8 * (m**2 - k**2) * Q**2 + Q**4) * lg)
        _, _, IPq, Ic6q = ce.fermi_integrals(rho, Q)
        assert IPq[0] == pytest.approx(IP, rel=1e-8)
        assert Ic6q[0] == pytest.approx(Ic6, rel=1e-8)


def test_hu2022_deltas_reproduce_their_notebook():
    """delta', delta'' of Hu2022 Eq. 3 vs DM_func.delta_2BC + dSigmap_1B / dSigmapp_1B of the AbInitio4DarkMatter
    notebook (commit e10cccb), evaluated with its constants and LECs: (interaction, rho [fm^-3], q [MeV]) ->
    (delta', delta'')"""
    ref = {("EM1.8_2.0", 0.08, 0.): (-0.168014, -0.168014), ("EM1.8_2.0", 0.08, 50.): (-0.176290, -0.239818),
           ("N4LO_LNL2", 0.12, 50.): (-0.381233, -0.370618), ("N4LO_LNL2", 0.12, 300.): (-0.652698, -0.782926),
           ("DNNLOgo", 0.12, 150.): (-0.268858, -0.516348), ("DNNLOgo", 0.08, 0.): (-0.119977, -0.119977)}
    for (inte, rho, q), (r1, r2) in ref.items():
        d1, d2 = ce.hu_deltas(np.array([q * 1e-3]), inte, rho)
        assert d1[0] == pytest.approx(r1, abs=2e-6) and d2[0] == pytest.approx(r2, abs=2e-6), (inte, rho, q)


def test_hu2022_normalization_at_q0():
    """One-body Hu2022 S_N(0) = (2J+1)(J+1)/(pi J) <S_N>^2 with the spin expectation values of their notebook (the
    same normalization as HMS): within 0.5% (the fits are not constrained at q = 0) or 2e-5 absolute"""
    for name, (A, Z, J) in ce.sd_isotopes("Hu2022").items():
        for inte in ce.HU2022_INTERACTIONS:
            S_p, S_n = ce.spin_expectation(A, Z, "Hu2022", inte)
            for aA, S in (((1., 0.), S_p), ((0., 1.), S_n)):
                val = ce.sd_structure_function(A, Z, 0., aA=aA, two_body=(inte, None), sd_model="Hu2022")
                ref = (2 * J + 1) * (J + 1) / (np.pi * J) * S**2
                assert val == pytest.approx(ref, rel=5e-3, abs=2e-5), (name, inte, aA)


def test_bands_contain_central():
    E = np.linspace(0.5, 60., 25)
    for c in (ce.ChiralCouplings(c4A=(0., 1e-6)), ce.ChiralCouplings(c4A=(1e-6, 0.)),
              ce.ChiralCouplings(c4A=(1e-6, -1e-6)) + ce.couplings_standard_SI(1e-9)):
        for model in ce.SD_MODELS:
            central, lo, hi = ce.difrate_chiral_band(0.3, 100., E, c, "Xe", sd_model=model)
            assert np.all(lo <= central * (1 + 1e-12)) and np.all(central <= hi * (1 + 1e-12)), model
            assert np.all(hi > lo)
    # the SI part has no band
    si = ce.couplings_standard_SI(1e-9)
    central, lo, hi = ce.difrate_chiral_band(0.3, 100., E, si, "Xe", sd_model="Hu2022")
    assert np.array_equal(lo, central) and np.array_equal(hi, central)


def test_hu2022_tensor_not_allowed():
    with pytest.raises(ValueError, match="axial-vector"):
        ce.difrate_chiral(0.3, 100., 10., ce.ChiralCouplings(c4T=(0., 1e-6)), sd_model="Hu2022")
    with pytest.raises(ValueError, match="axial-vector"):
        ce.sd_structure_function(129, 54, 0.05, aT=(0., 1.), two_body=("EM1.8_2.0", 0.1), sd_model="Hu2022")
    with pytest.raises(ValueError):
        ce.difrate_chiral(0.3, 100., 10., ce.ChiralCouplings(c4A=(0., 1e-6)), sd_model="Klos2013")


def test_hms_central_within_hu2022_band():
    """S_n(q) of 129Xe with two-body currents: the Hu2022 central value lies in the Hu2022 band (three interactions,
    rho = 0.08 ... 0.12 fm^-3) for q = 0 ... 200 MeV, the HMS central value only for q <= 55 MeV: above, HMS is
    below the Hu2022 band (0.94 times its lower edge at 60 MeV, 0.60 at 120 MeV, back to ~0.95 at 170-200 MeV).
    For 131Xe the HMS S_n is above the Hu2022 band at all q (1.08-1.32 times its upper edge), already at q = 0
    (<S_n> = -0.272 in HMS, -0.194 ... -0.239 in Hu2022)."""
    q = np.linspace(0., 0.2, 21)
    hu = np.array([ce.sd_structure_function(129, 54, q, aA=(0., 1.), two_body=(i, r), sd_model="Hu2022")
                   for i in ce.HU2022_INTERACTIONS for r in ce.HU2022_RHO_BAND])
    hu_central = np.mean([ce.sd_structure_function(129, 54, q, aA=(0., 1.), two_body=(i, ce.HU2022_RHO_CENTRAL),
                                                   sd_model="Hu2022") for i in ce.HU2022_INTERACTIONS], axis=0)
    hms = ce.sd_structure_function(129, 54, q, aA=(0., 1.), two_body="central")
    low = q <= 0.055
    assert np.all((hms[low] >= hu.min(axis=0)[low]) & (hms[low] <= hu.max(axis=0)[low]))
    assert np.all(hms[~low & (q <= 0.15)] < hu.min(axis=0)[~low & (q <= 0.15)])
    assert np.all((hu_central >= hu.min(axis=0)) & (hu_central <= hu.max(axis=0)))


def _ratio(couplings, m, limit, sigma, reference="LZ2024", halo=None):
    """R = N_model / (sigma N_ref/sigma) with the shipped reference table"""
    from rapidd.references import reference_table
    n = ce.model_counts(couplings, m, reference, halo=halo)
    return n["model"] / (sigma * reference_table(reference, limit, m))


def test_ratio_reference_models():
    """Pure SD-n (SD-p) axial-vector model at sigma_SD_n (sigma_SD_p): R = 1; standard SI isoscalar model at
    sigma_SI_p: R = N(HKMS)/N(Helm), a few per cent below 1"""
    from rapidd.alpha_map import sigmaSD_nucleon_mdm
    m = 100.
    for key, idx in (('SD_p', 0), ('SD_n', 1)):
        c = ce.ChiralCouplings(c4A=(1e-6, 0.)) if idx == 0 else ce.ChiralCouplings(c4A=(0., 1e-6))
        ref = 3 * (m * (ce.mproton, ce.mneutron)[idx] / (m + (ce.mproton, ce.mneutron)[idx]))**2 * 1e-12 \
            / (16 * np.pi) * ce.GEV2_TO_CM2
        assert _ratio(c, m, key, ref) == pytest.approx(1., rel=1e-3)
    # with the MadDM alphas (AA only, the proton-only or neutron-only combination of u and d)
    from rapidd.calc_dRdE import nucleon_counts_mdm
    for alphaq, key, idx in (({'alpha_u': (0., 0., 0.842e-6, 0.), 'alpha_d': (0., 0., 0.427e-6, 0.)}, 'SD_p', 0),
                             ({'alpha_u': (0., 0., 0.427e-6, 0.), 'alpha_d': (0., 0., 0.842e-6, 0.)}, 'SD_n', 1)):
        card = dict(CARD, AVPs=0., AVNs=0.)
        res = nucleon_counts_mdm(card, alphaq, m, ("LZ2024",))["LZ2024"]
        sig = sigmaSD_nucleon_mdm(card, alphaq, m)
        assert sig[1 - idx] < 1e-6 * sig[idx]
        assert res["limits"][0] == key
        assert res["model"] / (sig[idx] * res["ref_per_sigma"][key]) == pytest.approx(1., rel=1e-3)
    c = 1e-8
    sig_p = (m * ce.mproton / (m + ce.mproton))**2 * c**2 / np.pi * ce.GEV2_TO_CM2
    assert 0.93 < _ratio(ce.couplings_standard_SI(c), m, "SI", sig_p) < 0.99
    # the SI signal seen through the SD references
    assert 0. < _ratio(ce.couplings_standard_SI(c), m, "SD_n", sig_p) < _ratio(ce.couplings_standard_SI(c), m,
                                                                                 "SD_p", sig_p)


def test_ratio_isospin_cancellation():
    """SI with f_n/f_p = -Z/(A-Z) of 132Xe: the xenon signal (nearly) cancels, R << 1 at sigma_SI_p"""
    c = 1e-8
    fn = -54. / 78. * c
    sig_p = (100. * ce.mproton / (100. + ce.mproton))**2 * c**2 / np.pi * ce.GEV2_TO_CM2
    assert _ratio(ce.couplings_standard_SI(c, fn), 100., "SI", sig_p) < 1e-2
    # proton-only SI: R ~ (Z/A)^2 at sigma_p
    r = _ratio(ce.couplings_standard_SI(c, 0.), 100., "SI", sig_p)
    assert 0.8 * (54. / 131.)**2 < r < 1.1 * (54. / 131.)**2


def test_nucleon_counts_independent_of_density():
    from rapidd.calc_dRdE import nucleon_counts_mdm
    alphaq = {'alpha_u': (1e-9, 0., 1e-6, 0.), 'alpha_d': (1e-9, 0., 0., 2e-7)}
    r1 = nucleon_counts_mdm(dict(CARD, rhoDM=0.3), alphaq, 50.)
    r2 = nucleon_counts_mdm(dict(CARD, rhoDM=0.55), alphaq, 50.)
    for ref in ("LZ2024", "PICO60"):
        assert r1[ref]["model"] == pytest.approx(r2[ref]["model"], rel=1e-12)
        assert r1[ref]["ref_per_sigma"] == r2[ref]["ref_per_sigma"]


def test_no_signal_and_threshold():
    from rapidd.references import reference_table
    n = ce.model_counts(ce.ChiralCouplings(), 100., "LZ2024")
    assert n["model"] == 0. and n["SI"] == 0. and n["SD"] == 0.
    # below the LZ threshold the reference models have no signal: no verdict
    assert all(reference_table("LZ2024", k, 2.) == 0. for k in ("SI", "SD_n", "SD_p"))


def test_equivalent_cross_sections_are_gone():
    for name in ("equivalent_sigma", "equivalent_sigma_from_counts", "EQUIVALENT_SIGMA_KEYS", "SIGMA_REF",
                 "preferred_curves", "experiment_counts"):
        assert not hasattr(ce, name), name
    from rapidd import calc_dRdE
    assert not hasattr(calc_dRdE, "equivalent_sigma_mdm") and not hasattr(calc_dRdE, "rescaling_inputs_mdm")


def test_DDrate_save_chiral(tmp_path):
    """DDrate_save with the chiral EFT structure factors (default): total = SI + SD for Xe, Ar, Ge"""
    import os
    from rapidd.calc_dRdE import DDrate_save
    from rapidd.alpha_map import chiral_couplings_mdm
    alphaq = {'alpha_u': (1e-9, 0., 1e-6, 1e-6), 'alpha_d': (1e-9, 0., 0., 0.)}
    assert DDrate_save(CARD, alphaq, 50., str(tmp_path), targets=["xe", "ar", "ge"], save_npz=True) is None
    d = np.load(os.path.join(tmp_path, 'dRdE_nucleon.npz'))
    for t in ('Xe', 'Ar', 'Ge'):
        np.testing.assert_allclose(d['drde_' + t], d['drde_%s_SI' % t] + d['drde_%s_SD' % t], rtol=1e-12)
    assert not d['drde_Ar_SD'].any() and d['drde_Xe_SD'].all()
    E = d['energies'][[10, 300, 600]]
    c = chiral_couplings_mdm(CARD, alphaq, 50.)
    np.testing.assert_allclose(d['drde_Xe'][[10, 300, 600]], ce.difrate_chiral(0.3, 50., E, c, 'Xe'), rtol=1e-12)
    txt = np.loadtxt(os.path.join(tmp_path, 'dRdE_nucleon.dat'))
    np.testing.assert_allclose(txt[:, 1], d['drde_Xe'], rtol=1e-6)
    # one-body NREFT rates
    os.makedirs(tmp_path / 'nreft')
    DDrate_save(CARD, alphaq, 50., str(tmp_path / 'nreft'), nuclear_model='nreft', save_npz=True)
    assert 'drde_Xe_SI' not in np.load(os.path.join(tmp_path, 'nreft', 'dRdE_nucleon.npz'))
    with pytest.raises(ValueError):
        DDrate_save(CARD, alphaq, 50., str(tmp_path), nuclear_model='klos')


########################################################################################
# Counts of the DM-nucleon experiments and ratios R = N_model / N_ref(sigma)
########################################################################################
def _sigma_SI(c, m, mN=ce.mproton):
    return (m * mN / (m + mN))**2 * c**2 / np.pi * ce.GEV2_TO_CM2


def test_model_counts_split():
    """N_model = N_SI + N_SD; SD p-only / n-only partial counts"""
    c = ce.ChiralCouplings(c4A=(1e-6, -2e-7)) + ce.couplings_standard_SI(1e-9, 2e-9)
    n = ce.model_counts(c, 50., "LZ2024")
    assert set(n) == {"model", "SI", "SD", "SD_p_only", "SD_n_only"}
    assert n["model"] == pytest.approx(n["SI"] + n["SD"], rel=1e-12)
    assert n["SD_p_only"] > 0 and n["SD_n_only"] > 0
    direct = ce.lz_counts(lambda E: ce.difrate_chiral(0.3, 50., E, c, "Xe"))
    assert n["model"] == pytest.approx(direct, rel=1e-10)


def test_preferred_limits_follow_the_dominant_signal():
    si = ce.couplings_standard_SI(1e-8)
    sdp = ce.ChiralCouplings(c4A=(1e-5, 0.))
    sdn = ce.ChiralCouplings(c4A=(0., 1e-5))
    assert ce.preferred_limits(ce.model_counts(si, 50., "LZ2024"), "LZ2024") == ("SI", "SD_n", "SD_p")
    assert ce.preferred_limits(ce.model_counts(sdn, 50., "LZ2024"), "LZ2024") == ("SD_n", "SI", "SD_p")
    assert ce.preferred_limits(ce.model_counts(sdp, 50., "LZ2024"), "LZ2024") == ("SD_p", "SI", "SD_n")
    assert ce.preferred_limits(ce.model_counts(sdn, 50., "PICO60"), "PICO60") == ("SD_p",)
    # XENONnT publishes SI and SD_n only: an SD_p-dominated model uses SD_n first (an SD count, closer in shape)
    for ref in ("XENONnT_2025", "XENONnT_2026"):
        assert ce.preferred_limits(ce.model_counts(sdp, 6., ref), ref) == ("SD_n", "SI")
        assert ce.preferred_limits(ce.model_counts(sdn, 6., ref), ref) == ("SD_n", "SI")
        assert ce.preferred_limits(ce.model_counts(si, 6., ref), ref) == ("SI", "SD_n")


def test_isoscalar_SI_ratio_is_one():
    """isoscalar SI at sigma_SI (mu_N): R = 1 up to the HKMS / Helm form factor difference (a few per cent)"""
    c, m = 1e-8, 100.
    assert _ratio(ce.couplings_standard_SI(c), m, "SI", _sigma_SI(c, m, ce.mnucleon)) == pytest.approx(1., abs=0.07)


def test_isospin_violating_SI_reproduces_the_isospin_factor():
    """f_n/f_p = 2.5 on xenon: sigma_p^lim / sigma_lim^iso = A^2/(Z + (A-Z) f_n/f_p)^2 (isotope averaged, ~0.28)"""
    c, m, r = 1e-9, 100., 2.5
    R = _ratio(ce.couplings_standard_SI(c, r * c), m, "SI", _sigma_SI(c, m, ce.mnucleon))
    Z, As, f = ce.TARGETS["Xe"]
    w = np.array(f) * np.array(As)**2
    iso = np.sum(w * np.array(As, float)**2) / np.sum(w * (Z + (np.array(As) - Z) * r)**2)
    assert iso == pytest.approx(0.28, abs=0.01)
    # rescaled sigma_p limit over the published (isoscalar) limit = 1/R
    assert 1. / R == pytest.approx(iso, rel=0.07)


def test_SI_cancellation_gives_a_very_small_ratio():
    c, m = 1e-9, 100.
    assert _ratio(ce.couplings_standard_SI(c, -0.70 * c), m, "SI", _sigma_SI(c, m)) < 1e-2


def _sigma_SD(c, m, mN=ce.mproton):
    return 3 * (m * mN / (m + mN))**2 * c**2 / (16 * np.pi) * ce.GEV2_TO_CM2


def test_difrate_nreft_O4_restores_the_coefficients():
    """the one-body O_4 reference rate = rapidd.difrate_dER with the same O_4 coefficient, and leaves the
    DM-nucleon coefficients set by the user unchanged"""
    m, c4, E = 100., 1e-6, np.array([5., 20., 60.])
    rapidd.reset_coefficients()
    rapidd.set_any_Ncoeff(c4 * vev**2, 4, 'p')
    direct = rapidd.difrate_dER(0.3, m, E, target='F', basis='Fitz2012')
    rapidd.reset_coefficients()
    rapidd.set_any_Ncoeff(0.3, 1, 'n')
    rapidd.set_any_Ncoeff(0.2, 7, 'p', q_power=2)
    try:
        r = ce.difrate_nreft_O4(0.3, m, E, c4, 'p')
        assert r == pytest.approx(direct, rel=1e-12)
        assert rapidd.Cn_val(1) == 0.3 and rapidd.Cp_val(7, 2) == 0.2 and rapidd.Cp_val(4) == 0.
        # j_chi scaling as the chiral EFT SD rates: j_chi (j_chi + 1)/(3/4)
        assert ce.difrate_nreft_O4(0.3, m, E, c4, 'p', jchi=1.) == pytest.approx(r * 2. / 0.75, rel=1e-12)
    finally:
        rapidd.reset_coefficients()


def test_pico_counts_fluorine_step_efficiency():
    """PICO-60: the reference model of the SD_p limit is the one-body Fitz2012 O_4 rate (the PICO signal model), so a
    proton-only model with the PICO halo has R = HMS/Fitz2012 = 1/1.31 at sigma_SD_p; a neutron-only coupling is
    suppressed on 19F; below the 3.29 keV threshold no reference signal (0)"""
    from rapidd.references import reference_table
    m = 50.
    c4 = 1e-6
    sig_p = _sigma_SD(c4, m)
    p_only = ce.ChiralCouplings(c4A=(c4, 0.))
    R = _ratio(p_only, m, "SD_p", sig_p, "PICO60", halo=ce.PICO60_HALO_PATH)
    hms = ce.pico60_counts(lambda E: ce.difrate_chiral(0.3, m, E, p_only, 'F'))
    fitz = ce.pico60_counts(lambda E: ce.difrate_nreft_O4(0.3, m, E, c4, 'p', 'F', 'Fitz2012'))
    assert R == pytest.approx(hms / fitz, rel=1e-3)
    assert 1. / R == pytest.approx(1.305, abs=0.005)
    assert _ratio(ce.ChiralCouplings(c4A=(0., c4)), m, "SD_p", sig_p, "PICO60", halo=ce.PICO60_HALO_PATH) < 0.1
    # the step: a model whose recoils all lie below 3.29 keV has no counts
    E = np.array([3.0, 3.29, 3.5])
    assert ce.pico60_efficiency(E).tolist() == [0., 1., 1.]
    assert reference_table("PICO60", "SD_p", 2.) == 0.
    assert ce.model_counts(ce.ChiralCouplings(c4A=(c4, 0.)), 2., "PICO60")["model"] == 0.
    # scalar DM: no SD signal of the model
    assert ce.model_counts(p_only, m, "PICO60", jchi=0.)["model"] == 0.


@pytest.mark.parametrize("m", [30., 100., 1000.])
def test_pico_reference_model_weakens_the_proton_only_limit(m):
    """same halo for model and reference (PICO-60): R(HMS reference) = 1.31 R(Fitz2012 reference) for any coupling
    (here proton-only and isoscalar)"""
    from rapidd.references import reference_table
    c4 = 1e-6
    for c in (ce.ChiralCouplings(c4A=(c4, 0.)), ce.ChiralCouplings(c4A=(c4, c4))):
        n = ce.model_counts(c, m, "PICO60", halo=ce.PICO60_HALO_PATH)
        hms_ref = ce.pico60_counts(lambda E: ce.difrate_chiral(0.3, m, E, ce.ChiralCouplings(c4A=(c4, 0.)), 'F'))
        R_hms = n["model"] / hms_ref
        R = n["model"] / (_sigma_SD(c4, m) * reference_table("PICO60", "SD_p", m))
        assert R_hms / R == pytest.approx(1.307, abs=0.006)
    assert 1. / _ratio(ce.ChiralCouplings(c4A=(c4, 0.)), m, "SD_p", _sigma_SD(c4, m), "PICO60",
                       halo=ce.PICO60_HALO_PATH) == pytest.approx(1.307, abs=0.006)


def test_pico_published_halo():
    """N_ref of PICO-60 uses the SHM of arXiv:1902.04031 (v0 = 220, vesc = 544, vEarth = 232 km/s); the PICO halo
    is slower than the SHM of arXiv:2105.00599: fewer events at the same cross section"""
    from rapidd.references import reference_per_sigma, window_counts
    m = 100.
    pub = reference_per_sigma("PICO60", "SD_p", m)
    rapidd.read_halo(rapidd.halo_path)
    shm = window_counts("PICO60", ce.reference_spectrum("PICO60", "SD_p", m, 1e-40)) / 1e-40
    assert 1.05 < shm / pub < 1.15
    rapidd.read_halo(rapidd.halo_path)


def test_nucleon_counts_mdm():
    from rapidd.calc_dRdE import nucleon_counts_mdm
    from rapidd.references import reference_table
    from rapidd.alpha_map import chiral_couplings_mdm
    alphaq = {'alpha_u': (1e-9, 0., 1e-6, 0.), 'alpha_d': (2e-9, 0., 0., 0.)}
    out = nucleon_counts_mdm(CARD, alphaq, 50.)
    assert set(out) == {"LZ2024", "PICO60", "XENONnT_2025", "XENONnT_2026"}
    for ref in ("XENONnT_2025", "XENONnT_2026"):
        assert out[ref]["model"] > 0. and set(out[ref]["ref_per_sigma"]) == {"SI", "SD_n"}
        assert out[ref]["model"] == pytest.approx(ce.model_counts(chiral_couplings_mdm(CARD, alphaq, 50.), 50., ref,
                                                                    halo=rapidd.halo_path)["model"], rel=1e-10)
    assert out["LZ2024"]["limits"][0] in ("SI", "SD_n", "SD_p") and out["PICO60"]["limits"] == ("SD_p",)
    assert out["PICO60"]["ref_per_sigma"] == {"SD_p": reference_table("PICO60", "SD_p", 50.)}
    counts = ce.model_counts(chiral_couplings_mdm(CARD, alphaq, 50.), 50., "LZ2024", halo=rapidd.halo_path)
    assert out["LZ2024"]["model"] == pytest.approx(counts["model"], rel=1e-10)
    # SI fraction of the signal: N_SI / (N_SI + N_SD), 1 for an SI-only model, nan without signal
    assert out["LZ2024"]["si_fraction"] == pytest.approx(counts["SI"] / counts["model"], rel=1e-10)
    assert 0. < out["LZ2024"]["si_fraction"] < 1.
    si_only = nucleon_counts_mdm(CARD, {'alpha_u': (1e-9, 0., 0., 0.)}, 50.)
    assert si_only["LZ2024"]["si_fraction"] == pytest.approx(1.)
    assert np.isnan(nucleon_counts_mdm(CARD, {'alpha_u': (0., 0., 0., 0.)}, 50.)["LZ2024"]["si_fraction"])


########################################################################################
# XENONnT (2025) and (2026): efficiencies, Klos2013 and the ratios at the limit
########################################################################################
def test_xenonnt_efficiencies():
    """the efficiency tables are read as written (lib/efficiency_tables/XENONnT_NR_202x.dat): ranges, peaks and
    a few values"""
    for year, (E0, Epeak, peak) in {"2025": (0.51, 3.5, 0.1418), "2026": (0.5, 2.5, 0.1294)}.items():
        t = np.loadtxt(ce.XENONNT_EFF_PATHS[year])
        E, eff = ce.xenonnt_efficiency(year)
        assert E[0] == pytest.approx(E0) and E[-1] == pytest.approx(5.)
        assert t[:, 1].max() == pytest.approx(peak, abs=5e-4)
        assert t[np.argmax(t[:, 1]), 0] == pytest.approx(Epeak, abs=0.2)
        assert np.all(eff >= 0.) and np.all(eff < 0.2)
        np.testing.assert_allclose(np.interp(t[:, 0], E, eff), t[:, 1], rtol=0.02, atol=1e-5)
    # the integral of a flat spectrum is the integral of the efficiency
    for year in ("2025", "2026"):
        t = np.loadtxt(ce.XENONNT_EFF_PATHS[year])
        assert ce.xenonnt_counts(lambda E: np.ones_like(E), year) == pytest.approx(
            np.trapezoid(t[:, 1], t[:, 0]), rel=1e-3)


@pytest.mark.parametrize("reference", ["XENONnT_2025", "XENONnT_2026"])
def test_xenonnt_window_is_0p5_to_5_keV(reference):
    """nothing is counted outside [0.5, 5] keV (both analyses truncate the recoil spectrum there)"""
    from rapidd.references import window_counts
    below = window_counts(reference, lambda E: np.where(np.asarray(E) < 0.5, 1., 0.))
    above = window_counts(reference, lambda E: np.where(np.asarray(E) > 5., 1., 0.))
    inside = window_counts(reference, lambda E: np.ones_like(E))
    assert below == 0. and above == 0. and inside > 0.
    # a light WIMP whose recoils all lie below 0.5 keV gives no reference signal
    from rapidd.references import reference_table
    assert reference_table(reference, "SI", 1.) == 0. and reference_table(reference, "SD_n", 1.) == 0.


# S_N of wimprates v0.5.0 (data/sd/structure_f_erec_xe.pkl) at E_R = 0, 10, 25 keV
_WIMPRATES_SD = {(129, "n", "central"): (0.16216111, 0.08912664, 0.03385045),
                 (131, "n", "central"): (0.12690607, 0.06902768, 0.03202971),
                 (129, "n", "up"): (0.18482088, 0.10213434, 0.03933458),
                 (129, "n", "down"): (0.13950135, 0.07611893, 0.02836633),
                 (129, "p", "central"): (0.00468501, 0.0030073, 0.00150245)}

# Klos et al. 2013, Table IV: S_n (1b+2b min, max) = exp(-u) sum_n c_n u^n, u = p^2 b^2/2
_KLOS_TABLE_IV = {
    129: (2.2853, (0.146535, -0.409290, 0.521423, -0.374011, 0.162155, -0.0424842, 0.00674911, -6.33434e-4,
                   3.20266e-5, -6.54245e-7),
          (0.179056, -0.508334, 0.657560, -0.477988, 0.209437, -0.0554186, 0.00889251, -8.42977e-4, 4.30517e-5,
           -8.88774e-7)),
    131: (2.2905, (0.111627, -0.308602, 0.474842, -0.375201, 0.182382, -0.0539711, 0.00944180, -9.34456e-4,
                   4.73386e-5, -9.01514e-7),
          (0.136735, -0.393930, 0.617924, -0.488443, 0.234645, -0.0681357, 0.0116393, -0.00111487, 5.34878e-5,
           -9.03594e-7))}


def test_klos2013_tables_are_wimprates():
    """Klos2013_SD.txt reproduces the wimprates v0.5.0 structure factors; central = (up + down)/2"""
    for (A, N, a), values in _WIMPRATES_SD.items():
        np.testing.assert_allclose(ce.klos2013_structure_factor(A, N, [0., 10., 25.], a), values, rtol=3e-6)
    E = np.linspace(0., 50., 11)
    for A in ce.KLOS2013_ISOTOPES:
        for N in "np":
            S = {a: ce.klos2013_structure_factor(A, N, E, a) for a in ce.KLOS2013_ASSUMPTIONS}
            np.testing.assert_allclose(S["central"], 0.5 * (S["up"] + S["down"]), rtol=1e-6)
    assert ce.klos2013_structure_factor(129, "n", 1e3) == 0.
    with pytest.raises(ValueError):
        ce.klos2013_structure_factor(132, "n", 1.)


def test_klos2013_tables_against_the_fits_of_the_paper():
    """the hand-traced band of wimprates against the Table IV fits of Klos et al. 2013 (1b+2b): central /
    mean(min, max) within 3% for E_R < 10 keV (129Xe: -0.4 ... +2%, 131Xe: +2.0 ... +2.4%)"""
    from rapidd.core import amu
    E = np.linspace(0., 10., 21)
    for A, (b, cmin, cmax) in _KLOS_TABLE_IV.items():
        mT = {129: 128.9047794, 131: 130.9050824}[A] * amu
        u = (np.sqrt(2. * mT * E * 1e-6) * b / ce.HBARC)**2 / 2.
        smin = np.exp(-u) * np.polyval(cmin[::-1], u)
        smax = np.exp(-u) * np.polyval(cmax[::-1], u)
        ratio = ce.klos2013_structure_factor(A, "n", E) / (0.5 * (smin + smax))
        print(A, np.round(ratio, 4))
        assert np.all(np.abs(ratio - 1.) < 0.03)


def test_klos2013_normalization_is_hms():
    """same normalization as HMS2020 (S_N(0) = (2J+1)(J+1)/(pi J) <S_N>^2 with the two-body currents): at q -> 0
    the neutron-only Klos2013 rate is within 3% of the HMS2020 central one"""
    m, c = 50., 1e-6
    E = np.array([1e-4])
    klos = ce.difrate_klos2013(0.3, m, E, c, "n")
    hms = ce.difrate_chiral(0.3, m, E, ce.ChiralCouplings(c4A=(0., c)), "Xe")[0]
    print("Klos2013 / HMS2020 at q -> 0: %.4f" % (klos[0] / hms))
    assert klos[0] / hms == pytest.approx(1., abs=0.03)
    # j_chi scaling as the chiral EFT SD rates
    assert ce.difrate_klos2013(0.3, m, E, c, "n", jchi=1.)[0] == pytest.approx(klos[0] * 2. / 0.75, rel=1e-12)
    with pytest.raises(ValueError):
        ce.difrate_klos2013(0.3, m, E, c, "n", target="Ge")


@pytest.mark.parametrize("reference", ["XENONnT_2025", "XENONnT_2026"])
@pytest.mark.parametrize("m", [4., 6., 10.])
def test_xenonnt_ratios_at_the_limit(reference, m):
    """isoscalar SI at sigma_SI (mu_N): R = N(HKMS)/N(Helm) ~ 1; neutron-only SD at sigma_SD_n: R = 1 for XENONnT
    (2026) (HMS2020 reference), R = N(HMS2020)/N(Klos2013) = 0.96 - 0.98 for XENONnT (2025); reference halo (SHM)"""
    from rapidd.references import reference_table
    c = 1e-8
    R_si = _ratio(ce.couplings_standard_SI(c), m, "SI", _sigma_SI(c, m, ce.mnucleon), reference, rapidd.halo_path)
    assert R_si == pytest.approx(1., abs=0.03)
    c4 = 1e-6
    n_only = ce.ChiralCouplings(c4A=(0., c4))
    R_sd = _ratio(n_only, m, "SD_n", _sigma_SD(c4, m, ce.mneutron), reference, rapidd.halo_path)
    if reference == "XENONnT_2026":
        assert R_sd == pytest.approx(1., rel=1e-3)
    else:
        hms = ce.xenonnt_counts(lambda E: ce.difrate_chiral(0.3, m, E, n_only, "Xe"), "2025")
        klos = ce.xenonnt_counts(lambda E: ce.difrate_klos2013(0.3, m, E, c4, "n"), "2025")
        assert R_sd == pytest.approx(hms / klos, rel=1e-3)
        print("XENONnT (2025), %g GeV: N(HMS2020)/N(Klos2013) = %.4f" % (m, R_sd))
        assert 0.94 < R_sd < 1.0
    assert reference_table(reference, "SD_n", m) > 0.

