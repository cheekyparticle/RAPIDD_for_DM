'''References of the published DM-electron limits (rapidd.references: XENONnT_2026_e, DAMICM2025, DarkSide50) and the
response options of the DM-electron rate (Essig2017 and Catena2019 for xenon, QCDark1 and QCDark2 for silicon).'''
import os
import warnings

import numpy as np
import pytest

import rapidd
from rapidd import references as rf
from rapidd.electron import (coeff_from_sigma_e, difrate_electron, ds50_mean_electrons, ds50_window_efficiency,
                             QCDARK1_DIR_ENV, XE_SHELLS_PAPER)

EXP_DIR = rapidd.core.experiments_dir
needs_qcdark1 = pytest.mark.skipif(not os.environ.get(QCDARK1_DIR_ENV),
                                   reason="QCDark1 responses not available (set %s, see "
                                          "lib/crystal_responses/README.md)" % QCDARK1_DIR_ENV)


@pytest.fixture(autouse=True)
def default_state():
    rapidd.read_halo(rapidd.halo_path)
    for t in ("Xe", "Ar"):
        rapidd.read_atomic_responses(target=t)
    rapidd.reset_coefficients()
    yield
    rapidd.reset_coefficients()
    rapidd.read_halo(rapidd.halo_path)


@pytest.fixture(scope="module")
def lisanti_halo(tmp_path_factory):
    path = str(tmp_path_factory.mktemp("halo") / "Lisanti.dat")
    rapidd.calc_halo(path, profile="Lisanti", k_lisanti=1.5)
    return path


def _column(path, m, col=2):
    rows = np.loadtxt(path)
    i = np.argmin(np.abs(np.log(rows[:, 0] / m)))
    assert rows[i, 0] == pytest.approx(m, rel=1e-3)
    return rows[i, col]


def _rate(m, target, responses, shells=None):
    rapidd.reset_coefficients()
    rapidd.set_any_Ecoeff(coeff_from_sigma_e(1e-40, m), 1)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        r = difrate_electron(0.3, m, target=target, shells=shells, responses=responses)
    rapidd.reset_coefficients()
    return r


@pytest.mark.parametrize("m", [9.999963e-02, 4.999994e-01])
def test_essig2017_reproduces_wimprates(m):
    """the Essig2017 rate in the XENONnT ROI = S_wimprates of examples/xenonnt_dme_limit_rapidd_ff.py, i.e.
    S_RAPIDD(Catena2019) / column 3 of XENONnT_2026_DMe_SI_RAPIDD_FF.dat, within 3%: column 3 underestimates the
    wimprates formula integrated directly by 1.6 - 2.3% (linear interpolation of its 80-point spectra), while the
    Essig2017 option reproduces it within 0.5% (lib/atomic_responses/Essig2017/README.md)"""
    s_cat = rf.window_counts("XENONnT_2026_e", _rate(m, "Xe", "Catena2019", XE_SHELLS_PAPER))
    s_ess = rf.window_counts("XENONnT_2026_e", _rate(m, "Xe", "Essig2017", XE_SHELLS_PAPER))
    s_wr = s_cat / _column(os.path.join(EXP_DIR, "XENONnT", "XENONnT_2026_DMe_SI_RAPIDD_FF.dat"), m)
    assert s_ess == pytest.approx(s_wr, rel=0.03)


@needs_qcdark1
@pytest.mark.parametrize("m", [5.5e-03, 1.930698e-02, 2.275846e-01])
def test_qcdark1_reproduces_damicm_script(m):
    """the QCDark1 (MTF screening) signal of DAMIC-M = S_DAMIC-M of examples/damicm_dme_limit_rapidd.py, i.e.
    S_RAPIDD(QCDark2) / column 3 of DAMIC-M_2025_DMe_heavy_QCDark_RAPIDD.dat"""
    s2 = rf.window_counts("DAMICM2025", _rate(m, "Si", "QCDark2"))
    s1 = 1e-40 * rf.reference_per_sigma("DAMICM2025", "e", m)
    path = os.path.join(EXP_DIR, "DAMIC-M", "DAMIC-M_2025_DMe_heavy_QCDark_RAPIDD.dat")
    assert s1 == pytest.approx(s2 / _column(path, m), rel=0.02)
    # the QCDark1 option of difrate_electron: the same tables with the RAPIDD quadrature (log-log in q), 4 - 6% lower
    engine = rf.window_counts("DAMICM2025", _rate(m, "Si", "QCDark1"))
    assert 0.9 < engine / s1 < 1.


def test_qcdark1_needs_the_user_tables(monkeypatch):
    monkeypatch.delenv(QCDARK1_DIR_ENV, raising=False)
    rapidd.set_any_Ecoeff(1., 1)
    with pytest.raises(FileNotFoundError, match=QCDARK1_DIR_ENV):
        difrate_electron(0.3, 0.1, target="Si", responses="QCDark1")


def test_xenonnt_efficiency_is_one_and_documented():
    ref = rf.REFERENCES["XENONnT_2026_e"]
    assert "not yet reported" in ref.notes
    with open(rf.reference_table_path("XENONnT_2026_e")) as f:
        assert "not yet reported" in f.read()


def test_ds50_ionization_response_matches_the_window():
    # arXiv:2207.11968: 4 - 170 e- = 0.06 - 21 keV_er
    assert ds50_mean_electrons(0.06) == pytest.approx(4., abs=0.1)
    assert ds50_mean_electrons(21.) == pytest.approx(170., rel=0.03)
    eff = ds50_window_efficiency(np.array([0.01, 0.06, 1., 40.]))
    assert eff[0] < 1e-3 and 0.5 < eff[1] < 1. and eff[2] == pytest.approx(1.) and eff[3] < 1e-3


def test_reference_per_sigma_restores_coefficients_halo_and_responses(lisanti_halo):
    rapidd.read_halo(lisanti_halo)
    rapidd.set_any_Ecoeff(0.3, 4)
    rapidd.set_any_Ecoeff(0.2, 1, interaction="long-range")
    a = rf.reference_per_sigma("XENONnT_2026_e", "e", 0.1)
    rf.reference_per_sigma("DarkSide50", "e", 0.1)
    assert rapidd.Ce_val(4) == 0.3 and rapidd.Ce_LR_val(1) == 0.2 and rapidd.Ce_val(1) == 0.
    assert rapidd.loaded_halo() == lisanti_halo
    # the Catena2019 xenon W_1 is loaded again after the Essig2017 reference
    assert os.path.abspath(rapidd.loaded_atomic_responses("Xe", 1)) == \
        os.path.abspath(os.path.join(rapidd.atomic_resp_dir, "atomic_response_1"))
    # the reference uses its own halo, not the loaded one
    rapidd.read_halo(rapidd.halo_path)
    assert rf.reference_per_sigma("XENONnT_2026_e", "e", 0.1) == a


def test_essig_option_rejects_higher_responses():
    rapidd.set_any_Ecoeff(1., 1)
    with pytest.raises(ValueError):
        difrate_electron(0.3, 0.1, responses="Essig2017", resp=2)
    with pytest.raises(ValueError):
        difrate_electron(0.3, 0.1, target="Ar", responses="Essig2017")
    with pytest.raises(ValueError):
        difrate_electron(0.3, 0.1, target="Si", responses="Essig2017")
    with pytest.raises(ValueError):
        difrate_electron(0.3, 0.1, responses="DarkELF")
    rapidd.set_any_Ecoeff(1., 7)   # O_7 needs W_2 ... W_4
    with pytest.raises(ValueError):
        difrate_electron(0.3, 0.1, responses="Essig2017")


def test_no_signal_below_the_window():
    # 1 MeV: below the end point of every window
    for ref in ("XENONnT_2026_e", "DarkSide50"):
        assert rf.reference_per_sigma(ref, "e", 0.001) == 0.
        assert rf.reference_table(ref, "e", 0.001) == 0.


def test_electron_registry_entries():
    for name, target, responses in (("XENONnT_2026_e", "Xe", "Essig2017"), ("DAMICM2025", "Si", "QCDark1"),
                                    ("DarkSide50", "Ar", "Catena2019")):
        ref = rf.REFERENCES[name]
        assert ref.target == target and ref.limits == ("e",) and ref.responses == responses
        assert ref.halo == rapidd.halo_path and "heavy mediator" in ref.signal["e"]


def test_reference_per_sigma_restores_the_default_responses_when_none_was_tracked():
    """with no xenon responses read from Python before, the reference computation leaves the default (Catena2019)
    W_1 loaded, not the Essig2017 one"""
    rapidd.core._LOADED_ATOMIC.clear()
    rf.reference_per_sigma("XENONnT_2026_e", "e", 0.1)
    assert os.path.abspath(rapidd.loaded_atomic_responses("Xe", 1)) == \
        os.path.abspath(os.path.join(rapidd.atomic_resp_dir, "atomic_response_1"))


def test_generator_skips_the_qcdark1_references_without_their_tables(monkeypatch):
    monkeypatch.delenv(QCDARK1_DIR_ENV, raising=False)
    names = rf.tables_to_write(["all"])
    assert "DAMICM2025" not in names and "Fog_e_Carew2023_Si" not in names and "LZ2024" in names
    monkeypatch.setenv(QCDARK1_DIR_ENV, "/somewhere")
    assert "DAMICM2025" in rf.tables_to_write(["all"])
