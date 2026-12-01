'''Halo of the published DM-electron limits: rapidd.electron.dme_halo_ratio (S(halo of the limit) / S(halo of the
model), the factor applied by MadDM to the rescaled XENONnT, DAMIC-M and DarkSide-50 limits).'''
import numpy as np
import pytest

import rapidd
from rapidd.electron import (dme_halo_ratio, dme_limit_signal, ds50_mean_electrons, ds50_window_efficiency,
                             DME_LIMIT_EXPERIMENTS, DME_REFERENCE_HALOS)

from conftest import PAPER_HALO


@pytest.fixture(scope="module")
def lisanti_halo(tmp_path_factory):
    path = str(tmp_path_factory.mktemp("halo") / "Lisanti.dat")
    rapidd.calc_halo(path, profile="Lisanti", k_lisanti=1.5)
    return path


def test_reference_halo_is_the_default_shm():
    assert all(DME_REFERENCE_HALOS[e] == rapidd.halo_path for e in DME_LIMIT_EXPERIMENTS)
    assert dme_halo_ratio("XENONnT", 0.1, rapidd.halo_path) == 1.


def test_ds50_ionization_response_matches_the_window():
    # arXiv:2207.11968: 4 - 170 e- = 0.06 - 21 keV_er
    assert ds50_mean_electrons(0.06) == pytest.approx(4., abs=0.1)
    assert ds50_mean_electrons(21.) == pytest.approx(170., rel=0.03)
    eff = ds50_window_efficiency(np.array([0.01, 0.06, 1., 40.]))
    assert eff[0] < 1e-3 and 0.5 < eff[1] < 1. and eff[2] == pytest.approx(1.) and eff[3] < 1e-3


@pytest.mark.parametrize("experiment, mass", [("XENONnT", 0.05), ("DAMIC-M", 0.005), ("DarkSide-50", 0.03)])
def test_suppressed_tail_weakens_the_limit(experiment, mass, lisanti_halo):
    # the Lisanti halo has fewer fast particles than the SHM: less signal, weaker limit (ratio > 1), and the effect
    # decreases with the DM mass
    low = dme_halo_ratio(experiment, mass, lisanti_halo)
    high = dme_halo_ratio(experiment, 0.5, lisanti_halo)
    assert low > high > 1.


def test_coefficients_and_halo_are_restored(lisanti_halo):
    rapidd.reset_coefficients()
    rapidd.set_any_Ecoeff(0.3, 4)
    rapidd.set_any_Ecoeff(0.2, 1, interaction="long-range")
    dme_halo_ratio("XENONnT", 0.1, lisanti_halo)
    assert rapidd.Ce_val(4) == 0.3 and rapidd.Ce_LR_val(1) == 0.2 and rapidd.Ce_val(1) == 0.
    rapidd.reset_coefficients()
    # the halo of the model stays loaded: the same signal as with an explicit read
    s_loaded = dme_limit_signal("DarkSide-50", 0.1)
    assert s_loaded == pytest.approx(dme_limit_signal("DarkSide-50", 0.1, lisanti_halo))
    assert dme_limit_signal("DarkSide-50", 0.1, PAPER_HALO) != pytest.approx(s_loaded)
    rapidd.read_halo(rapidd.halo_path)


def test_no_signal_below_the_window():
    # 1 MeV: below the end point of every window
    assert np.isnan(dme_halo_ratio("DarkSide-50", 0.001, PAPER_HALO))


@pytest.mark.parametrize("experiment, mass", [("XENONnT", 0.04), ("DAMIC-M", 0.002), ("DarkSide-50", 0.014)])
def test_same_halo_gives_the_same_signal(experiment, mass, tmp_path):
    # the shortcut for identical paths is bypassed: a copy of the default table and the SHM integrated numerically
    import shutil
    copy, numeric = str(tmp_path / "SHM_copy.dat"), str(tmp_path / "SHM_numeric.dat")
    shutil.copy(rapidd.halo_path, copy)
    rapidd.calc_halo(numeric, profile="SHM_numeric")
    s0 = dme_limit_signal(experiment, mass, rapidd.halo_path)
    assert dme_limit_signal(experiment, mass, copy) == s0
    assert dme_limit_signal(experiment, mass, numeric) == pytest.approx(s0, rel=1e-3)
    rapidd.read_halo(rapidd.halo_path)
