"""Reference registry, window integration and reference-count tables (rapidd.references): N_ref(sigma)/sigma of
the published limits and of the neutrino fogs, precomputed with the inputs of the collaboration or of the paper."""
import os

import numpy as np
import pytest

import rapidd
from rapidd import chiral_eft as ce
from rapidd import references as rf


@pytest.fixture(autouse=True)
def default_halo():
    rapidd.read_halo(rapidd.halo_path)
    rapidd.reset_coefficients()
    yield
    rapidd.read_halo(rapidd.halo_path)
    rapidd.reset_coefficients()


NUCLEON_CASES = [("LZ2024", "SI"), ("LZ2024", "SD_n"), ("LZ2024", "SD_p"), ("PICO60", "SD_p")]


def _first_nonzero_mass(reference, limit):
    t = rf.load_reference_table(reference)
    col = t["limits"].index(limit)
    return t["mDM"][np.argmax(t["values"][:, col] > 0)]


@pytest.mark.parametrize("reference,limit", NUCLEON_CASES)
def test_table_matches_live_computation(reference, limit):
    m0 = _first_nonzero_mass(reference, limit)
    for m in (1.3 * m0, 37.3, 312.7, 4567.):
        live = rf.reference_per_sigma(reference, limit, m)
        assert live > 0
        assert rf.reference_table(reference, limit, m) == pytest.approx(live, rel=1e-3), m


@pytest.mark.parametrize("reference", ["LZ2024", "PICO60"])
def test_table_header_states_the_inputs(reference):
    ref = rf.REFERENCES[reference]
    with open(rf.reference_table_path(reference)) as f:
        header = "".join(line for line in f if line.startswith("#"))
    for text in (os.path.basename(ref.halo), ref.window, ref.responses, ref.source, ref.target):
        assert text in header, text
    for limit in ref.limits:
        assert ref.signal[limit] in header
    assert "RAPIDD commit" in header and "python -m rapidd.references" in header
    assert "rho = 0.3" in header and "j_chi = 1/2" in header


@pytest.mark.parametrize("reference,limit", NUCLEON_CASES)
def test_below_threshold_and_outside_grid(reference, limit):
    m0 = _first_nonzero_mass(reference, limit)
    assert rf.reference_table(reference, limit, 0.99 * m0) == 0.
    assert rf.reference_table(reference, limit, 1e-3) == 0.
    assert np.isnan(rf.reference_table(reference, limit, 1e9))
    # never negative nor inf just above the first nonzero mass
    for m in m0 * (1. + np.geomspace(1e-6, 1e-1, 40)):
        v = rf.reference_table(reference, limit, m)
        assert np.isfinite(v) and v >= 0.


@pytest.mark.parametrize("reference,limit", NUCLEON_CASES)
def test_reference_counts_are_the_direct_integral(reference, limit):
    m, sigma = 80., 3e-44
    rapidd.read_halo(rf.REFERENCES[reference].halo)
    direct = rf.window_counts(reference, ce.reference_spectrum(reference, limit, m, sigma))
    rapidd.read_halo(rapidd.halo_path)
    assert sigma * rf.reference_per_sigma(reference, limit, m) == pytest.approx(direct, rel=1e-10)


def test_reference_per_sigma_restores_halo_and_coefficients():
    rapidd.read_halo(ce.PICO60_HALO_PATH)
    rapidd.set_any_Ncoeff(0.3, 1, 'n')
    rf.reference_per_sigma("PICO60", "SD_p", 50.)
    rf.reference_per_sigma("LZ2024", "SI", 50.)
    assert rapidd.loaded_halo() == ce.PICO60_HALO_PATH
    assert rapidd.Cn_val(1) == 0.3 and rapidd.Cp_val(4) == 0.


def test_registry_entries():
    lz, pico = rf.REFERENCES["LZ2024"], rf.REFERENCES["PICO60"]
    assert lz.target == "Xe" and lz.limits == ("SI", "SD_n", "SD_p")
    assert lz.signal == {"SI": "Helm", "SD_n": "HMS2020", "SD_p": "HMS2020"}
    assert lz.halo == rapidd.halo_path
    assert pico.target == "F" and pico.limits == ("SD_p",) and pico.signal == {"SD_p": "Fitz2012"}
    assert pico.halo == ce.PICO60_HALO_PATH and "approximation" in pico.notes
    # XLZD: the LZ 2024 inputs (its efficiency is not published)
    assert rf.resolve("XLZD") == "LZ2024"
    assert rf.reference_table("XLZD", "SI", 100.) == rf.reference_table("LZ2024", "SI", 100.)
    with pytest.raises(KeyError):
        rf.resolve("LUX")
