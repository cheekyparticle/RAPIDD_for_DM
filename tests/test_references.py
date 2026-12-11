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


NUCLEON_CASES = [("LZ2024", "SI"), ("LZ2024", "SD_n"), ("LZ2024", "SD_p"), ("PICO60", "SD_p"),
                 ("Fog_Xe_OHare2021", "SI"), ("Fog_Xe_OHare2021", "SD_n"), ("Fog_Xe_OHare2021", "SD_p"),
                 ("XENONnT_2025", "SI"), ("XENONnT_2025", "SD_n"), ("XENONnT_2026", "SI"), ("XENONnT_2026", "SD_n")]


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


@pytest.mark.parametrize("reference", ["LZ2024", "PICO60", "XENONnT_2025", "XENONnT_2026", "Fog_Xe_OHare2021",
                                       "XENONnT_2026_e", "DAMICM2025", "DarkSide50"])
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


ELECTRON_CASES = [("XENONnT_2026_e", "e"), pytest.param("DAMICM2025", "e", marks=pytest.mark.skipif(
    not os.environ.get("RAPIDD_QCDARK1_DIR"), reason="QCDark1 responses not available")), ("DarkSide50", "e")]


@pytest.mark.parametrize("reference,limit", ELECTRON_CASES)
def test_electron_table_matches_live_computation(reference, limit):
    m0 = _first_nonzero_mass(reference, limit)
    for m in (1.3 * m0, 0.0123, 0.0873, 0.731, 7.31):
        if m < m0:
            continue
        live = rf.reference_per_sigma(reference, limit, m)
        assert live > 0
        assert rf.reference_table(reference, limit, m) == pytest.approx(live, rel=1e-3), m


@pytest.mark.parametrize("reference,limit", [("XENONnT_2026_e", "e"), ("DAMICM2025", "e"), ("DarkSide50", "e")])
def test_electron_below_threshold_and_outside_grid(reference, limit):
    m0 = _first_nonzero_mass(reference, limit)
    assert rf.reference_table(reference, limit, 0.99 * m0) == 0.
    assert np.isnan(rf.reference_table(reference, limit, 1e9))
    for m in m0 * (1. + np.geomspace(1e-6, 1e-1, 40)):
        v = rf.reference_table(reference, limit, m)
        assert np.isfinite(v) and v >= 0.


@pytest.mark.parametrize("reference,limit", NUCLEON_CASES)
def test_below_threshold_and_outside_grid(reference, limit):
    m0 = _first_nonzero_mass(reference, limit)
    assert rf.reference_table(reference, limit, 0.99 * m0) == 0.
    assert rf.reference_table(reference, limit, 1e-3) == 0.
    assert np.isnan(rf.reference_table(reference, limit, 1e16))
    # never negative nor inf just above the first nonzero mass
    for m in m0 * (1. + np.geomspace(1e-6, 1e-1, 40)):
        v = rf.reference_table(reference, limit, m)
        assert np.isfinite(v) and v >= 0.


@pytest.mark.parametrize("reference,limit", NUCLEON_CASES)
def test_nucleon_tables_reach_the_extrapolation_of_the_limits(reference, limit):
    # the published DM-nucleon limits are extrapolated up to 1e15 GeV in MadDM: the tables reach it, and for
    # mDM >> m_T they scale as 1/mDM
    m = np.array([1e7, 1e10, 1e13, 1e15])
    v = np.array([rf.reference_table(reference, limit, x) for x in m])
    assert np.all(np.isfinite(v)) and np.all(v > 0.)
    assert v * m == pytest.approx(np.full(4, v[0] * m[0]), rel=1e-4)
    assert rf.reference_table(reference, limit, 1e12) == pytest.approx(
        rf.reference_per_sigma(reference, limit, 1e12), rel=1e-3)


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
    # XENONnT (2025) and (2026): SI and SD_n only, the signal models stated in the papers, the SHM halo
    x25, x26 = rf.REFERENCES["XENONnT_2025"], rf.REFERENCES["XENONnT_2026"]
    assert x25.target == x26.target == "Xe" and x25.limits == x26.limits == ("SI", "SD_n")
    assert x25.signal == {"SI": "Helm", "SD_n": "Klos2013"} and x26.signal == {"SI": "Helm", "SD_n": "HMS2020"}
    assert x25.halo == x26.halo == rapidd.halo_path
    assert (x25.window, x26.window) == ("XENONnT_NR_2025.dat", "XENONnT_NR_2026.dat")
    assert (x25.source, x26.source) == ("arXiv:2409.17868", "arXiv:2601.11296")
    for x in (x25, x26):
        assert "integrated efficiency" in x.notes and "power-constrained" in x.notes and "wimprates" in x.notes
    # the DM-electron reference of the same S2-only paper is distinct (other window and limit)
    assert rf.REFERENCES["XENONnT_2026_e"].limits == ("e",) and "XENONnT_S2only" not in rf.REFERENCES
    assert rf.ELECTRON_REFERENCES[0] == "XENONnT_2026_e"
    # XLZD: the LZ 2024 inputs (its efficiency is not published)
    assert rf.resolve("XLZD") == "LZ2024"
    assert rf.reference_table("XLZD", "SI", 100.) == rf.reference_table("LZ2024", "SI", 100.)
    with pytest.raises(KeyError):
        rf.resolve("LUX")


def test_xenon_fog_reference():
    """Fog_Xe_OHare2021: the LZ signal models with the halo of NeutrinoFog and efficiency 1 on [1e-4, 200] keV, so at
    100 GeV the SI value is larger than the LZ 2024 one (no efficiency loss)"""
    fog = rf.REFERENCES["Fog_Xe_OHare2021"]
    assert fog.target == "Xe" and fog.limits == ("SI", "SD_n", "SD_p")
    assert fog.signal == rf.REFERENCES["LZ2024"].signal
    assert "coarse reference" in fog.notes and "Gaussian SD form factor" in fog.notes
    assert os.path.basename(fog.halo) == "halo_table_SHM_OHare2021.dat" and os.path.isfile(fog.halo)
    ratio = rf.reference_table("Fog_Xe_OHare2021", "SI", 100.) / rf.reference_table("LZ2024", "SI", 100.)
    print("fog / LZ 2024 SI at 100 GeV: %.3f" % ratio)
    assert 1. < ratio < 5.
    # the full recoil spectrum: the window integral of a flat spectrum is the window width
    assert rf.window_counts("Fog_Xe_OHare2021", lambda E: np.ones_like(E)) == pytest.approx(200. - 1e-4, rel=1e-6)


def test_ohare_halo_table_is_documented():
    with open(os.path.join(os.path.dirname(ce.PICO60_HALO_PATH), "README.md")) as f:
        text = f.read()
    section = text[text.index("halo_table_SHM_OHare2021.dat"):]
    for item in ("NeutrinoFog", "MeanInverseSpeed_SHM", "sig_v = 167", "v_esc = 533", "v_lab = 245.6",
                 "arXiv:2109.03116", "calc_halo"):
        assert item in section, item


FOGS = {"Xe": ("XENONnT_2026_e", "Essig2017"), "Si": ("DAMICM2025", "QCDark1"), "Ar": ("DarkSide50", "Catena2019")}


@pytest.mark.parametrize("target", ["Xe", "Si", "Ar"])
def test_electron_fog_references(target):
    """Fog_e_Carew2023_<T>: heavy mediator, the SHM, the responses of the limit of the same target and efficiency 1
    over the whole ionization signal, so the fog value is >= the limit reference at the same mass"""
    name = "Fog_e_Carew2023_%s" % target
    fog, (limit_ref, responses) = rf.REFERENCES[name], FOGS[target]
    assert fog.target == target and fog.limits == ("e",) and fog.responses == responses
    assert fog.halo == rapidd.halo_path and fog.signal == rf.REFERENCES[limit_ref].signal
    assert "coarse reference" in fog.notes and "AMPSCI / DarkELF" in fog.notes and "arXiv:2312.04303" in fog.source
    for m in (0.0123, 0.0873, 0.731, 7.31):
        lim = rf.reference_table(limit_ref, "e", m)
        assert rf.reference_table(name, "e", m) >= lim * (1. - 1e-3), m


@pytest.mark.parametrize("target", ["Xe", pytest.param("Si", marks=pytest.mark.skipif(
    not os.environ.get("RAPIDD_QCDARK1_DIR"), reason="QCDark1 responses not available")), "Ar"])
def test_electron_fog_table_matches_live_computation(target):
    name = "Fog_e_Carew2023_%s" % target
    m0 = _first_nonzero_mass(name, "e")
    for m in (1.3 * m0, 0.0123, 0.0873, 0.731, 7.31):
        if m < m0:
            continue
        assert rf.reference_table(name, "e", m) == pytest.approx(rf.reference_per_sigma(name, "e", m), rel=1e-3), m


@pytest.mark.parametrize("target", ["Xe", "Si", "Ar"])
def test_electron_fog_header(target):
    name = "Fog_e_Carew2023_%s" % target
    with open(rf.reference_table_path(name)) as f:
        header = "".join(line for line in f if line.startswith("#"))
    assert "coarse reference" in header and "arXiv:2312.04303" in header and rf.REFERENCES[name].responses in header
