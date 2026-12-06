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
    mass_range: tuple = (0.5, 1e6)


FOG_XE_WINDOW = (1e-4, 200.)     # keV: E_th, E_max of the runNuFloor_*.py scripts of NeutrinoFog


def _flat_counts(spectrum, window, points=3000):
    E = np.geomspace(window[0], window[1], points)
    return np.trapezoid(spectrum(E), E)


def _nucleon_window(name):
    from . import chiral_eft as ce
    return {"LZ_NR_2024.dat": ce.lz_counts, "step at 3.29 keV": ce.pico60_counts,
            "flat [1e-4, 200] keV": lambda f: _flat_counts(f, FOG_XE_WINDOW)}[name]


WINDOWS = {
    "LZ_NR_2024.dat": "LZ 2024 NR efficiency lib/efficiency_tables/LZ_NR_2024.dat (chiral_eft.lz_counts)",
    "step at 3.29 keV": "PICO-60 step efficiency, 1 above the 3.29 keV Seitz threshold up to 500 keV "
                        "(chiral_eft.pico60_counts)",
    "flat [1e-4, 200] keV": "efficiency 1 for 1e-4 < E_R < 200 keV (E_th, E_max of the runNuFloor_*.py scripts of "
                            "NeutrinoFog)",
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
    "Fog_Xe_OHare2021": Reference(
        name="Fog_Xe_OHare2021", target="Xe", limits=("SI", "SD_n", "SD_p"),
        signal={"SI": "Helm", "SD_n": "HMS2020", "SD_p": "HMS2020"},
        responses="as LZ2024: Helm form factor (SI), HMS2020 central structure factors with the two-body currents "
                  "(SD), all the xenon isotopes",
        halo=_OHARE2021_HALO, window="flat [1e-4, 200] keV",
        notes="coarse reference: LZ form factors, not O'Hare's Gaussian SD form factor (nor the single isotope 131Xe "
              "of the SI fog); halo of NeutrinoFog WIMPFuncs.MeanInverseSpeed_SHM (sig_v = 167, v_esc = 533, "
              "v_lab = 245.6 km/s, lib/halo_table/README.md)",
        source="arXiv:2109.03116 (github.com/cajohare/NeutrinoFog)", mass_range=(0.01, 1e6)),
}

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
    """Expected signal per unit exposure [events/kg/day]: spectrum(E [keV]) [events/kg/day/keV] integrated with the
    efficiency or window of the reference"""
    ref = REFERENCES[resolve(reference)]
    return float(_nucleon_window(ref.window)(spectrum))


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
    read_halo(ref.halo)
    try:
        spectrum = reference_spectrum(name, limit, mDM, _SIGMA_NORM, JCHI_REF, RHO_REF)
        return window_counts(name, spectrum) / _SIGMA_NORM
    finally:
        read_halo(previous if previous is not None else halo_path)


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


def default_masses(reference, points=300):
    """Log grid of DM masses [GeV] over the mass range of the reference, with a dense grid above the first nonzero
    mass of each limit (where N_ref/sigma is steep)"""
    ref = REFERENCES[resolve(reference)]
    lo, hi = ref.mass_range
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


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        print("usage: python -m rapidd.references <reference|all> ...  (references: %s)" % ", ".join(REFERENCES))
        return 1
    names = list(REFERENCES) if argv == ["all"] else argv
    for name in names:
        print("%s -> %s" % (name, write_reference_table(name)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
