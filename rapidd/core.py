import ctypes

import numpy as np
import os
import platform


# Determine the platform and set the library name accordingly
if platform.system() == 'Linux':
    lib_name = 'libRAPIDD.so'
elif platform.system() == 'Darwin':  # Darwin is macOS
    lib_name = 'libRAPIDD.dylib'
elif platform.system() == 'Windows':
    lib_name = 'RAPIDD.dll'
else:
    raise OSError("Unsupported operating system")

#### Call the shared library #######
base_dir = os.path.dirname(os.path.realpath(__file__))

# Construct the absolute path to the shared library
lib_path = os.path.join(base_dir, '..', 'lib', 'build', lib_name)

_crapidd = ctypes.CDLL(lib_path)


# same values as lib/source/phys_consts.h
G_F = 1.1663788e-5 # Fermi constant [GeV^-2] (PDG 2024)
amu = 0.93149410372 # [GeV] (CODATA 2022)
vev = 1/np.sqrt(np.sqrt(2)*G_F) # Higgs vev [GeV], 246.2196
mneutron = 0.93956542194 # [GeV] (CODATA 2022)
mproton = 0.93827208943 # [GeV] (CODATA 2022)
# nucleon mass of the NREFT operators (q/m_N) and of the matching of set_any_N_EFT_coeff: (m_p + m_n)/2
mnucleon = 0.938918755685 # [GeV]

########################################################################################
# Halo related functions
########################################################################################
_define_and_write_halo = _crapidd.define_and_write_halo
_define_and_write_halo.argtypes = [ctypes.c_char_p, ctypes.c_char_p] + [ctypes.c_double] * 5 \
                                  + [ctypes.c_int] + [ctypes.c_double] * 5
_define_and_write_halo.restype = ctypes.c_void_p
_lab_frame_speed_annual_avg = _crapidd.lab_frame_speed_annual_avg  
_lab_frame_speed_annual_avg.argtypes = [ctypes.c_double, ctypes.c_double * 3]  
_lab_frame_speed_annual_avg.restype = ctypes.c_double  
_dbl_p = ctypes.POINTER(ctypes.c_double)
_define_and_write_halo_time = _crapidd.define_and_write_halo_time
_define_and_write_halo_time.argtypes = [
    ctypes.c_char_p, ctypes.c_double, ctypes.c_double, ctypes.c_double,    # profile, vesc, v0, beta
    ctypes.c_double, ctypes.c_double * 3, ctypes.c_double,                 # v0_lsr, v_pec, v_earth_avg
    ctypes.c_double, ctypes.c_int, _dbl_p, ctypes.c_int,                   # k, i, times, n_times
    ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,  # w, vb, cosb, sigb, vcut
    ctypes.c_int,                                                          # verbose
]
_define_and_write_halo_time.restype = None
_define_and_write_halo_time_path = _crapidd.define_and_write_halo_time_path
_define_and_write_halo_time_path.argtypes = [ctypes.c_char_p] + _define_and_write_halo_time.argtypes
_define_and_write_halo_time_path.restype = None

VALID_PROFILES = ("SHM", "SHM_numeric", "SHM_beta", "SHM_wLMC", "Lisanti")

_lab_frame_speed = _crapidd.lab_frame_speed
_lab_frame_speed.argtypes = [ctypes.c_double, ctypes.c_double * 3, ctypes.c_double, ctypes.c_double]
_lab_frame_speed.restype = ctypes.c_double

# Length of the year used for the annual modulation [days] (RAPIDD_YEAR_DAYS of lib/source/halo.h):
# omega = 2 pi / YEAR_DAYS in the Earth velocity and Delta t = YEAR_DAYS / day_bins
YEAR_DAYS = 365.24

# halo parameters of the default table halo_path (calc_halo defaults)
default_halo_vesc = 544.
default_halo_v0 = 238.
default_halo_v_pec = (11.1, 12.2, 7.3)
# modulus of the Earth velocity [km/s] (Table 1 of arXiv:2105.00599): used only by the
# time-dependent (modulation) tables, not by the annual-average table halo_path
default_halo_v_earth = 29.8

@np.vectorize
def lab_frame_speed(t, v0_lsr=238., v_pec=(11.1, 12.2, 7.3), v_earth=29.8):
    '''Lab-frame speed [km/s] at t days since March 22, 2018 (Eqs. 10-11 of arXiv:2105.00599),
    as used by the modulation tables of calc_halo (v_earth: modulus of the Earth velocity)'''
    return _lab_frame_speed(v0_lsr, (ctypes.c_double * 3)(*v_pec), v_earth, t)

def lab_frame_speed_annual_avg(v0_lsr=238., v_pec=(11.1, 12.2, 7.3)):
    '''Lab-frame speed [km/s] of the annual-average table (Earth velocity vector of March 9,
    Eq. 12 of arXiv:2105.00599, independent of v_earth)'''
    return _lab_frame_speed_annual_avg(v0_lsr, (ctypes.c_double * 3)(*v_pec))

def calc_halo(table_path, profile="SHM", vesc=544, v0=238., beta=0.,
               v0_lsr=238., v_pec=(11.1, 12.2, 7.3), k_lisanti=1.5, i=2,
               times=None, v_earth=default_halo_v_earth, w=0.006, vb=570., cosb=-0.71, sigb=100., vcut=200.,
               table_dir=None, ve=None, verbose=False):
    """
    Compute the dark matter halo velocity-integral table(s) and write them to disk
    (calls define_and_write_halo if times is None, define_and_write_halo_time(_path)
    otherwise).

    Two Earth velocities are used (arXiv:2105.00599):
      - annual-average table (times is None): the lab-frame speed is |v_LSR + v_pec + v_E|
        with the fixed Earth velocity vector of Eq. 12, v_E = (29.2, -0.1, 5.9) km/s
        (March 9). It does not depend on v_earth.
      - modulation tables (times given): v_E(t) of Eq. 11, with modulus v_earth and a
        direction that changes during the year (omega = 2 pi / YEAR_DAYS).

    Parameters
    ----------
    table_path : str
        Destination path of the annual-average table (ignored if times is not None).
    profile : {"SHM", "SHM_numeric", "SHM_beta", "SHM_wLMC", "Lisanti"}
        Halo velocity-distribution model.
    vesc : float
        Galactic escape velocity [km/s].
    v0 : float
        Velocity-dispersion parameter of the halo distribution [km/s].
    beta : float
        Smooth-cutoff parameter, used only by profile="SHM_beta".
    v0_lsr : float
        Local Standard of Rest circular speed around the Galactic center
        [km/s]. Used only to build the Sun/Earth velocity relative to the
        halo rest frame. It does not affect the shape of the velocity distribution.
    v_pec : tuple of 3 floats
        Solar peculiar velocity (v_r, v_phi, v_theta) relative to the LSR
        [km/s], used together with v0_lsr to compute the Sun's velocity ve.
    k_lisanti : float
        Shape parameter of the "Lisanti" generalized (Tsallis-like) profile.
        Ignored for "SHM"/"SHM_beta". Must be > 0. Typical range,
        following arXiv:1802.03174, is [0.5, 3.5].
    i : int
        i - 1 is the highest power of v included in the tabulated halo integrals:
        eta_i(vmin) = int_{vmin}^infty v^{i-1} f(vec{v}) d^3v.
        i=2 includes all the integrals for the usual differential-rate calculation.
    times : array of floats or None
        If None, write a single annual-average (static) table in table_path. Otherwise
        write one table per time, halo_table_<j>.dat for times[j] (days since March 22,
        2018, not necessarily integers; see modulation.modulation_times).
    v_earth : float
        Modulus of the Earth velocity around the Sun [km/s] (vEarth_mod of the MadDM card).
        Used only when times is not None.
    w : float
        Weight fraction (w:[0,1], eg. 0.6%->w=0.006). Only used for SHM_wLMC.
    vb : float
        Bulk velocity of the LMC component. Only used for SHM_wLMC.
    cosb : float
        Cosine of the angle between v_b and v_lab. Only used for SHM_wLMC.
    sigb : float
        Sigma_b parameter of the LMC component. Only used for SHM_wLMC.
    vcut : float
        Max velocity distance from vb. Only used for SHM_wLMC.
    table_dir : str or None
        Only used when times is not None: directory where the tables halo_table_<j>.dat
        are written. If None, they are written in halo_table/ relative to the current
        working directory.
    ve : float or None
        Only used when times is None: speed of the Earth in the galactic rest frame [km/s].
        If None (default), it is the annual average computed from v0_lsr and v_pec.
    verbose : bool
        Only used when times is not None: print the progress of the loop over the times.
    """
    if profile not in VALID_PROFILES:
        raise ValueError(f"Profile must be one of {VALID_PROFILES}")

    if profile == "Lisanti" and k_lisanti <= 0:
        raise ValueError(
            "For profile='Lisanti', k must be > 0. Typical range: k in [0.5, 3.5]."
        )

    v_pec_c = (ctypes.c_double * 3)(*v_pec)
    if times is None:
        if ve is None:
            ve = _lab_frame_speed_annual_avg(v0_lsr, v_pec_c)
        _define_and_write_halo(
            table_path.encode(), profile.encode(),
            vesc, v0, beta, ve, k_lisanti, i, w,
            vb, cosb, sigb, vcut
        )
        return
    times = np.ascontiguousarray(np.atleast_1d(times), dtype=np.float64)
    args = (profile.encode(), vesc, v0, beta, v0_lsr, v_pec_c, v_earth, k_lisanti, i,
            times.ctypes.data_as(_dbl_p), len(times), w, vb, cosb, sigb, vcut, int(bool(verbose)))
    if table_dir is None:
        _define_and_write_halo_time(*args)
    else:
        os.makedirs(table_dir, exist_ok=True)
        _define_and_write_halo_time_path(os.path.abspath(table_dir).encode(), *args)

_read_halo = _crapidd.read_halo
_read_halo.argtypes = [ctypes.c_char_p]
_read_halo.restype = ctypes.c_void_p 
halo_path = os.path.join(base_dir, '../lib/halo_table/halo_table_SHM.dat')

_LOADED_HALO = [None]


def read_halo(path = halo_path):
    _read_halo(path.encode())
    _LOADED_HALO[0] = path
    return


def loaded_halo():
    '''Path of the halo table loaded with read_halo (None if no table was loaded from Python)'''
    return _LOADED_HALO[0]

# MadDM card entries of the halo velocity distribution -> calc_halo arguments (with the calc_halo defaults,
# except beta = 1, the smooth cutoff, as the MadDM default of halo_beta). The same entries define the
# Galactic distribution of the MadDM annihilation rates (indirect/halo_model.py).
CARD_HALO_PARAMETERS = (('halo_beta', 'beta', 1.), ('halo_lisanti_k', 'k_lisanti', 1.5),
                        ('halo_lmc_fraction', 'w', 0.006), ('halo_lmc_vb', 'vb', 570.),
                        ('halo_lmc_sigb', 'sigb', 100.), ('halo_lmc_vcut', 'vcut', 200.),
                        ('halo_lmc_cosb', 'cosb', -0.71))


def _card_get(card, key, default):
    try:
        return card[key]
    except KeyError:
        return default


def halo_profile_from_card(card):
    '''Name of the halo velocity profile of the card (halo_velocity_profile, case insensitive; SHM if missing)'''
    raw = str(_card_get(card, 'halo_velocity_profile', 'SHM')).strip()
    names = {p.casefold(): p for p in VALID_PROFILES}
    if raw.casefold() not in names:
        raise ValueError("halo_velocity_profile must be one of %s" % (VALID_PROFILES,))
    return names[raw.casefold()]


def halo_kwargs_from_card(card):
    '''calc_halo arguments of the MadDM card: halo_velocity_profile, vescape, vmp (as v0 and as the LSR
    speed), (vSun_r, vSun_phi, vSun_theta) and the parameters of the profile (CARD_HALO_PARAMETERS;
    only those used by the selected profile are returned)'''
    profile = halo_profile_from_card(card)
    kwargs = dict(profile=profile, vesc=float(card['vescape']), v0=float(card['vmp']), v0_lsr=float(card['vmp']),
                  v_pec=(float(card['vSun_r']), float(card['vSun_phi']), float(card['vSun_theta'])))
    used = {'SHM_beta': ('beta',), 'Lisanti': ('k_lisanti',), 'SHM_wLMC': ('w', 'vb', 'sigb', 'vcut', 'cosb')}
    for key, arg, default in CARD_HALO_PARAMETERS:
        if arg in used.get(profile, ()):
            kwargs[arg] = float(_card_get(card, key, default))
    return kwargs


# annual-average tables already written by halo_path_from_card: path -> calc_halo arguments
_written_halo_tables = {}


def halo_path_from_card(card, table_dir):
    """
    Annual-average halo table for the halo velocity distribution of the MadDM card
    (halo_velocity_profile and its parameters, see halo_kwargs_from_card).

    Returns halo_path for the SHM with the default vescape, vmp and (vSun_r, vSun_phi, vSun_theta),
    otherwise computes the table in table_dir/<profile>.dat (e.g. SHM.dat, Lisanti.dat) and returns its
    path. A table is not recomputed if it was already written for the same parameters in this session.
    vmp is used both as v0 and as the LSR speed.

    vEarth_mod is not used: the annual-average table uses the fixed Earth velocity vector
    of March 9 of arXiv:2105.00599 (Eq. 12), so it is never recomputed when only vEarth_mod
    changes. vEarth_mod enters only the modulation tables (modulation.modulation_halo_from_card),
    through the time-dependent Earth velocity of Eq. 11.
    """
    kwargs = halo_kwargs_from_card(card)
    card_pars = (kwargs['vesc'], kwargs['v0']) + kwargs['v_pec']
    if kwargs['profile'] == 'SHM' and np.allclose(card_pars, (default_halo_vesc, default_halo_v0) + default_halo_v_pec,
                                                  rtol=1e-9, atol=0.):
        return halo_path
    path = os.path.join(table_dir, '%s.dat' % kwargs['profile'])
    if _written_halo_tables.get(path) != kwargs or not os.path.isfile(path):
        calc_halo(path, **kwargs)
        _written_halo_tables[path] = kwargs
    return path

_nucleus_mass = _crapidd.nucleus_mass
_nucleus_mass.argtypes = [ctypes.c_int, ctypes.c_int]
_nucleus_mass.restype = ctypes.c_double

def nucleus_mass(A, Z):
    '''Mass [GeV] of the nucleus (A, Z) used by the rates: AME2020 atomic mass minus the Z electron
    masses (A u for the isotopes that are not tabulated)'''
    return _nucleus_mass(int(A), int(Z))

########################################################################################
# Functions used to set coefficient
########################################################################################
_set_any_coeffs = _crapidd.set_any_coeffs
_set_any_coeffs.argtypes = [ctypes.c_double, ctypes.c_int]

def set_any_coeffs(C, i):
    return _set_any_coeffs(C, i)

_set_any_Ncoeff = _crapidd.set_any_Ncoeff
_set_any_Ncoeff.argtypes= [ ctypes.c_double, ctypes.c_int, ctypes.c_char_p]
_set_any_Ncoeff.restype = ctypes.c_void_p

_Cp = _crapidd.Cp
_Cp.argtypes = [ctypes.c_int]
_Cp.restype = ctypes.c_double

_Cn = _crapidd.Cn
_Cn.argtypes = [ctypes.c_int]
_Cn.restype = ctypes.c_double

_set_any_Ncoeff_q = _crapidd.set_any_Ncoeff_q
_set_any_Ncoeff_q.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_char_p]
_set_any_Ncoeff_q.restype = None

_Ncoeff_part = _crapidd.Ncoeff_part
_Ncoeff_part.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_int]
_Ncoeff_part.restype = ctypes.c_double

Q_POWERS = (-2, 0, 2)

_set_any_Ecoeff = _crapidd.set_any_Ecoeff
_set_any_Ecoeff.argtypes = [ctypes.c_double, ctypes.c_int]
_set_any_Ecoeff.restype = None

_Ce = _crapidd.Ce
_Ce.argtypes = [ctypes.c_int]
_Ce.restype = ctypes.c_double

_set_any_Ecoeff_LR = _crapidd.set_any_Ecoeff_LR
_set_any_Ecoeff_LR.argtypes = [ctypes.c_double, ctypes.c_int]
_set_any_Ecoeff_LR.restype = None

_Ce_LR = _crapidd.Ce_LR
_Ce_LR.argtypes = [ctypes.c_int]
_Ce_LR.restype = ctypes.c_double

def set_any_Ncoeff(coeff, op, nuc, q_power=0):
    '''
    Set one term of the coefficient for a given operator and nucleon.

    Each coefficient is c(q) = c_{-2} / q^2 + c_0 + c_2 q^2, with q in GeV. The rate evaluates
    c(q) with the momentum transfer q = sqrt(2 m_T E_R) of each isotope of the target.

    Parameters
    ----------
    coeff : float or complex
        The value of c_{q_power}. Both its real and imaginary parts are set (a float sets the
        imaginary part to zero). Complex coefficients arise e.g. in the inelastic matching of
        arXiv:1409.0536; the rate depends on them through Re[c_i c_j^*].
    op : int
        The operator index (1-15), 2 excluded.
    nuc : str
        The nucleon type ('p' for proton, 'n' for neutron).
    q_power : int
        The power of q multiplying coeff: -2, 0 (default, q independent coefficient) or 2.
    '''
    if q_power not in Q_POWERS:
        raise ValueError(f"q_power must be one of {Q_POWERS}")
    coeff = complex(coeff)
    _set_any_Ncoeff_q(coeff.real, coeff.imag, q_power, op, nuc.encode())
    return

ELECTRON_OPERATORS = (1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15)
ELECTRON_INTERACTIONS = ("contact", "long-range")

def set_any_Ecoeff(coeff, op, interaction="contact"):
    '''
    Set the DM-electron NREFT coefficient of an operator of arXiv:1912.08204.

    The amplitude is M = sum_i (c_i^s + (q_ref/q)^2 c_i^l) <O_i>, with q_ref = alpha m_e
    and dimensionless c_i (e.g. c_1 = 4 m_chi m_e a_SI for a contact SI coupling a_SI
    [GeV^-2]). Note that the limits on c_i^l depend on the choice of q_ref.

    Parameters
    ----------
    coeff : float
        The dimensionless coefficient c_i^s (contact) or c_i^l (long-range).
    op : int
        The operator index: 1, 3-15 (O_2, O_16 and O_17-O_20 do not enter the DM responses
        of arXiv:1912.08204 and are ignored by the rate).
    interaction : {"contact", "long-range"}
        Contact (c_i^s) or long-range (c_i^l) coefficient.
    '''
    if interaction == "contact":
        _set_any_Ecoeff(coeff, op)
    elif interaction == "long-range":
        _set_any_Ecoeff_LR(coeff, op)
    else:
        raise ValueError(f"interaction must be one of {ELECTRON_INTERACTIONS}")
    return

def reset_coefficients() :
    '''Set to zero all the DM-nucleon and DM-electron (contact and long-range) coefficients'''
    for i in range(16):
        for q_power in Q_POWERS:
            set_any_Ncoeff(0, i, "p", q_power)
            set_any_Ncoeff(0, i, "n", q_power)
        set_any_Ecoeff(0, i)
        set_any_Ecoeff(0, i, interaction="long-range")
    return

def _Ncoeff_val(op, nuc, q_power):
    re = _Ncoeff_part(op, nuc.encode(), 0, q_power)
    im = _Ncoeff_part(op, nuc.encode(), 1, q_power)
    return complex(re, im) if im != 0. else re

def Cp_val(op, q_power=0):
    '''Term c_{q_power} of the DM-proton coefficient of op (see set_any_Ncoeff):
    a float, or a complex if its imaginary part is not zero'''
    return _Ncoeff_val(op, "p", q_power)

def Cn_val(op, q_power=0):
    '''Term c_{q_power} of the DM-neutron coefficient of op (see set_any_Ncoeff):
    a float, or a complex if its imaginary part is not zero'''
    return _Ncoeff_val(op, "n", q_power)

def Ce_val(op):
    '''Contact DM-electron coefficient c_op^s'''
    return _Ce(op)

def Ce_LR_val(op):
    '''Long-range DM-electron coefficient c_op^l'''
    return _Ce_LR(op)

def isofromneuc(cp, cn):
    ''' Simply takes coeffs from p n basis to 0 1 basis '''
    return (cp+cn)/2, (cp-cn)/2

def set_any_N_EFT_coeff(lagr_num, m_chi, m_M, nucleon, c=1.0, delta=0.0):
    """\
    Set the NREFT coefficients generated by the relativistic Lagrangian lagr_num of Table 1 of
    https://arxiv.org/abs/1308.6288. The q dependent coefficients are set as terms
    c_2 q^2 or c_{-2} / q^2 (see set_any_Ncoeff), so the rate evaluates them at the q of each
    isotope and one call is valid at all the recoil energies.

    For inelastic DM (delta != 0) the Lagrangians 7, 13, 16, 18 and 19 also generate the
    delta dependent, imaginary coefficients of Table I of https://arxiv.org/abs/1409.0536
    (the NR operators are then those of 1409.0536, written with v_inel^perp, orthogonal to q):
        7:  c10 = i (m_N delta / q^2) c7
        13: c11 = i (m_N delta / q^2) c8
        16: c6  = -i (m_N delta / q^2) c13
        18: c9  = -i 4 c m_N delta / m_M^2
        19: c6  = -i (m_N delta / q^2) c14,  c4 = i (delta / m_N) c14
    These terms are set also for delta = 0 (to zero). Lagrangians that set the same term of the
    same operator overwrite each other: call reset_coefficients before setting a new model.

    lagr_num: int, the number of the Lagrangian (1-20)
    m_chi: float, DM mass in GeV. Required for j in {3,4,5,6,7,8,9,12}
    m_M: float, mediator mass in GeV
    nucleon: str, the type of nucleon ('p' for proton, 'n' for neutron)
    c: float, coupling to the nucleon (default is 1)
    delta: float, DM mass splitting m_chi2 - m_chi1 in keV (default 0, elastic), as in difrate_dER
    """
    if not isinstance(nucleon, str) or nucleon.lower() not in ('p', 'n'):
        raise ValueError(f"Invalid nucleon type: {nucleon}. Choose 'p' for proton or 'n' for neutron.")
    nucleon = nucleon.lower()
    # The same m_N as in the operators, for protons and neutrons: several factors of m_N of Table 1 only
    # compensate the q/m_N of the operators (e.g. in the Lagrangian 12 the Phi'' response cancels between
    # O12 and O15 only if c15 has the m_N of O15)
    m_N = mnucleon
    delta_GeV = delta * 1e-6

    def set_c(coeff, op, q_power=0):
        set_any_Ncoeff(coeff, op, nucleon, q_power)

    # set the coefficients based on the Lagrangian number (c = user-defined coupling)
    if lagr_num == 1:
        set_c(c, 1)
    elif lagr_num == 2:
        set_c(c, 10)
    elif lagr_num == 3:
        set_c(-c * m_N / m_chi, 11)
    elif lagr_num == 4:
        set_c(-c * m_N / m_chi, 6)
    elif lagr_num == 5:
        set_c(c * 4 * m_chi * m_N / m_M**2, 1)
    elif lagr_num == 6:
        set_c(-c * (m_chi / m_N) / m_M**2, 1, q_power=2)
        set_c(c * 4 * m_chi * m_N / m_M**2, 3)
    elif lagr_num == 7:
        c7 = -c * 4 * m_chi / m_M
        set_c(c7, 7)
        set_c(1j * m_N * delta_GeV * c7, 10, q_power=-2)
    elif lagr_num == 8:
        set_c(c * 4 * m_chi * m_N / m_M**2, 10)
    elif lagr_num == 9:
        set_c(c * (m_N / m_chi) / m_M**2, 1, q_power=2)
        set_c(-c * 4 * (m_N / m_M)**2, 5)
    elif lagr_num == 10:
        set_c(c * 4 / m_M**2, 4, q_power=2)
        set_c(-c * 4 * (m_N / m_M)**2, 6)
    elif lagr_num == 11:
        set_c(-c * 4 * m_N / m_M, 9)
    elif lagr_num == 12:
        set_c(c * (m_N / m_chi) / m_M**2, 10, q_power=2)
        set_c(c * 4 / m_M**2, 12, q_power=2)
        set_c(c * 4 * (m_N / m_M)**2, 15)
    elif lagr_num == 13:
        c8 = c * 4 * m_N / m_M
        set_c(c8, 8)
        set_c(1j * m_N * delta_GeV * c8, 11, q_power=-2)
    elif lagr_num == 14:
        set_c(c * 4 * m_N / m_M, 9)
    elif lagr_num == 15:
        set_c(-c * 4, 4)
    elif lagr_num == 16:
        c13 = c * 4 * m_N / m_M
        set_c(c13, 13)
        set_c(-1j * m_N * delta_GeV * c13, 6, q_power=-2)
    elif lagr_num == 17:
        set_c(-c * 4 * (m_N / m_M)**2, 11)
    elif lagr_num == 18:
        set_c(c / m_M**2, 11, q_power=2)
        set_c(c * 4 * (m_N / m_M)**2, 15)
        set_c(-1j * c * 4 * m_N * delta_GeV / m_M**2, 9)
    elif lagr_num == 19:
        c14 = c * 4 * m_N / m_M
        set_c(c14, 14)
        # c4 O4 + c6 O6 = i (delta/m_N) c14 [S_chi.S_N - (S_chi.q^)(S_N.q^)]: transverse spins only
        set_c(-1j * m_N * delta_GeV * c14, 6, q_power=-2)
        set_c(1j * delta_GeV / m_N * c14, 4)
    elif lagr_num == 20:
        set_c(-c * 4 * (m_N / m_M)**2, 6)
    else:
        raise ValueError(f"Lagrangian number {lagr_num} not recognized (must be 1-20).")


########################################################################################
# Differential rate functions
########################################################################################
_difrate_dER_python = _crapidd.difrate_dER_python
_difrate_dER_python.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_double]
_difrate_dER_python.restype = ctypes.c_double

_nuclear_model_supports_target = _crapidd.nuclear_model_supports_target
_nuclear_model_supports_target.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
_nuclear_model_supports_target.restype = ctypes.c_int

# Nuclear models of the DM-nucleus responses (files lib/nuclear_responses/<model>.txt; the basis, p-n or isospin,
# is declared in the table nuclear_tables of effFormFact.c):
#   McElvain2022 (default): DMFormFactor v6 with the one-body density matrices of the Elastic repository
#     (arXiv:2208.07945): targets C, O, F, Na, Al, Si, Ar, Ca, Ge, I, Cs, Xe
#   Fitz2012: fits of arXiv:1203.3542: targets F, Na, Ar, Ca, Ge, I, Xe (its 16O and 28Si do not cover O and Si)
#   Anand2013: DMFormFactor v6 (arXiv:1308.6288) with its default one-body density matrices: targets F, Na, Si,
#     Ge, I, Xe
#   Khaleq2023: fits of arXiv:2311.15764 (SN100PN interaction): target Xe
# check_nuclear_model(target, basis) checks that a model covers all the isotopes of a target.
VALID_NUCLEAR_MODELS = ("McElvain2022", "Fitz2012", "Anand2013", "Khaleq2023")
DEFAULT_NUCLEAR_MODEL = "McElvain2022"
_supported_targets = {}

# DM-nucleus targets of difrate_dER (table nuclear_targets of lib/source/phys_consts.c):
# {target: ((Z, A, abundance), ...)}, abundances = mole fractions (CIAAW)
_crapidd.n_nuclear_targets.argtypes = []
_crapidd.n_nuclear_targets.restype = ctypes.c_int
_crapidd.nuclear_target_name.argtypes = [ctypes.c_int]
_crapidd.nuclear_target_name.restype = ctypes.c_char_p
_crapidd.nuclear_target_isotope.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
                                            ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double)]
_crapidd.nuclear_target_isotope.restype = ctypes.c_int


def _read_nuclear_targets():
    targets = {}
    for i in range(_crapidd.n_nuclear_targets()):
        A, Z, f = ctypes.c_int(), ctypes.c_int(), ctypes.c_double()
        isotopes = []
        k = 0
        while _crapidd.nuclear_target_isotope(i, k, ctypes.byref(A), ctypes.byref(Z), ctypes.byref(f)):
            isotopes.append((Z.value, A.value, f.value))
            k += 1
        targets[_crapidd.nuclear_target_name(i).decode()] = tuple(isotopes)
    return targets


NUCLEAR_TARGET_ISOTOPES = _read_nuclear_targets()

nuclear_resp_dir = os.path.join(base_dir, '..', 'lib', 'nuclear_responses')

_read_nuclear_responses = _crapidd.read_nuclear_responses
_read_nuclear_responses.argtypes = [ctypes.c_char_p]
_read_nuclear_responses.restype = ctypes.c_int

def read_nuclear_responses(path=nuclear_resp_dir):
    '''
    Read the fit coefficients of the nuclear responses of all the nuclear models from
    path/<model>.txt (format in lib/nuclear_responses/README.md). Called when rapidd is
    imported: call it again only to use other tables. On an error the previous tables are kept.

    Parameters
    ----------
    path : str
        Directory containing <model>.txt for each model of VALID_NUCLEAR_MODELS (Fitz2012.txt,
        Anand2013.txt, McElvain2022.txt, Khaleq2023.txt).
    '''
    err = _read_nuclear_responses(path.encode())
    if err != 0:
        raise IOError("Could not read the nuclear responses in %s (error %i)" % (path, err))
    _supported_targets.clear()
    return

read_nuclear_responses()

def check_nuclear_model(target, basis):
    '''Raise a ValueError if target is not a DM-nucleus target (NUCLEAR_TARGET_ISOTOPES), if basis is not a valid
    nuclear model (VALID_NUCLEAR_MODELS) or if its form factors are not tabulated for all the isotopes of
    target (difrate_dER would silently return 0)'''
    if target not in NUCLEAR_TARGET_ISOTOPES:
        raise ValueError(f"Unknown DM-nucleus target {target}: choose from {tuple(NUCLEAR_TARGET_ISOTOPES)}")
    if basis not in VALID_NUCLEAR_MODELS:
        raise ValueError(f"Unknown nuclear model {basis}: the nuclear model must be one of {VALID_NUCLEAR_MODELS}")
    if (target, basis) not in _supported_targets:
        _supported_targets[(target, basis)] = bool(_nuclear_model_supports_target(basis.encode(), target.encode()))
    if not _supported_targets[(target, basis)]:
        raise ValueError(f"The nuclear model {basis} has no form factors for (all the isotopes of) the target {target}")

@np.vectorize
def difrate_dER(rhoDM, mDM, ER, model="None", target="Xe", basis=DEFAULT_NUCLEAR_MODEL, delta=0.0):
    check_nuclear_model(target, basis)
    return _difrate_dER_python(rhoDM, mDM, np.log10(ER), model.encode(), target.encode(), basis.encode(), delta)

########################################################################################
# DM-electron scattering
########################################################################################
GRIDSIZE_K = 100
GRIDSIZE_Q = 200
N_SHELL_XE = 11
XE_SHELLS = ("1s", "2p", "2s", "3d", "3p", "3s", "4d", "4p", "4s", "5p", "5s")
_crapidd.shell_binding_energy.argtypes = [ctypes.c_int]
_crapidd.shell_binding_energy.restype = ctypes.c_double
# binding energies [GeV] of the Xenon shells (same order as XE_SHELLS), from the C library
XE_BINDING_ENERGIES = tuple(_crapidd.shell_binding_energy(s) for s in range(N_SHELL_XE))
_crapidd.shell_deexcitation_energy.argtypes = [ctypes.c_int]
_crapidd.shell_deexcitation_energy.restype = ctypes.c_double
# energies [GeV] of the de-excitation photons of the Xenon shells (4d, 4p, 4s; 0 for the others),
# from which the secondary quanta of Table II of arXiv:1703.00910 come (same order as XE_SHELLS)
XE_DEEXCITATION_ENERGIES = tuple(_crapidd.shell_deexcitation_energy(s) for s in range(N_SHELL_XE))

# Targets of the DM-electron rate (index of the C library): Xenon (default, 11 shells, XENON10 and
# XENON1T responses) and Argon (all the 5 occupied shells, rates only)
ELECTRON_TARGETS = ("Xe", "Ar")
_crapidd.n_shell_target.argtypes = [ctypes.c_int]
_crapidd.n_shell_target.restype = ctypes.c_int
_crapidd.shell_binding_energy_target.argtypes = [ctypes.c_int, ctypes.c_int]
_crapidd.shell_binding_energy_target.restype = ctypes.c_double
_crapidd.shell_name_target.argtypes = [ctypes.c_int, ctypes.c_int]
_crapidd.shell_name_target.restype = ctypes.c_char_p
_crapidd.electron_target_mass_au.argtypes = [ctypes.c_int]
_crapidd.electron_target_mass_au.restype = ctypes.c_double
N_SHELL_AR = _crapidd.n_shell_target(1)
AR_SHELLS = tuple(_crapidd.shell_name_target(1, s).decode() for s in range(N_SHELL_AR))   # ("1s", "2p", "2s", "3p", "3s")
# binding energies [GeV] of the Argon shells (same order as AR_SHELLS): Roothaan-Hartree-Fock orbital
# energies of the DarkART data files, from the C library
AR_BINDING_ENERGIES = tuple(_crapidd.shell_binding_energy_target(1, s) for s in range(N_SHELL_AR))
ELECTRON_TARGET_SHELLS = {"Xe": XE_SHELLS, "Ar": AR_SHELLS}
ELECTRON_TARGET_BINDING_ENERGIES = {"Xe": XE_BINDING_ENERGIES, "Ar": AR_BINDING_ENERGIES}
# mean atomic mass [u] of the targets in the DM-electron rate (rate per kg of target)
ELECTRON_TARGET_MASS_AU = {t: _crapidd.electron_target_mass_au(i) for i, t in enumerate(ELECTRON_TARGETS)}


def electron_target_index(target):
    '''Index of the DM-electron target ("Xe" or "Ar") in the C library'''
    if target not in ELECTRON_TARGETS:
        raise ValueError(f"Unknown DM-electron target {target}: choose from {ELECTRON_TARGETS}")
    return ELECTRON_TARGETS.index(target)

_crapidd.set_er_energy_convention.argtypes = [ctypes.c_int]
_crapidd.set_er_energy_convention.restype = None
_crapidd.er_energy_convention_value.argtypes = []
_crapidd.er_energy_convention_value.restype = ctypes.c_int
ER_ENERGY_CONVENTIONS = {"electron": 0, "deposited": 1}

def set_er_energy_convention(convention="electron"):
    '''
    Energy given to the electronic recoil response of XENON1T (S2-only data release).

    Parameters
    ----------
    convention : {"electron", "deposited"}
        "electron" (default): E_e + energy of the de-excitation photon of the shell
        (XE_DEEXCITATION_ENERGIES: 4d, 4p, 4s; 0 for the other shells), i.e. primary electron and
        de-excitation photon without de-excitation electrons, the conservative signal of XENON1T
        (arXiv:1907.11485) and of the XENONnT DM-electron limits (arXiv:2601.11296, black curves).
        "deposited": E_e + E_b, the total deposited energy (more signal near threshold).
    '''
    if convention not in ER_ENERGY_CONVENTIONS:
        raise ValueError(f"convention must be one of {list(ER_ENERGY_CONVENTIONS)}")
    _crapidd.set_er_energy_convention(ER_ENERGY_CONVENTIONS[convention])

def er_energy_convention():
    '''Energy convention of the XENON1T electronic recoil response ("electron" or "deposited")'''
    v = _crapidd.er_energy_convention_value()
    return {i: k for k, i in ER_ENERGY_CONVENTIONS.items()}[v]
S2_MAX_XENON10 = 203
N_ELECTR_MAX_XENON10 = 90
N_BINS_XENON10 = 7
S2_BIN_MAX_XENON1T = 63
N_ATOMIC_RESP = 4
M_ELECTRON = 0.51099895000e-3 # electron mass [GeV] (CODATA 2018)

atomic_resp_dir = os.path.join(base_dir, '..', 'lib', 'atomic_responses')
experiments_dir = os.path.join(base_dir, '..', 'lib', 'experiments')

_read_atomic_responses = _crapidd.read_atomic_responses
_read_atomic_responses.argtypes = [ctypes.c_char_p, ctypes.c_int]
_read_atomic_responses.restype = ctypes.c_int
_read_atomic_responses_target = _crapidd.read_atomic_responses_target
_read_atomic_responses_target.argtypes = [ctypes.c_char_p, ctypes.c_int, ctypes.c_int]
_read_atomic_responses_target.restype = ctypes.c_int

def read_atomic_responses(path=atomic_resp_dir, response_index=None, target="Xe"):
    '''
    Read the atomic responses W_j(k', q) of arXiv:1912.08204 of the target from
    path/atomic_response_<j>/<target>_<shell>.txt (Xenon: 11 shells, Argon: 5 shells).

    Parameters
    ----------
    path : str
        Directory containing atomic_response_1 ... atomic_response_4.
    response_index : int, iterable of int or None
        Response(s) j to read (1-4). None reads all the four responses (W_1 is the only
        one needed by O_1, O_4 and the other operators that do not depend on v_el^perp).
    target : {"Xe", "Ar"}
        Target (the tables of Xenon and Argon are kept separately).
    '''
    t = electron_target_index(target)
    if response_index is None:
        indices = range(1, N_ATOMIC_RESP + 1)
    elif np.ndim(response_index) == 0:
        indices = [int(response_index)]
    else:
        indices = [int(j) for j in response_index]
    for j in indices:
        resp_dir = os.path.join(path, 'atomic_response_%i' % j)
        err = _read_atomic_responses_target(resp_dir.encode(), j, t)
        if err != 0:
            raise IOError("Could not read the atomic responses in %s (error %i)" % (resp_dir, err))
        _LOADED_ATOMIC[(target, j)] = resp_dir
    return


_LOADED_ATOMIC = {}


def loaded_atomic_responses(target, j):
    '''Directory of the atomic response W_j of the target read with read_atomic_responses (None if not read)'''
    return _LOADED_ATOMIC.get((target, int(j)))

_dm_response_electron = _crapidd.dm_response_electron
_int_p = ctypes.POINTER(ctypes.c_int)
_dm_response_electron.argtypes = [ctypes.c_int] + [ctypes.c_double] * 6 + [_dbl_p]
_dm_response_electron.restype = ctypes.c_double

def dm_response_electron(mchi, jchi, resp=1, q=0.0, dE=0.0, m_e=M_ELECTRON, return_v2=False, delta=0.0):
    '''
    DM response R_resp of arXiv:1912.08204 built from the electron coefficients Ce
    (contact) and Ce_LR (long-range), times the legacy MadDM normalisation
    gev_to_pb*pb_to_cm2 [GeV^-2 -> cm^2].

    Parameters
    ----------
    mchi : float
        DM mass [GeV].
    jchi : float
        DM spin (0 or 1/2).
    resp : int
        Response index (1-4).
    q : float
        Exchanged momentum [GeV]. Must be > 0 if a long-range coefficient is set.
    dE : float
        Deposited energy E_B + E_e [GeV] (enters through v_el^perp at k = 0).
    m_e : float
        Electron mass [GeV].
    return_v2 : bool
        If True, also return the coefficient of v^2 (v in units of c), not zero only for R_1.
    delta : float
        DM mass splitting m_chi2 - m_chi1 [keV] (0: elastic, > 0: endothermic, < 0: exothermic), as in
        difrate_dER. It enters only through energy conservation, dE -> dE + delta in v_el^perp (the
        operators and the couplings keep the elastic form, see difrate_electron).

    Returns
    -------
    float or (float, float)
        The v independent part of R_resp (and the coefficient of v^2 if return_v2).
        With q = dE = 0 and only c_1, c_4 contact, R_1 = c_1^2 + jchi(jchi+1)/4 c_4^2 as in MadDM.
    '''
    R_v2 = ctypes.c_double(0.0)
    R = _dm_response_electron(resp, q, dE, mchi, jchi, m_e, delta, ctypes.byref(R_v2))
    if return_v2:
        return R, R_v2.value
    return R

_difrate_electron_dEr_all = _crapidd.difrate_electron_dEr_all
_difrate_electron_dEr_all.argtypes = [ctypes.c_double] * 5 + [_dbl_p] * 3
_difrate_electron_dEr_all.restype = ctypes.c_int

_set_electron_w2_sign = _crapidd.set_electron_w2_sign
_set_electron_w2_sign.argtypes = [ctypes.c_int]
_set_electron_w2_sign.restype = None
_electron_w2_sign_value = _crapidd.electron_w2_sign_value
_electron_w2_sign_value.argtypes = []
_electron_w2_sign_value.restype = ctypes.c_int

W2_CONVENTIONS = {"Liang": -1, "Catena": 1}

def set_w2_sign(convention="Liang"):
    '''
    Sign of the tabulated atomic response W_2 in the DM-electron rate.

    Parameters
    ----------
    convention : {"Liang", "Catena"} or {-1, +1}
        "Liang" (-1, default): sign of the vector atomic form factor corrected in
        arXiv:2405.04855. "Catena" (+1): W_2 as in arXiv:1912.08204 (to reproduce its
        figures). Only the operators O_7, O_8, O_12, O_13, O_14 (R_2 != 0) are affected.
    '''
    sign = W2_CONVENTIONS.get(convention, convention)
    if sign not in (1, -1):
        raise ValueError(f"convention must be one of {list(W2_CONVENTIONS)} or +1/-1")
    _set_electron_w2_sign(int(sign))

def w2_sign():
    '''Sign of W_2 currently used in the DM-electron rate (-1: Liang, +1: Catena)'''
    return _electron_w2_sign_value()

_difrate_electron_dEr_resp = _crapidd.difrate_electron_dEr_resp
_difrate_electron_dEr_resp.argtypes = [ctypes.c_double] * 5 + [ctypes.c_int] + [_dbl_p] * 3
_difrate_electron_dEr_resp.restype = ctypes.c_int
_difrate_electron_dEr_resp_target = _crapidd.difrate_electron_dEr_resp_target
_difrate_electron_dEr_resp_target.argtypes = [ctypes.c_int] + [ctypes.c_double] * 5 + [ctypes.c_int] + [_dbl_p] * 3
_difrate_electron_dEr_resp_target.restype = ctypes.c_int

_electron_rate_errors = {1: "a needed atomic response W_j of the target has not been read (read_atomic_responses)",
                         2: "the halo table has no halo(vmin, 2) column, needed by the operators "
                            "depending on v_el^perp (write it with i >= 2)",
                         3: "wrong resp_mask", 4: "unknown target"}

def difrate_electron_dEr_all(rhoDM, mDM, jchi, m_e, resp_mask=15, target="Xe", delta=0.0):
    '''Returns k [GeV] (GRIDSIZE_K+1), E [GeV] (GRIDSIZE_K+1) and the per-shell
    dR/dE [events/kg/day/GeV] (n_shell x GRIDSIZE_K) for DM-electron scattering in the target
    ("Xe": 11 shells in the order of XE_SHELLS, "Ar": 5 shells in the order of AR_SHELLS).
    resp_mask selects the terms R_j W_j (bit j-1 set: included; 15: all). delta: DM mass
    splitting m_chi2 - m_chi1 [keV] (0: elastic, < 0: exothermic), see difrate_electron.'''
    t = electron_target_index(target)
    n_shell = len(ELECTRON_TARGET_SHELLS[target])
    k = np.zeros(GRIDSIZE_K + 1)
    E = np.zeros(GRIDSIZE_K + 1)
    rate = np.zeros(n_shell * GRIDSIZE_K)
    if target != "Xe":
        err = _difrate_electron_dEr_resp_target(t, rhoDM, mDM, jchi, m_e, delta, int(resp_mask), k.ctypes.data_as(_dbl_p),
                                                E.ctypes.data_as(_dbl_p), rate.ctypes.data_as(_dbl_p))
    elif resp_mask == 15:
        err = _difrate_electron_dEr_all(rhoDM, mDM, jchi, m_e, delta, k.ctypes.data_as(_dbl_p),
                                        E.ctypes.data_as(_dbl_p), rate.ctypes.data_as(_dbl_p))
    else:
        err = _difrate_electron_dEr_resp(rhoDM, mDM, jchi, m_e, delta, int(resp_mask), k.ctypes.data_as(_dbl_p),
                                         E.ctypes.data_as(_dbl_p), rate.ctypes.data_as(_dbl_p))
    if err != 0:
        raise RuntimeError("difrate_electron_dEr_all failed (error %i): %s"
                           % (err, _electron_rate_errors.get(err, "unknown error")))
    return k, E, rate.reshape(n_shell, GRIDSIZE_K)

########################################################################################
# DM-electron scattering in crystals (silicon): crystal response W_1 from the QCDark2 dielectric function
########################################################################################
CRYSTAL_TARGETS = ("Si",)
CRYSTAL_NQ = 1251
CRYSTAL_NE = 501
CRYSTAL_Q_AME = (0.01, 0.02)   # q grid of the tables: q = 0.01 + 0.02 j [alpha m_e], j < CRYSTAL_NQ
CRYSTAL_DE_EV = 0.1            # Delta E grid of the tables: Delta E = 0.1 i [eV], i < CRYSTAL_NE
CRYSTAL_Q_EDGE_AME = 22.51     # rate_qedge of difrate_electron_crystal: q > 22.51 alpha m_e (last 10% of the grid)
# couplings supported by the crystal rate (W_1 only): density (screened) and spin (not screened) couplings
CRYSTAL_DENSITY_OPERATORS = (1, 11)
CRYSTAL_SPIN_OPERATORS = (4, 6, 9, 10)
CRYSTAL_OPERATORS = (1, 4, 6, 9, 10, 11)
crystal_resp_dir = os.path.join(base_dir, '..', 'lib', 'crystal_responses')

_crapidd.crystal_cell_mass_au.argtypes = [ctypes.c_int]
_crapidd.crystal_cell_mass_au.restype = ctypes.c_double
# unit cell mass [u] of the crystal targets (rate per kg of target)
CRYSTAL_CELL_MASS_AU = {t: _crapidd.crystal_cell_mass_au(i) for i, t in enumerate(CRYSTAL_TARGETS)}
_crapidd.read_crystal_responses.argtypes = [ctypes.c_char_p, ctypes.c_int]
_crapidd.read_crystal_responses.restype = ctypes.c_int
_crapidd.crystal_responses_loaded.argtypes = [ctypes.c_int]
_crapidd.crystal_responses_loaded.restype = ctypes.c_int
_crapidd.crystal_unsupported_coeffs.argtypes = [_int_p]
_crapidd.crystal_unsupported_coeffs.restype = ctypes.c_int
_crapidd.difrate_electron_crystal.argtypes = [ctypes.c_int] + [ctypes.c_double] * 5 + [ctypes.c_int] * 2 + [_dbl_p] * 3
_crapidd.difrate_electron_crystal.restype = ctypes.c_int

_crystal_rate_errors = {1: "the crystal responses have not been read (read_crystal_responses)", 3: "wrong parts",
                        4: "unknown target",
                        5: "a coupling needing the crystal responses W_2 ... W_5 is set (only c_1, c_4, c_6, c_9, "
                           "c_10, c_11 are supported)"}


def crystal_target_index(target):
    '''Index of the crystal DM-electron target ("Si") in the C library'''
    if target not in CRYSTAL_TARGETS:
        raise ValueError(f"Unknown crystal target {target}: choose from {CRYSTAL_TARGETS}")
    return CRYSTAL_TARGETS.index(target)


def read_crystal_responses(path=crystal_resp_dir, target="Si"):
    '''
    Read the crystal response W_1(q, Delta E) of the target, unscreened (<target>_W1.txt, Im eps), RPA screened
    (<target>_W1_screened.txt, Im[-1/eps]) and without local field effects (<target>_W1_nolfe.txt, Im eps_noLFE,
    used for the spin couplings), from path (default lib/crystal_responses, see its README).
    '''
    err = _crapidd.read_crystal_responses(path.encode(), crystal_target_index(target))
    if err != 0:
        raise IOError("Could not read the crystal responses of %s in %s (error %i)" % (target, path, err))
    _LOADED_CRYSTAL[target] = path


_LOADED_CRYSTAL = {}


def loaded_crystal_responses(target="Si"):
    '''Directory of the crystal responses of the target read with read_crystal_responses (None if not read)'''
    return _LOADED_CRYSTAL.get(target)


def crystal_responses_loaded(target="Si"):
    return bool(_crapidd.crystal_responses_loaded(crystal_target_index(target)))


def crystal_unsupported_coeffs():
    '''Operators set (contact or long-range) that the crystal rate does not support (O_3, O_5, O_7, O_8, O_12-O_15)'''
    ops = np.zeros(8, dtype=np.int32)
    n = _crapidd.crystal_unsupported_coeffs(ops.ctypes.data_as(_int_p))
    return tuple(int(o) for o in ops[:n])


def difrate_electron_crystal(rhoDM, mDM, jchi, m_e, screening=True, parts=3, target="Si", delta=0.0):
    '''
    Delta E [GeV] (CRYSTAL_NE), dR/dDelta E [events/kg/day/GeV] and its part from q > CRYSTAL_Q_EDGE_AME of the
    crystal target. screening: RPA screening of the density couplings c_1, c_11. parts: 1 density couplings,
    2 spin couplings (c_4, c_6, c_9, c_10: never screened, independent-particle response without local field
    effects as in arXiv:2402.06817), 3 both. delta: DM mass splitting m_chi2 - m_chi1 [keV] (0: elastic,
    < 0: exothermic), see difrate_electron.
    '''
    t = crystal_target_index(target)
    E = np.zeros(CRYSTAL_NE)
    rate = np.zeros(CRYSTAL_NE)
    edge = np.zeros(CRYSTAL_NE)
    err = _crapidd.difrate_electron_crystal(t, rhoDM, mDM, jchi, m_e, delta, int(bool(screening)), int(parts),
                                            E.ctypes.data_as(_dbl_p), rate.ctypes.data_as(_dbl_p),
                                            edge.ctypes.data_as(_dbl_p))
    if err != 0:
        raise RuntimeError("difrate_electron_crystal failed (error %i): %s"
                           % (err, _crystal_rate_errors.get(err, "unknown error")))
    return E, rate, edge

_xenon10_bins = _crapidd.xenon10_bins
_xenon10_bins.argtypes = [_int_p]
_xenon10_bins.restype = ctypes.c_int

def xenon10_bins():
    bins = np.zeros(N_BINS_XENON10 + 1, dtype=np.int32)
    _xenon10_bins(bins.ctypes.data_as(_int_p))
    return bins

_difrate_dne_Xenon10 = _crapidd.difrate_dne_Xenon10
_difrate_dne_Xenon10.argtypes = [_dbl_p, _dbl_p, _dbl_p, _dbl_p, _dbl_p]
_difrate_dne_Xenon10.restype = ctypes.c_int

def difrate_dne_Xenon10(E, rate_shell):
    '''Rate in Xenon versus the number of electrons n_e = 1 ... N_ELECTR_MAX_XENON10, as in the XENON10
    analysis (arXiv:1703.00910) before the S2 response, given the grids E and the per-shell dR/dE
    from difrate_electron_dEr_all. Returns a dict with ne, dRdne [events/kg/day] summed over the
    shells and dRdne_shell [N_SHELL_XE, N_ELECTR_MAX_XENON10].'''
    E = np.ascontiguousarray(E, dtype=np.float64)
    rate_shell = np.ascontiguousarray(rate_shell, dtype=np.float64).ravel()
    ne = np.zeros(N_ELECTR_MAX_XENON10)
    dRdne = np.zeros(N_ELECTR_MAX_XENON10)
    shell = np.zeros(N_SHELL_XE * N_ELECTR_MAX_XENON10)
    n = _difrate_dne_Xenon10(E.ctypes.data_as(_dbl_p), rate_shell.ctypes.data_as(_dbl_p), ne.ctypes.data_as(_dbl_p),
                             dRdne.ctypes.data_as(_dbl_p), shell.ctypes.data_as(_dbl_p))
    if n < 0:
        raise RuntimeError("difrate_dne_Xenon10 failed")
    return {'ne': ne.astype(int), 'dRdne': dRdne, 'dRdne_shell': shell.reshape(N_SHELL_XE, N_ELECTR_MAX_XENON10)}

_difrate_dS2 = _crapidd.difrate_dS2
_difrate_dS2.argtypes = [ctypes.c_char_p, _dbl_p, _dbl_p, ctypes.c_double, ctypes.c_char_p,
                         _dbl_p, _dbl_p, _dbl_p, _dbl_p, _dbl_p, _int_p]
_difrate_dS2.restype = ctypes.c_int

def difrate_dS2(experiment, E, rate_shell, mDM, exp_dir=experiments_dir):
    '''Detector response in S2 for experiment "Xenon10" or "Xenon1T", given the grids E and
    the per-shell dR/dE from difrate_electron_dEr_all. Returns a dict with S2, dRdS2, signal,
    n_obs (and dRdS2_shell for Xenon10, n_bkg for Xenon1T).'''
    E = np.ascontiguousarray(E, dtype=np.float64)
    rate_shell = np.ascontiguousarray(rate_shell, dtype=np.float64).ravel()
    if experiment == "Xenon10":
        nS2, nsig = S2_MAX_XENON10, N_BINS_XENON10
        shell = np.zeros(N_SHELL_XE * nS2)
        shell_p = shell.ctypes.data_as(_dbl_p)
    elif experiment == "Xenon1T":
        nS2, nsig = S2_BIN_MAX_XENON1T, 1
        shell, shell_p = None, None
    else:
        raise ValueError("experiment must be Xenon10 or Xenon1T")
    S2 = np.zeros(nS2)
    dRdS2 = np.zeros(nS2)
    signal = np.zeros(nsig)
    n_bkg = np.zeros(1)
    n_obs = np.zeros(nsig, dtype=np.int32)
    n = _difrate_dS2(experiment.encode(), E.ctypes.data_as(_dbl_p), rate_shell.ctypes.data_as(_dbl_p),
                     mDM, exp_dir.encode(), S2.ctypes.data_as(_dbl_p), dRdS2.ctypes.data_as(_dbl_p),
                     shell_p, signal.ctypes.data_as(_dbl_p), n_bkg.ctypes.data_as(_dbl_p),
                     n_obs.ctypes.data_as(_int_p))
    if n < 0:
        raise RuntimeError("difrate_dS2 failed for %s" % experiment)
    res = {'S2': S2, 'dRdS2': dRdS2, 'signal': signal, 'n_obs': n_obs}
    if experiment == "Xenon10":
        res['dRdS2_shell'] = shell.reshape(N_SHELL_XE, nS2)
    else:
        res['signal'] = signal[0]
        res['n_obs'] = int(n_obs[0])
        res['n_bkg'] = n_bkg[0]
    return res
