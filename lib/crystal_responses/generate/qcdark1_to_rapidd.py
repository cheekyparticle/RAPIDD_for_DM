"""Silicon crystal response W_1 of the QCDark1 option of RAPIDD (the responses of the DAMIC-M 2025 limit).

Usage:
    python qcdark1_to_rapidd.py <QCDark>/results/Si_final.hdf5 <out_dir>
    export RAPIDD_QCDARK1_DIR=<out_dir>

QCDark (github.com/asingal14/QCDark) has no licence, so its form factor is not shipped with RAPIDD: this script
converts a local copy of results/Si_final.hdf5 (commit efdb7d162670a0374ccd347d3fef84926643eee7, the QCDark1 Si
form factor of C. E. Dreyer, R. Essig, M. Fernandez-Serra, A. Singal, C. Zhen, arXiv:2306.14944) into the three
tables read by rapidd.read_crystal_responses(<out_dir>), and responses="QCDark1" of rapidd.difrate_electron finds
them through the environment variable RAPIDD_QCDARK1_DIR. Only h5py and numpy are needed.

The file holds |f_crystal(q, E)|^2 (results/f2, 1250 q x 500 E) at the bin centres q = (i + 1/2) dq, dq = 0.02
alpha m_e, and E = (j + 1/2) dE, dE = 0.1 eV. On the grid of the RAPIDD tables (q = 0.01 + 0.02 j alpha m_e,
j = 0 ... 1250; Delta E = 0.1 i eV, i = 0 ... 500) the script writes

    Si_W1.txt          W_1 = 8 Delta E alpha m_e^2 |f_crystal|^2 / q^3                 (unscreened)
    Si_W1_screened.txt W_1 / eps_MTF(q, Delta E)^2                                       (screened, density couplings)
    Si_W1_nolfe.txt    = Si_W1.txt                                                       (spin couplings)

(|f_crystal|^2 = q^3 W_1/(8 Delta E alpha m_e^2), arXiv:2105.02233 App. B), with |f_crystal|^2 interpolated
linearly in E (0 at E = 0; the last bin centre, 49.95 eV, repeated at 50 eV), the column q = 25.01 alpha m_e (beyond
QCDark1) set to 0, and eps_MTF the analytic modified Thomas-Fermi dielectric function of G. Cappellini, R. Del Sole,
L. Reining, F. Bechstedt, PRB 47, 9892 (1993) used by QCDark1 and DAMIC-M (eps_0 = 11.3, tau = 1.563,
omega_p = 16.6 eV, q_TF = 4.13 keV), as examples/damicm_dme_limit_rapidd.py.
"""
import os
import sys

import h5py
import numpy as np

ALPHA = 1. / 137.03599908      # QCDark constants
M_E_EV = 5.1099894e5
MTF_SI = {'eps0': 11.3, 'tau': 1.563, 'omegaP': 16.6, 'qTF': 4.13e3}
Q_AME = 0.01 + 0.02 * np.arange(1251)
E_EV = 0.1 * np.arange(501)
SOURCE = ("QCDark1 Si form factor (arXiv:2306.14944), github.com/asingal14/QCDark "
          "efdb7d162670a0374ccd347d3fef84926643eee7 results/Si_final.hdf5 (no licence: not shipped with RAPIDD)")


def eps_mtf(q, E, p=MTF_SI):
    '''modified Thomas-Fermi dielectric function (real), q and E in eV'''
    val = (1. / (p['eps0'] - 1.) + p['tau'] * (q / p['qTF'])**2 + q**4 / (4. * M_E_EV**2 * p['omegaP']**2)
           - (E / p['omegaP'])**2)
    return 1. + 1. / val


def convert(hdf5, out_dir):
    with h5py.File(hdf5, 'r') as f:
        res = f['results']
        dq, dE = float(res.attrs['dq']), float(res.attrs['dE'])
        f2 = np.asarray(res['f2'][...], dtype=float)           # (q, E)
    if not (np.isclose(dq, 0.02) and np.isclose(dE, 0.1) and f2.shape == (1250, 500)):
        raise ValueError("unexpected QCDark1 grid: dq = %g, dE = %g, shape %s" % (dq, dE, f2.shape))
    Ec = dE * (np.arange(f2.shape[1]) + 0.5)
    F = np.zeros((E_EV.size, Q_AME.size))                    # (Delta E, q) as the RAPIDD tables
    for j in range(f2.shape[0]):
        F[:, j] = np.interp(E_EV, np.concatenate([[0.], Ec]), np.concatenate([[0.], f2[j]]))
    q_ev = Q_AME * ALPHA * M_E_EV
    W = 8. * E_EV[:, None] * F / (ALPHA**2 * M_E_EV * Q_AME[None, :]**3)
    with np.errstate(divide='ignore'):
        Wscr = W / eps_mtf(q_ev[None, :], E_EV[:, None])**2
    os.makedirs(out_dir, exist_ok=True)
    grid = ("Rows: Delta E [eV] = 0 + 0.1 i, i = 0..500\n"
            "Columns: q [alpha m_e] = 0.01 + 0.02 j, j = 0..1250")
    for name, table, what in (("Si_W1.txt", W, "unscreened"), ("Si_W1_screened.txt", Wscr, "MTF screened"),
                              ("Si_W1_nolfe.txt", W, "unscreened, for the spin couplings")):
        np.savetxt(os.path.join(out_dir, name), table, fmt="%.6e", delimiter="\t", comments="// ",
                   header="W_1 (%s) of silicon from the %s\n%s" % (what, SOURCE, grid))
    return out_dir


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    print(convert(sys.argv[1], sys.argv[2]))
