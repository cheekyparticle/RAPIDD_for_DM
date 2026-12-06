"""Xenon atomic response W_1 of the Essig2017 option of RAPIDD, from the ionization form factors of wimprates.

Usage (from this directory):
    python -I essig2017_to_rapidd.py <wimprates v0.5.0>/wimprates/data/dme/dme_ionization_ff.pkl [--out-dir ..]

Reads the squared ionization form factors |f_ion^{nl}(k', q)|^2 of R. Essig, T. Volansky, T.-T. Yu, PRD 96, 043017
(2017), arXiv:1703.00910 (tables of T.-T. Yu, ddldm.physics.sunysb.edu, 2018-11-05), as converted by wimprates v0.5.0
(github.com/JelleAalbers/wimprates, tag v0.5.0, commit 7aa10e3d001f1c3962a5827b2b445e57c1eabc64, MIT licence): for
each shell, ffsquared on a regular grid of lnk = ln(k'/(alpha m_e)) and lnq = ln(q/(alpha m_e)). The pickle holds
only numpy arrays and is read with an unpickler that refuses any other object.

Writes <out-dir>/atomic_response_1/Xe_<shell>.txt on the grid of the RAPIDD atomic responses (100 k' in [0.1, 100]
keV and 200 q in [1, 1000] keV, log steps; 3 comment lines), with

    W_1(k', q) = |f_ion(k', q)|^2,

the identification of arXiv:1912.08204 (W_1 is the ionization form factor of arXiv:1703.00910). As in wimprates,
log10 |f_ion|^2 is interpolated linearly in (lnk, lnq) and the form factor is 0 outside the tabulated range (k' from
0.34 to 21 - 41 keV, q from 1.4 to 204 keV). The tables have the shells 3p, 3d, 4s, 4p, 4d, 5s, 5p; the shells
1s, 2s, 2p, 3s are written as zero.
"""
import argparse
import os
import pickle

import numpy as np

ALPHA = 7.2973525643e-3
M_E_KEV = 510.99895
AME_KEV = ALPHA * M_E_KEV
K_KEV = np.geomspace(0.1, 100., 100)
Q_KEV = np.geomspace(1., 1000., 200)
XE_SHELLS = ('1s', '2p', '2s', '3d', '3p', '3s', '4d', '4p', '4s', '5p', '5s')
SOURCE = ("|f_ion|^2 of Essig, Volansky, Yu, arXiv:1703.00910 (T.-T. Yu tables 2018-11-05) from wimprates v0.5.0 "
          "(github.com/JelleAalbers/wimprates 7aa10e3, MIT licence, Copyright (c) 2018 Jelle Aalbers)")


class _ArraysOnly(pickle.Unpickler):
    ALLOWED = {('numpy', 'dtype'), ('numpy', 'ndarray'), ('numpy.core.multiarray', '_reconstruct'),
               ('numpy._core.multiarray', '_reconstruct')}

    def find_class(self, module, name):
        if (module, name) not in self.ALLOWED:
            raise pickle.UnpicklingError("refused %s.%s" % (module, name))
        import importlib
        for mod in (module, module.replace('numpy.core', 'numpy._core')):
            try:
                return getattr(importlib.import_module(mod), name)
            except (ImportError, AttributeError):
                pass
        raise pickle.UnpicklingError("cannot load %s.%s" % (module, name))


def read_form_factors(path):
    with open(path, 'rb') as f:
        return _ArraysOnly(f).load()


def w1_table(sd):
    """|f_ion|^2 on the RAPIDD (k', q) grid: bilinear interpolation of log10 |f|^2 in (lnk, lnq), 0 outside"""
    from scipy.interpolate import RegularGridInterpolator
    itp = RegularGridInterpolator((sd['lnks'], sd['lnqs']), np.log10(sd['ffsquared']), bounds_error=False,
                                  fill_value=-np.inf)
    lnk, lnq = np.meshgrid(np.log(K_KEV / AME_KEV), np.log(Q_KEV / AME_KEV), indexing='ij')
    return 10.**itp(np.column_stack([lnk.ravel(), lnq.ravel()])).reshape(lnk.shape)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pkl')
    ap.add_argument('--out-dir', default=os.path.join(here, '..'))
    a = ap.parse_args()
    data = read_form_factors(a.pkl)
    out = os.path.join(a.out_dir, 'atomic_response_1')
    os.makedirs(out, exist_ok=True)
    for shell in XE_SHELLS:
        W = w1_table(data[shell]) if shell in data else np.zeros((K_KEV.size, Q_KEV.size))
        header = ("Table of W_1(k',q) for Xe_%s, Essig2017: %s%s\n"
                  "Rows correspond to values of k' [keV] in [0.1,100] (log steps)\n"
                  "Columns correspond to values of q [keV] in [1,1000] (log steps)"
                  % (shell, SOURCE, "" if shell in data else " (shell not tabulated: zero)"))
        np.savetxt(os.path.join(out, 'Xe_%s.txt' % shell), W, fmt='%.6e', delimiter='\t', header=header,
                   comments='// ')
        print(shell, 'max %.4g' % W.max())


if __name__ == '__main__':
    main()
