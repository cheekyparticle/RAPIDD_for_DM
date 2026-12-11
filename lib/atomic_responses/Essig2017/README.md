# Xenon ionization form factors of Essig et al. (responses="Essig2017")

`atomic_response_1/Xe_<shell>.txt`: the squared ionization form factors $|f_\text{ion}^{nl}(k', q)|^2$ of
R. Essig, T. Volansky, T.-T. Yu, PRD 96, 043017 (2017), arXiv:1703.00910 (the method of R. Essig, J. Mardon,
T. Volansky, arXiv:1108.5383, and R. Essig et al., arXiv:1206.2644), as the atomic response $W_1$ of RAPIDD
($W_1 = |f_\text{ion}|^2$, arXiv:1912.08204), in the layout of `../atomic_response_1` (3 comment lines `//`, 100 rows
of k' in [0.1, 100] keV times 200 columns of q in [1, 1000] keV, log steps). They are the responses of the XENONnT
S2-only DM-electron limit (arXiv:2601.11296), computed with wimprates.

## Source and licence

- Tables of T.-T. Yu (ddldm.physics.sunysb.edu/ddlDM, 2018-11-05), as converted by wimprates
  (github.com/JelleAalbers/wimprates), tag v0.5.0, commit 7aa10e3d001f1c3962a5827b2b445e57c1eabc64,
  file `wimprates/data/dme/dme_ionization_ff.pkl` (308193 bytes; see `wimprates/data/dme/REFERENCE`).
- wimprates is distributed under the MIT licence, Copyright (c) 2018 Jelle Aalbers: the licence text is in
  `LICENSE_wimprates`. No separate licence is stated for the tables of T.-T. Yu.

## Conversion

`generate/essig2017_to_rapidd.py` (reads the pickle with an unpickler that accepts only numpy arrays):
$\log_{10}|f_\text{ion}|^2$ interpolated linearly in $(\ln k', \ln q)$ and 0 outside the tabulated range, as wimprates
(`dme_ionization_ff`). The tables have the shells 3p, 3d, 4s, 4p, 4d, 5s, 5p; 1s, 2s, 2p, 3s are zero. Only $W_1$:
the couplings that need $W_2 \dots W_4$ raise `ValueError` with this option.

## Check

With the RAPIDD binding energies (those of arXiv:1703.00910, Table II, for 4s ... 5p) and the default halo, the
heavy-mediator signal in the XENONnT window ($E_e$ plus the de-excitation photon in [0.04, 0.7] keV, 5 outer shells,
log-log interpolation of the spectra) agrees with the wimprates formula (`rate_dme`, integrated directly with the same
eta) within 0.5% at 0.1 and 0.5 GeV. The ratio S_RAPIDD/S_wimprates of
`lib/experiments/XENONnT/XENONnT_2026_DMe_SI_RAPIDD_FF.dat` (column 3) underestimates S_wimprates by 1.6 - 2.3% (linear
interpolation of its 80-point wimprates spectra), hence the 3% tolerance of `tests/test_dme_references.py`.
