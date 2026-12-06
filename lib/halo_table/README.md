# Halo tables

Velocity integrals eta_i(v_min) of the DM velocity distribution in the lab frame, read with `rapidd.read_halo` and
written with `rapidd.calc_halo` (first line: number of rows and highest power i; then v_min [km/s] and the integrals).
The C reader does not accept comment lines, so the inputs of each table are listed here.

| File | Inputs |
|---|---|
| `halo_table_SHM.dat` | default table (`rapidd.halo_path`): SHM with the conventions of arXiv:2105.00599, v0 = 238, v_esc = 544 km/s, annual-average lab-frame speed (Earth velocity of March 9, Eq. 12) |
| `halo_table_SHM_beta.dat` | SHM with the smooth cutoff of the `SHM_beta` profile, beta = 1 (the MadDM default `halo_beta`): `calc_halo(path, 'SHM_beta', beta=1.)`, other inputs as `halo_table_SHM.dat`; beta = 0 gives the SHM table |
| `halo_table_Lisanti.dat` | `Lisanti` profile with k = 1.5: `calc_halo(path, 'Lisanti')`, other inputs as `halo_table_SHM.dat` |
| `halo_table_SHM_1912.08204.dat` | SHM of arXiv:1912.08204: `rapidd.write_paper_halo(path)` (v0 = 220, v_esc = 544, v_E = 244 km/s) |
| `halo_table_SHM_PICO60.dat` | SHM of the PICO-60 limit (arXiv:1902.04031, Sec. VI): `calc_halo(path, 'SHM', vesc=544, v0=220, ve=232)`, sharp cutoff |
| `halo_table_SHM_OHare2021.dat` | SHM of the xenon neutrino fog (see below) |

## halo_table_SHM_OHare2021.dat

The halo of the neutrino fog of C. A. J. O'Hare, PRL 127, 251802 (2021), arXiv:2109.03116, as used by its code
NeutrinoFog (github.com/cajohare/NeutrinoFog, MIT licence; src/runNuFloor_SI.py, runNuFloor_SDn.py,
runNuFloor_SDp.py). The fog rates call `WIMPFuncs.MeanInverseSpeed_SHM` with its default arguments, a truncated
Maxwellian with a sharp cutoff and

    sig_v = 167 km/s (v0 = sqrt(2) sig_v = 236.17 km/s), v_esc = 533 km/s, v_lab = 245.6 km/s (constant, no Earth
    orbital velocity), rho = 0.3 GeV/cm^3,

which are not the parameters of the `Params.SHM` object of the same code (v_LSR = 220, sig_v = 156, v_esc = 544
km/s, v_pec = (11.1, 12.2, 7.3) km/s; v_lab = 245.6 km/s is |v_LSR + v_pec| with v_LSR = 233 km/s). Generated with

    rapidd.calc_halo(path, 'SHM', vesc=533., v0=167. * sqrt(2.), ve=245.6)
