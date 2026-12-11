# XENONnT limits

Two columns per file: DM mass [GeV] and the 90% CL upper limit on the cross section [cm^2], rho_DM = 0.3 GeV/cm^3.
All the curves are the published (power-constrained) limits, extracted from the vector paths of the figures of the
papers: linear mass axis and logarithmic cross-section axis calibrated on the major tick marks (residual < 3e-5 dex).

| File | Limit | Source |
|---|---|---|
| `XENONnT_2025_SI.dat` | SI DM-nucleon, 3 - 12 GeV | XENONnT (2025), Fig. 3(A), solid black curve |
| `XENONnT_2025_SDn.dat` | SD DM-neutron, 3 - 12 GeV | XENONnT (2025), Fig. 3(C), solid black curve |
| `XENONnT_2026_SI.dat` | SI DM-nucleon, 3 - 8 GeV | XENONnT (2026), Fig. 4(a), solid black curve |
| `XENONnT_2026_SDn.dat` | SD DM-neutron, 3 - 8 GeV | XENONnT (2026), Fig. 4(c), solid black curve |
| `XENONnT_2026_DMe_SI.dat` | DM-electron sigma_e, heavy mediator (F_DM = 1) | XENONnT (2026), Fig. 4(d), black curves |
| `XENONnT_2026_DMe_SI_RAPIDD_FF.dat` | `XENONnT_2026_DMe_SI.dat` rescaled to the RAPIDD atomic responses | written by `examples/xenonnt_dme_limit_rapidd_ff.py` (see its header) |

The DM-nucleon limits are defined only at the tabulated masses (integer masses, the vertices of the plotted paths):
the two analyses have no sensitivity above them, and no extrapolation in mass is applied.

## Sources

- **XENONnT (2025)**: XENON Collaboration, *First Search for Light Dark Matter in the Neutrino Fog with XENONnT*,
  arXiv:2409.17868, Phys. Rev. Lett. 134, 111802 (2025); exposure 3.51 t yr (SR0 + SR1). Data release:
  github.com/XENONnT/light_wimp_data_release (commit a09cd8f), Zenodo doi:10.5281/zenodo.14522706. The release
  asks to cite the paper and the Zenodo record.
- **XENONnT (2026)**: XENON Collaboration, *Light Dark Matter Search with 7.8 Tonne-Year of Ionization-Only Data in
  XENONnT*, arXiv:2601.11296, Phys. Rev. Lett. 137, 051003 (2026); exposure 7.83 t yr (SR0 + SR1 + SR2, S2-only).
  Data release: github.com/XENONnT/s2_only_data_release (commit dd00e04), Zenodo doi:10.5281/zenodo.19687011. The
  release asks to cite the paper.

Neither release carries a licence file; the tables here are the published figures, cited as above.
The limit files of the two data releases (`limits/*.csv`) are not used: the XENONnT (2025) SD-neutron file has the
power-constrained and unconstrained columns swapped above 8 GeV, and the XENONnT (2026) SD-neutron file is a factor
2.43 below Fig. 4(c) at all masses.
