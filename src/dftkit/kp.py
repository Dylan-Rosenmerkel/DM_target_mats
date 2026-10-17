"""k·p / inverted-band (BHZ) fitting and k·p-based dielectric response.
TODO(M3/M4): elf_from_kp(params, q, w): numerical interband Lindhard sum using BHZ eigenvectors on a fine k grid.
"""
from dmtargets.qe_tools import bhz_model, fit_bhz, parabola_mass  # noqa: F401
