"""Gap finding: whole-BZ (Wannier-interpolated grid) + local refinement; direct/indirect + k-locations.

TODO(M3): implement find_gap(eig_fn, nocc, cell) using a coarse uniform grid of eig_fn(k) then scipy minimize
of CB(k) and -VB(k) from the best seeds; return dict(indirect, direct, k_vbm, k_cbm, k_direct, inverted?).
For now re-export the simple path/grid version from dmtargets.qe_tools.
"""
from dmtargets.qe_tools import gap_info  # noqa: F401
