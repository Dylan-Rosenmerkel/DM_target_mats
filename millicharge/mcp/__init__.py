"""mcp: halo millicharged particles (MCPs) for Skipper-CCD / CCDarkSens limits, computed from first principles.

  rates        dR/domega from the target's loss function Im[-1/eps(q,omega)] (energy loss of a slow charge Q e; screened)
  abundance    freeze-in relic abundance Omega_MCP(Q, m) (e+e-, mu+mu- annihilation and plasmon decay)
  attenuation  energy loss in the overburden (electronic + nuclear stopping), the large-Q ceiling
  ccdarksens   (m, Q) rate grids in the CCDarkSens contract, scan configs, and the C++ profile-likelihood limit
See millicharge/README.md for the physics and references.
"""
from .constants import *            # noqa: F401,F403
from .rates import ELFTable, load_response, dRdomega, total_rate, sigma_e_equivalent   # noqa: F401
from .abundance import omega_h2, Q_relic, abundance_fraction   # noqa: F401
