"""Method presets (accuracy–cost ladder) and convergence policy."""
from dataclasses import dataclass, field


@dataclass
class Method:
    name: str
    input_dft: str | None = None      # QE input_dft override (None = from pseudopotential, PBE)
    soc: bool = True
    hybrid: bool = False
    needs_libxc: bool = False
    rel_cost: float = 1.0             # relative to PBE, used by the decision tree
    extra: dict = field(default_factory=dict)


LADDER = {
    "pbe": Method("pbe", soc=False, rel_cost=1),
    "pbe_soc": Method("pbe_soc", rel_cost=4),
    "mbj_soc": Method("mbj_soc", input_dft="XC-000I-000I-000I-000I-208L-231L", needs_libxc=True, rel_cost=6),  # TB09 x + LDA? verify ids
    "r2scan_soc": Method("r2scan_soc", input_dft="r2scan", needs_libxc=True, rel_cost=10),
    "hse_soc": Method("hse_soc", input_dft="hse", hybrid=True, rel_cost=80, extra={"nqx": 2, "ace": True}),
}


@dataclass
class ConvergencePolicy:
    ecut_from_hints: str = "high"     # PseudoDojo hint level
    k_spacing_invA: float = 0.15      # target spacing for SCF grids
    k_spacing_small_gap: float = 0.08 # used when PBE gap < 0.1 eV
    force_tol: float = 1e-3           # Ry/bohr (relax); stricter only if needed
    nbnd_empty: int = 8               # empty bands for gap runs
