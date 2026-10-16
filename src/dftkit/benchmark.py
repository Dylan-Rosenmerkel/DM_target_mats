"""Calibration set: experimental gaps (eV, ~0 K) for method error statistics (Phase 1 / M2).
Structures: experimental lattices (cite in BENCH[...]['ref']); fill 'structure' builders before running.
"""
BENCH = {
    "Si": {"Eg": 1.17, "proto": "diamond", "a": 5.431},
    "Ge": {"Eg": 0.74, "proto": "diamond", "a": 5.658},
    "GaAs": {"Eg": 1.52, "proto": "zincblende", "a": 5.653},
    "CdTe": {"Eg": 1.60, "proto": "zincblende", "a": 6.481},
    "InSb": {"Eg": 0.24, "proto": "zincblende", "a": 6.479},
    "InAs": {"Eg": 0.42, "proto": "zincblende", "a": 6.058},
    "PbTe": {"Eg": 0.19, "proto": "rocksalt", "a": 6.462},
    "PbS": {"Eg": 0.29, "proto": "rocksalt", "a": 5.936},
    "SnTe": {"Eg": 0.20, "proto": "rocksalt", "a": 6.327, "note": "inverted at L"},
    "HgTe": {"Eg": -0.30, "proto": "zincblende", "a": 6.461, "note": "inverted semimetal"},
    # layered / topological / project-specific (structures to be added from literature CIFs):
    "Bi2Se3": {"Eg": 0.30}, "Cd3As2": {"Eg": 0.0}, "ZrTe5": {"Eg": 0.025}, "Mg3Sb2": {"Eg": 0.5},
    "SrCd2Sb2": {"Eg": 0.63}, "BaCd2As2": {"Eg": 0.4}, "Eu5In2Sb6": {"Eg": 0.06, "note": "4f: needs +U"},
    "black_P": {"Eg": 0.33},
}


def error_stats(results: dict, method: str):
    """results[material][method] = computed gap (eV) → mean signed/absolute error vs experiment."""
    import numpy as np
    d = [(results[m][method] - BENCH[m]["Eg"]) for m in results if method in results[m] and "Eg" in BENCH.get(m, {})]
    return dict(n=len(d), mse=float(np.mean(d)) if d else None, mae=float(np.mean(np.abs(d))) if d else None)
