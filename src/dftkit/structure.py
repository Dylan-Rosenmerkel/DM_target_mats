"""Structure intake and sanity checks (TODO M5: CIF reader, spglib standardization, Zintl electron count)."""
import seekpath


def kpath(atoms):
    """Return seekpath path dict for an ASE Atoms object (standardized primitive)."""
    return seekpath.get_path((atoms.cell[:], atoms.get_scaled_positions(), atoms.get_atomic_numbers()),
                             with_time_reversal=True)


def radioactivity(formula: str):
    from dmtargets.radioactivity import specific_activity
    return specific_activity(formula)
