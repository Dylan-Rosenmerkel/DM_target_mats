"""Output-name suffix for the opt-in completeness factors (doc sec. 8k/8l): '_paw' if DMT_IIPAW (all-electron / pseudo pair-density
factor, ii_paw_ratio.py), '_qp' if DMT_IIQP (G0W0 / PBE band-energy factor, ii_band_exact_qp.py). '' when neither is set, so every
default output name is unchanged."""
import os


def opt_suffix():
    on = lambda k: os.environ.get(k, '0') not in ('0', '')
    return ('_paw' if on('DMT_IIPAW') else '') + ('_qp' if on('DMT_IIQP') else '')


def ext_suffix():
    """'_x<a-b-c>' for the cascade extensions DMT_CASC_EXT (dmtargets.cascade_ext), as si_eps_vs_E names them; '' when unset.
    2026-12-18: used by yield_si_dm_abinitio, si_pn_tail and fb_walk_ladder so combined runs never overwrite the plain chain."""
    ext = [x for x in os.environ.get('DMT_CASC_EXT', '').split(',') if x]
    return ('_x' + '-'.join(ext)) if ext else ''
