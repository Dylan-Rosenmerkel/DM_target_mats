"""Minimal QE input writer for SrSn2As2 (R-3m, rhombohedral primitive cell)."""
import numpy as np
from ase.spacegroup import crystal

A_HEX, C_HEX = 4.204, 26.728   # Angstrom, COD 1008468 (Eisenmann & Klein 1991)

def structure(zSn=0.2102, zAs=0.409, a=A_HEX, c=C_HEX):
    return crystal(['Sr', 'Sn', 'As'], basis=[(0, 0, 0), (0, 0, zSn), (0, 0, zAs)],
                   spacegroup=166, cellpar=[a, a, c, 90, 90, 120], primitive_cell=True)

PSEUDO = {'Sr': ('87.62', 'Sr-sp_r.upf'), 'Sn': ('118.71', 'Sn-d_r.upf'), 'As': ('74.922', 'As-d_r.upf')}

def pw_input(calc='scf', atoms=None, ecut=80, k=(10, 10, 10), soc=True, nbnd=None, prefix='srsn2as2',
             outdir='./tmp', kpts_list=None, extra_sys='', extra_ctrl='', conv='1.0d-9', occupations='smearing', degauss=0.002,
             relax_block=False):
    atoms = structure() if atoms is None else atoms
    cell = atoms.get_cell()
    lines = [f"&CONTROL\n  calculation='{calc}', prefix='{prefix}', outdir='{outdir}', pseudo_dir='./pseudo',",
             f"  tprnfor=.true., tstress=.true., verbosity='high' {extra_ctrl}\n/",
             f"&SYSTEM\n  ibrav=0, nat={len(atoms)}, ntyp=3, ecutwfc={ecut},",
             f"  occupations='{occupations}'" + (f", smearing='mv', degauss={degauss}," if occupations == 'smearing' else ','),
             ("  noncolin=.true., lspinorb=.true.," if soc else "") + (f" nbnd={nbnd}," if nbnd else "") + f" {extra_sys}\n/",
             f"&ELECTRONS\n  conv_thr={conv}, mixing_beta=0.4\n/"]
    if relax_block:
        lines.append("&IONS\n/")
    lines.append("ATOMIC_SPECIES")
    for s in ['Sr', 'Sn', 'As']:
        lines.append(f"  {s} {PSEUDO[s][0]} {PSEUDO[s][1]}")
    lines.append("CELL_PARAMETERS angstrom")
    for v in cell:
        lines.append("  %.10f %.10f %.10f" % tuple(v))
    lines.append("ATOMIC_POSITIONS crystal")
    for s, p in zip(atoms.get_chemical_symbols(), atoms.get_scaled_positions()):
        lines.append("  %s %.10f %.10f %.10f" % (s, *p))
    if kpts_list is None:
        lines.append("K_POINTS automatic\n  %d %d %d 0 0 0" % tuple(k))
    else:
        lines.append(f"K_POINTS crystal\n  {len(kpts_list)}")
        for kk in kpts_list:
            lines.append("  %.10f %.10f %.10f 1.0" % tuple(kk))
    return "\n".join(lines) + "\n"
