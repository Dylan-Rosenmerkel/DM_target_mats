"""The curated functional list of DFT Studio, as readable Python; writes data/functionals.json. Run: python data/make_methods.py

Each row: what the functional is, when to use it, when not to, and how each engine spells it. The spellings are run on silicon by
tests/run_functionals.py; the outcome is in data/functional_tests.json and is shown next to every functional in the interface."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); R = []


def add(id, group, year, short, use, avoid, gap, lattice, ref, cost=1, gpaw=None, qe=None, abinit=None, vasp=None, **k):
    R.append(dict(id=id, name=k.pop('name', id), group=group, year=year, short=short, use=use, avoid=avoid, gap=gap, lattice=lattice, ref=ref, cost=cost, gpaw=gpaw, qe=qe, abinit=abinit, vasp=vasp, **k))


G = 'Local and gradient (LDA, GGA)'; V = 'Van der Waals'; M = 'Meta-GGA'; P = 'Built for band gaps'; U = 'Localised electrons (Hubbard U)'; H = 'Hybrids (exact exchange)'
SMALL = '40-50 % too small'
add('LDA', G, 1980, 'Treats every point like a uniform electron gas. The simplest functional; binds atoms too strongly.',
    ['Quick reference and comparison with older papers', 'Phonons of simple solids, where it is often surprisingly good'], ['Band gaps', 'Final lattice constants (1-3 % too small)', 'Molecules and reaction energies'],
    SMALL, '1-3 % too small', ['Perdew, Wang, Phys. Rev. B 45, 13244 (1992)', '10.1103/PhysRevB.45.13244'], gpaw='LDA', qe='pz', abinit=7, vasp={'GGA': 'CA'})
add('PBE', G, 1996, 'The standard workhorse. Fast, robust, and everyone can compare with it.',
    ['First look at any material', 'Relaxing interfaces and defects', 'Valence-band offsets (a ground-state quantity, usually within 0.1-0.2 eV)', 'Band shapes, which are much better than the gap'],
    ['Band gaps: about half the measured value; narrow-gap semiconductors can close or invert', 'Van der Waals layers: the spacing comes out too large', 'Localised d and f electrons without +U'],
    SMALL, 'about 1 % too large', ['Perdew, Burke, Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996)', '10.1103/PhysRevLett.77.3865'], gpaw='PBE', qe='pbe', abinit=11, vasp={'GGA': 'PE'})
add('PBEsol', G, 2008, 'PBE retuned for solids: better lattice constants, same gap problem.',
    ['Lattice constants of semiconductors and oxides when no measurement exists', 'Bulk moduli, strain and phonons of dense solids'], ['Band gaps (as bad as PBE)', 'Adsorption and molecules'],
    SMALL, 'within about 0.3-0.5 %', ['Perdew et al., Phys. Rev. Lett. 100, 136406 (2008)', '10.1103/PhysRevLett.100.136406'], gpaw='GGA_X_PBE_SOL+GGA_C_PBE_SOL', qe='pbesol', abinit=-116133, vasp={'GGA': 'PS'})
add('AM05', G, 2005, 'A surface-aware gradient functional, close to PBEsol for solids.', ['Lattice constants and surface energies of dense solids, as an independent check of PBEsol'], ['Band gaps', 'Molecules, layered crystals'],
    SMALL, 'within about 0.5 %', ['Armiento, Mattsson, Phys. Rev. B 72, 085108 (2005)', '10.1103/PhysRevB.72.085108'], gpaw='GGA_X_AM05+GGA_C_AM05', vasp={'GGA': 'AM'}, libxc=['GGA_X_AM05', 'GGA_C_AM05'])
add('WC', G, 2006, 'Another gradient functional for solids, similar to PBEsol.', ['Ferroelectric perovskites, where PBE exaggerates the distortion'], ['Band gaps', 'Molecules'], SMALL, 'within about 0.5 %',
    ['Wu, Cohen, Phys. Rev. B 73, 235116 (2006)', '10.1103/PhysRevB.73.235116'], name='Wu-Cohen', gpaw='GGA_X_WC+GGA_C_PBE', qe='wc', abinit=23)
add('RPBE', G, 1999, 'PBE changed so that molecules bind less strongly to metal surfaces.', ['Adsorption energies on metals (catalysis)'], ['Lattice constants (larger errors than PBE)', 'Band gaps'], SMALL, '1-2 % too large',
    ['Hammer, Hansen, Norskov, Phys. Rev. B 59, 7413 (1999)', '10.1103/PhysRevB.59.7413'], gpaw='RPBE', abinit=15, vasp={'GGA': 'RP'}, libxc=['GGA_X_RPBE', 'GGA_C_PBE'])
add('revPBE', G, 1998, 'PBE with a parameter refitted to atoms. Weaker binding.', ['Adsorption, liquids with a dispersion correction'], ['Solids: lattices too large', 'Band gaps'], SMALL, '1-2 % too large',
    ['Zhang, Yang, Phys. Rev. Lett. 80, 890 (1998)', '10.1103/PhysRevLett.80.890'], gpaw='revPBE', qe='revpbe', abinit=14, vasp={'GGA': 'RE'})
add('PW91', G, 1992, 'The predecessor of PBE; almost the same results.', ['Reproducing papers from the 1990s and 2000s'], ['New work: use PBE'], SMALL, 'about 1 % too large', ['Perdew et al., Phys. Rev. B 46, 6671 (1992)', '10.1103/PhysRevB.46.6671'],
    gpaw='GGA_X_PW91+GGA_C_PW91', qe='pw91', vasp={'GGA': '91'})
add('BLYP', G, 1988, 'Becke exchange with Lee-Yang-Parr correlation. A chemistry functional.', ['Molecules and liquid water (with a dispersion correction)'], ['Solids, above all metals', 'Band gaps'], SMALL, '1-3 % too large',
    ['Becke, Phys. Rev. A 38, 3098 (1988); Lee, Yang, Parr, Phys. Rev. B 37, 785 (1988)', '10.1103/PhysRevA.38.3098'], gpaw='GGA_X_B88+GGA_C_LYP', qe='blyp', abinit=-106131, vasp={'GGA': 'BL'})
# ---- van der Waals
D3 = ['Layered crystals and stacked 2D materials', 'MOFs, molecular crystals, molecules on surfaces']
add('PBE+D3', V, 2011, 'PBE plus an atom-pair van der Waals attraction (Becke-Johnson damping). Costs nothing extra.', D3, ['Band gaps (same as PBE)', 'Dense metals, where the pair correction can overbind'], SMALL, 'good for layer spacings',
    ['Grimme et al., J. Comput. Chem. 32, 1456 (2011)', '10.1002/jcc.21759'], name='PBE-D3(BJ)', gpaw='PBE', qe='pbe', vasp={'GGA': 'PE', 'IVDW': 12}, disp='d3bj')
add('PBE+D3zero', V, 2010, 'The original D3 with zero damping.', D3, ['Band gaps (same as PBE)', 'Usually D3(BJ) is preferred now'], SMALL, 'good for layer spacings', ['Grimme et al., J. Chem. Phys. 132, 154104 (2010)', '10.1063/1.3382344'],
    name='PBE-D3(zero)', gpaw='PBE', qe='pbe', vasp={'GGA': 'PE', 'IVDW': 11}, disp='d3zero')
add('PBEsol+D3', V, 2011, 'PBEsol with D3(BJ): dense and layered directions both close to experiment.', ['Zintl compounds and tellurides with both strong bonds and layers'], ['Band gaps'], SMALL, 'within about 1 %',
    ['Grimme et al., J. Comput. Chem. 32, 1456 (2011)', '10.1002/jcc.21759'], name='PBEsol-D3(BJ)', gpaw='GGA_X_PBE_SOL+GGA_C_PBE_SOL', qe='pbesol', vasp={'GGA': 'PS', 'IVDW': 12}, disp='d3bj')
add('PBE+D2', V, 2006, 'Older pair correction with fixed coefficients per element.', ['Comparison with older papers'], ['New work: use D3(BJ)', 'Heavy elements'], SMALL, 'fair', ['Grimme, J. Comput. Chem. 27, 1787 (2006)', '10.1002/jcc.20495'],
    name='PBE-D2', qe='pbe', vasp={'GGA': 'PE', 'IVDW': 10}, disp='d2')
add('PBE+TS', V, 2009, 'Pair correction whose strength follows the computed charge density.', ['Molecular crystals'], ['Ionic and strongly charged systems'], SMALL, 'good', ['Tkatchenko, Scheffler, Phys. Rev. Lett. 102, 073005 (2009)', '10.1103/PhysRevLett.102.073005'],
    name='PBE-TS', qe='pbe', vasp={'GGA': 'PE', 'IVDW': 20}, disp='ts')
add('PBE+MBD', V, 2012, 'Many-body dispersion: the layers polarise each other collectively.', ['Large molecular crystals and layered stacks where pair corrections overbind'], ['Metals'], SMALL, 'good', ['Tkatchenko et al., Phys. Rev. Lett. 108, 236402 (2012)', '10.1103/PhysRevLett.108.236402'],
    name='PBE-MBD', qe='pbe', vasp={'GGA': 'PE', 'IVDW': 202}, disp='mbd')
NL = ['Layered and van der Waals crystals (tetradymites, dichalcogenides)', 'Weakly bound interfaces']; NLR = 'Van der Waals attraction computed from the density itself, no empirical atom pairs. '
add('vdW-DF-cx', V, 2014, NLR + 'The version made consistent for dense solids too.', NL, ['Band gaps (same as PBE)', 'Magnetic systems without testing'], SMALL, 'good, also between layers', ['Berland, Hyldgaard, Phys. Rev. B 89, 035412 (2014)', '10.1103/PhysRevB.89.035412'],
    cost=1.5, gpaw='vdW-DF-cx', qe='vdw-df-cx', vasp={'GGA': 'CX', 'LUSE_VDW': True, 'AGGAC': 0.0})
add('rev-vdW-DF2', V, 2014, NLR + 'Accurate for many layered crystals.', NL, ['Band gaps (same as PBE)'], SMALL, 'good, also between layers', ['Hamada, Phys. Rev. B 89, 121103 (2014)', '10.1103/PhysRevB.89.121103'], cost=1.5, qe='vdw-df2-b86r',
    vasp={'GGA': 'MK', 'LUSE_VDW': True, 'PARAM1': 0.1234, 'PARAM2': 0.711357, 'Zab_vdW': -1.8867, 'AGGAC': 0.0})
add('optB88-vdW', V, 2010, NLR + 'Exchange optimised on molecular dimers.', NL, ['Band gaps (same as PBE)'], SMALL, 'good', ['Klimes, Bowler, Michaelides, J. Phys.: Condens. Matter 22, 022201 (2010)', '10.1088/0953-8984/22/2/022201'], cost=1.5, gpaw='optB88-vdW', qe='vdw-df-obk8',
    vasp={'GGA': 'BO', 'LUSE_VDW': True, 'PARAM1': 0.1833333333, 'PARAM2': 0.22, 'AGGAC': 0.0})
add('optB86b-vdW', V, 2011, NLR + 'A good compromise between dense solids and layers.', NL, ['Band gaps (same as PBE)'], SMALL, 'good', ['Klimes, Bowler, Michaelides, Phys. Rev. B 83, 195131 (2011)', '10.1103/PhysRevB.83.195131'], cost=1.5, qe='vdw-df-ob86',
    vasp={'GGA': 'MK', 'LUSE_VDW': True, 'PARAM1': 0.1234, 'PARAM2': 1.0, 'AGGAC': 0.0})
add('optPBE-vdW', V, 2010, NLR + 'PBE-like exchange optimised for dimers.', NL, ['Band gaps (same as PBE)'], SMALL, 'fair to good', ['Klimes, Bowler, Michaelides, J. Phys.: Condens. Matter 22, 022201 (2010)', '10.1088/0953-8984/22/2/022201'], cost=1.5, gpaw='optPBE-vdW',
    vasp={'GGA': 'OR', 'LUSE_VDW': True, 'AGGAC': 0.0})
add('vdW-DF', V, 2004, NLR + 'The first of the family; lattices come out too large.', ['Comparison with the later versions'], ['Lattice constants', 'Band gaps'], SMALL, '1-3 % too large', ['Dion et al., Phys. Rev. Lett. 92, 246401 (2004)', '10.1103/PhysRevLett.92.246401'], cost=1.5, gpaw='vdW-DF', qe='vdw-df',
    vasp={'GGA': 'RE', 'LUSE_VDW': True, 'AGGAC': 0.0})
add('vdW-DF2', V, 2010, NLR + 'Better for molecules, still too large for solids.', ['Molecular adsorption, MOFs with guests'], ['Dense solids', 'Band gaps'], SMALL, '1-3 % too large', ['Lee et al., Phys. Rev. B 82, 081101 (2010)', '10.1103/PhysRevB.82.081101'], cost=1.5, gpaw='vdW-DF2', qe='vdw-df2',
    vasp={'GGA': 'ML', 'LUSE_VDW': True, 'Zab_vdW': -1.8867, 'AGGAC': 0.0})
add('vdW-DF3-opt1', V, 2020, NLR + 'Third generation of the family.', NL, ['Band gaps (same as PBE)'], SMALL, 'good', ['Chakraborty, Berland, Thonhauser, J. Chem. Theory Comput. 16, 5893 (2020)', '10.1021/acs.jctc.0c00471'], cost=1.5, qe='vdw-df3-opt1')
add('rVV10', V, 2013, NLR + 'A simple non-local form with two fitted numbers.', NL, ['Band gaps (same as PBE)'], SMALL, 'good', ['Sabatini, Gorni, de Gironcoli, Phys. Rev. B 87, 041108 (2013)', '10.1103/PhysRevB.87.041108'], cost=1.5, qe='rvv10')
add('BEEF-vdW', V, 2012, NLR + 'Fitted to chemistry data; can estimate its own error.', ['Catalysis: adsorption energies with an error estimate'], ['Band gaps', 'Precise lattice constants'], SMALL, 'about 1-2 % too large', ['Wellendorff et al., Phys. Rev. B 85, 235149 (2012)', '10.1103/PhysRevB.85.235149'], cost=1.5, gpaw='BEEF-vdW', qe='beef-vdw')
# ---- meta-GGA
add('r2SCAN', M, 2020, 'The best all-rounder below hybrids: structures, energies and somewhat better gaps.', ['Structures and energies when PBE is not good enough', 'Order of the bands (is the gap inverted?) in narrow-gap semiconductors', 'Internal atomic positions in Zintl compounds (best in this project)'],
    ['Final band gaps: still 0.3-0.6 eV too small', 'Too coarse cutoffs: it needs finer settings than PBE'], '25-35 % too small', 'within about 1 %', ['Furness et al., J. Phys. Chem. Lett. 11, 8208 (2020)', '10.1021/acs.jpclett.0c02405'], cost=4, gpaw='MGGA_X_R2SCAN+MGGA_C_R2SCAN', qe='r2scan', vasp={'METAGGA': 'R2SCAN'})
add('SCAN', M, 2015, 'Satisfies all 17 known exact rules a functional of this type can satisfy. Numerically touchy.', ['Comparison with published SCAN results'], ['New work: r2SCAN gives the same physics and converges better', 'Itinerant magnets (moments too large)'], '25-35 % too small', 'within about 1 %', ['Sun, Ruzsinszky, Perdew, Phys. Rev. Lett. 115, 036402 (2015)', '10.1103/PhysRevLett.115.036402'], cost=4,
    gpaw='MGGA_X_SCAN+MGGA_C_SCAN', qe='scan', vasp={'METAGGA': 'SCAN'})
add('TPSS', M, 2003, 'An earlier non-empirical meta-GGA.', ['Molecules and surfaces, comparison with chemistry codes'], ['Band gaps'], '35-45 % too small', 'about 1 % too large', ['Tao et al., Phys. Rev. Lett. 91, 146401 (2003)', '10.1103/PhysRevLett.91.146401'], cost=4, gpaw='MGGA_X_TPSS+MGGA_C_TPSS', qe='tpss', vasp={'METAGGA': 'TPSS'})
add('revTPSS', M, 2009, 'TPSS revised for solids.', ['Lattice constants at the meta-GGA level, as a cross-check'], ['Band gaps'], '35-45 % too small', 'within about 1 %', ['Perdew et al., Phys. Rev. Lett. 103, 026403 (2009)', '10.1103/PhysRevLett.103.026403'], cost=4, gpaw='MGGA_X_REVTPSS+MGGA_C_REVTPSS', vasp={'METAGGA': 'RTPSS'})
add('M06-L', M, 2006, 'A fitted meta-GGA from chemistry.', ['Transition-metal chemistry, MOF nodes'], ['Metals', 'Tight convergence: noisy'], '30-40 % too small', 'about 1 %', ['Zhao, Truhlar, J. Chem. Phys. 125, 194101 (2006)', '10.1063/1.2370993'], cost=4, gpaw='MGGA_X_M06_L+MGGA_C_M06_L', qe='m06l', vasp={'METAGGA': 'M06L'})
add('mBEEF', M, 2014, 'A meta-GGA fitted to solids, surfaces and molecules together.', ['Solids and chemistry in one study'], ['Van der Waals layers'], '30-40 % too small', 'within about 1 %', ['Wellendorff et al., J. Chem. Phys. 140, 144107 (2014)', '10.1063/1.4870397'], cost=4, gpaw='mBEEF')
# ---- gaps
add('TB09', P, 2009, 'A potential built to give good gaps at low cost (also called mBJ). It has no energy, so no forces.', ['Band gaps of bulk semiconductors at a small fraction of the hybrid cost', 'Loss functions and optical spectra with a realistic gap (the project chain uses it)'],
    ['Relaxation, energies, equations of state: not defined', 'Slabs and interfaces with vacuum: its averaged constant is meaningless there', 'Band lines from a fixed density in GPAW: the potential is silently lost (project finding). Use the SCF grid'], 'usually within 0.1-0.3 eV', 'not available',
    ['Tran, Blaha, Phys. Rev. Lett. 102, 226406 (2009)', '10.1103/PhysRevLett.102.226406'], cost=4, name='TB09 / mBJ', gpaw='TB09', qe='tb09', vasp={'METAGGA': 'MBJ'}, no_energy=True)
add('GLLB-SC', P, 2010, 'Adds the missing jump of the potential at the gap explicitly. Very cheap gaps, no forces.', ['Fast gap estimates of many oxides and semiconductors'], ['Relaxation and total energies: not defined', 'Metals', 'Quoting the plain eigenvalue gap: the jump must be added (Studio does)'], 'usually within 0.3-0.5 eV', 'not available',
    ['Kuisma et al., Phys. Rev. B 82, 115106 (2010)', '10.1103/PhysRevB.82.115106'], cost=1.2, gpaw='GLLBSC', no_energy=True)
# ---- U
add('PBE+U', U, 1998, 'PBE with an energy penalty for half-filled d or f shells, which keeps those electrons on their atoms.', ['Transition-metal and rare-earth oxides, magnetic insulators (NiO, MnO, EuO)'], ['Ordinary sp semiconductors: nothing to fix', 'Comparing energies computed with different U values'],
    'depends on the U you choose', 'like PBE', ['Dudarev et al., Phys. Rev. B 57, 1505 (1998)', '10.1103/PhysRevB.57.1505'], cost=1.1, gpaw='PBE', qe='pbe', vasp={'GGA': 'PE', 'LDAU': True}, needs_U=True)
add('PBEsol+U', U, 1998, 'The same penalty on top of PBEsol.', ['Lattices of correlated oxides'], ['Ordinary sp semiconductors', 'Comparing energies with different U'], 'depends on the U you choose', 'like PBEsol', ['Dudarev et al., Phys. Rev. B 57, 1505 (1998)', '10.1103/PhysRevB.57.1505'], cost=1.1,
    gpaw='GGA_X_PBE_SOL+GGA_C_PBE_SOL', qe='pbesol', vasp={'GGA': 'PS', 'LDAU': True}, needs_U=True)
# ---- hybrids
add('HSE06', H, 2006, 'A quarter of exact exchange at short range. Reliable gaps at tens of times the cost of PBE.', ['Band gaps and band edges of semiconductors before you believe them', 'Correcting valence-band offsets', 'Defect levels'],
    ['Large cells on a workstation: memory and time grow quickly', 'Metals', 'Correlated d-electron silicides, where it overshoots (CrSi2 1.37 eV against 0.35 measured, project result)'], 'usually within 0.1-0.3 eV', 'within about 0.5 %', ['Heyd, Scuseria, Ernzerhof, J. Chem. Phys. 118, 8207 (2003); erratum 124, 219906 (2006)', '10.1063/1.1564060'],
    cost=60, gpaw='HSE06', qe='hse', vasp={'LHFCALC': True, 'HFSCREEN': 0.2, 'GGA': 'PE', 'ALGO': 'Damped', 'TIME': 0.4}, hybrid=True)
add('HSE03', H, 2003, 'HSE with a different screening length (0.3 per Angstrom).', ['Comparison with older hybrid results'], ['New work: HSE06 is the common choice'], 'slightly smaller than HSE06', 'within about 0.5 %', ['Heyd, Scuseria, Ernzerhof, J. Chem. Phys. 118, 8207 (2003)', '10.1063/1.1564060'], cost=60, gpaw='HSE03',
    vasp={'LHFCALC': True, 'HFSCREEN': 0.3, 'GGA': 'PE', 'ALGO': 'Damped', 'TIME': 0.4}, hybrid=True)
add('PBE0', H, 1999, 'Unscreened hybrid with a quarter of exact exchange. For wide-gap insulators.', ['Insulators with gaps above about 5 eV', 'Molecules'], ['Small- and medium-gap semiconductors: gaps too large by 0.5 eV or more', 'Metals'], 'too large for small gaps', 'within about 0.5 %', ['Adamo, Barone, J. Chem. Phys. 110, 6158 (1999)', '10.1063/1.478522'], cost=70, gpaw='PBE0', qe='pbe0',
    vasp={'LHFCALC': True, 'GGA': 'PE', 'AEXX': 0.25, 'ALGO': 'Damped', 'TIME': 0.4}, hybrid=True)
add('B3LYP', H, 1994, 'The standard hybrid of molecular chemistry.', ['Molecules, comparison with chemistry codes'], ['Metals and dense solids: its correlation part fails for the uniform electron gas'], 'often fair for medium gaps', '1-2 % too large', ['Stephens et al., J. Phys. Chem. 98, 11623 (1994)', '10.1021/j100096a001'], cost=70, gpaw='B3LYP', qe='b3lyp',
    vasp={'LHFCALC': True, 'GGA': 'B3', 'AEXX': 0.2, 'AGGAX': 0.72, 'AGGAC': 0.81, 'ALDAC': 0.19, 'ALGO': 'Damped', 'TIME': 0.4}, hybrid=True)
add('Gau-PBE', H, 2011, 'Screened hybrid with a Gaussian cut-off: hybrid gaps that converge faster with k-points.', ['A cheaper cross-check of HSE06 gaps'], ['Metals'], 'similar to HSE06', 'within about 1 %', ['Song, Yamashita, Hirao, J. Chem. Phys. 135, 071103 (2011)', '10.1063/1.3628522'], cost=50, qe='gaupbe', hybrid=True)
add('EXX', H, 1930, 'Exact exchange only (Hartree-Fock). No correlation at all.', ['Teaching: seeing what correlation does', 'Upper bound of the exchange effect'], ['Any real prediction: gaps several times too large'], 'several times too large', 'poor', ['Hartree-Fock theory', ''], cost=70, name='Exact exchange (Hartree-Fock)', gpaw='EXX', qe='hf',
    vasp={'LHFCALC': True, 'AEXX': 1.0, 'ALDAC': 0.0, 'AGGAC': 0.0, 'ALGO': 'Damped', 'TIME': 0.4}, hybrid=True)
json.dump(R, open(os.path.join(HERE, 'functionals.json'), 'w'), indent=0, ensure_ascii=False); print(len(R), 'functionals;', {e: sum(1 for r in R if r[e]) for e in ('gpaw', 'qe', 'abinit', 'vasp')})
