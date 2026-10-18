"""Local empirical pseudopotential method (EPM) for diamond / zinc-blende semiconductors, Cohen & Bergstresser (1966).

Physics (basic): an electron in the crystal sees a weak, smooth "pseudo" potential (the core electrons and the strong
ionic potential are replaced by an effective weak one). Expand the Bloch state in plane waves |k+G>; the Hamiltonian is

    H_{G,G'}(k) = (hbar^2/2m)|k+G|^2 delta_{GG'} + V(G-G'),
    V(G) = V_S(|G|^2) cos(G.tau) + i V_A(|G|^2) sin(G.tau),      tau = (a/8)(1,1,1),

with the two atoms of the primitive cell at +tau and -tau. Only three reciprocal-lattice shells are kept, |G|^2 = 3, 8, 11
(units (2 pi/a)^2) for the symmetric part and 3, 4, 11 for the antisymmetric part (zero for the elemental diamond
semiconductors). V_S(4) = V_S(8)... see FORM_FACTORS: V_S(4) and V_A(8) vanish by the structure factor of the diamond lattice
for the symmetric / antisymmetric parts respectively; V(0) only shifts all energies and is set to 0.
Energies in Rydberg internally (hbar^2/2m = 1 Ry bohr^2), returned in eV relative to the valence-band maximum at Gamma.

Limits: local, no spin-orbit coupling, fitted (to 0.01 Ry, ~0.1 eV) to optical reflectivity peaks of the 1960s; valence
bandwidths are known to be too small (no non-local d-terms; Chelikowsky & Cohen PRB 14, 556 (1976) fix this). Good to
~0.1-0.3 eV for the gap region of Si, Ge, GaAs; qualitatively wrong for the narrow-gap InSb/InAs/GaSb gaps (no SOC).

FORM FACTORS (Ry) and lattice constants (Angstrom): Cohen & Bergstresser, Phys. Rev. 141, 789 (1966), Table II (values as
reproduced in Yu & Cardona, "Fundamentals of Semiconductors", Table 2.21). The paper itself could not be opened here (APS
blocked); the values below were cross-checked against three independent transcriptions of that table:
  [T1] github.com/Eric-Vidal-hub/QSSP-project CohenBergstresser1966.m (commit f350cdb), table "V0 VS3 VS8 VS11 VA3 VA4 VA11"
  [T2] github.com/hoang-nguyen13/SSP_final_HW CohenBergstresser1966.m (commit 4cc0b7d): identical V_S, V_A
  [T3] github.com/RemiHelleboid/UltimateEPM data/materials/<X>/epm/local-cohen.yaml: identical for Ge, GaAs, InSb, InAs;
       for Si it lists V_S = (-0.2241, 0.0551, 0.0724), a different (later) fit, NOT the 1966 values (-0.21, 0.04, 0.08)
       given by T1/T2 and Yu & Cardona. We use the 1966 values; the disagreement is recorded in SI_ALT.
"""
import numpy as np

RY_EV = 13.605693122994
BOHR_A = 0.529177210903

# name: (a [A], VS3, VS8, VS11, VA3, VA4, VA11)  [Ry]
FORM_FACTORS = {
    'Si':   (5.43, -0.21, 0.04, 0.08, 0.00, 0.00, 0.00),
    'Ge':   (5.66, -0.23, 0.01, 0.06, 0.00, 0.00, 0.00),
    'Sn':   (6.49, -0.20, 0.00, 0.04, 0.00, 0.00, 0.00),
    'GaP':  (5.44, -0.22, 0.03, 0.07, 0.12, 0.07, 0.02),
    'GaAs': (5.64, -0.23, 0.01, 0.06, 0.07, 0.05, 0.01),
    'AlSb': (6.13, -0.21, 0.02, 0.06, 0.06, 0.04, 0.02),
    'InP':  (5.86, -0.23, 0.01, 0.06, 0.07, 0.05, 0.01),
    'GaSb': (6.12, -0.22, 0.00, 0.05, 0.06, 0.05, 0.01),
    'InAs': (6.04, -0.22, 0.00, 0.05, 0.08, 0.05, 0.03),
    'InSb': (6.48, -0.20, 0.00, 0.04, 0.06, 0.05, 0.01),
    'ZnS':  (5.41, -0.22, 0.03, 0.07, 0.24, 0.14, 0.04),
    'ZnSe': (5.65, -0.23, 0.01, 0.06, 0.18, 0.12, 0.03),
    'ZnTe': (6.07, -0.22, 0.00, 0.05, 0.13, 0.10, 0.01),
    'CdTe': (6.41, -0.20, 0.00, 0.04, 0.15, 0.09, 0.04),
}
SI_ALT = {'UltimateEPM local-cohen Si': (5.43, -0.2241, 0.0551, 0.0724, 0.0, 0.0, 0.0)}

# fcc points in units of 2 pi / a (Cartesian)
FCC_POINTS = {'G': (0, 0, 0), 'X': (0, 1, 0), 'L': (0.5, 0.5, 0.5), 'W': (0.5, 1, 0), 'K': (0.75, 0.75, 0),
              'U': (0.25, 1, 0.25)}


def gvectors(cutoff=21.0):
    """Reciprocal-lattice vectors of fcc (units 2 pi/a) with |G|^2 < cutoff: all-odd or all-even integer triples.
    cutoff 21 -> 113 plane waves (|G|^2 <= 20), the usual textbook basis for this model."""
    n = int(np.ceil(np.sqrt(cutoff))) + 1
    r = np.arange(-n, n + 1)
    g = np.array(np.meshgrid(r, r, r, indexing='ij')).reshape(3, -1).T
    par = g % 2
    ok = (par.sum(1) == 0) | (par.sum(1) == 3)
    g = g[ok]
    return g[(g ** 2).sum(1) < cutoff].astype(float)


class EPM:
    def __init__(self, material, cutoff=21.0, params=None):
        p = params if params is not None else FORM_FACTORS[material]
        self.material = material
        self.a = p[0]
        self.vs = {3: p[1], 8: p[2], 11: p[3]}
        self.va = {3: p[4], 4: p[5], 11: p[6]}
        self.G = gvectors(cutoff)
        dG = self.G[:, None, :] - self.G[None, :, :]
        g2 = np.rint((dG ** 2).sum(-1)).astype(int)
        phase = 2 * np.pi * (dG @ np.array([0.125, 0.125, 0.125]))
        VS = np.zeros(g2.shape); VA = np.zeros(g2.shape)
        for s, v in self.vs.items():
            VS[g2 == s] = v
        for s, v in self.va.items():
            VA[g2 == s] = v
        self.V = VS * np.cos(phase) + 1j * VA * np.sin(phase)
        self.kin = (2 * np.pi / (self.a / BOHR_A)) ** 2          # Ry per (2 pi/a)^2
        self._evbm = None

    def eig_ry(self, k):
        """Eigenvalues (Ry, ascending) at k (Cartesian, units 2 pi/a)."""
        kG = np.asarray(k, float)[None, :] + self.G
        H = self.V + np.diag(self.kin * (kG ** 2).sum(1))
        return np.linalg.eigvalsh(H)

    def bands(self, kpts, nbands=8):
        """Energies (eV) relative to the VBM at Gamma (band 4, top of the 8 valence electrons = 4 bands)."""
        if self._evbm is None:
            self._evbm = self.eig_ry((0, 0, 0))[3]
        return np.array([(self.eig_ry(k)[:nbands] - self._evbm) * RY_EV for k in kpts])

    def path(self, labels=('L', 'G', 'X', 'W', 'K', 'G'), npts=120):
        """Straight-line path through FCC_POINTS. Returns kpts (2pi/a), x (1/A), label x positions."""
        P = [np.array(FCC_POINTS[l], float) for l in labels]
        seg = [np.linalg.norm(P[i + 1] - P[i]) for i in range(len(P) - 1)]
        n = [max(2, int(round(npts * s / sum(seg)))) for s in seg]
        ks = [P[0]]
        for i, m in enumerate(n):
            for t in np.linspace(0, 1, m + 1)[1:]:
                ks.append(P[i] + t * (P[i + 1] - P[i]))
        ks = np.array(ks)
        scale = 2 * np.pi / self.a
        x = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(ks, axis=0), axis=1))]) * scale
        X = (np.concatenate([[0], np.cumsum(seg)]) * scale).tolist()
        return ks, x, X

    def critical_points(self):
        """Key energies (eV, relative to VBM): Gamma, X, L levels of the lowest 8 bands, plus the CB minimum along Gamma-X."""
        out = {lab: self.bands([FCC_POINTS[lab]])[0].tolist() for lab in ('G', 'X', 'L')}
        t = np.linspace(0, 1, 201)
        cb = self.bands([(0, s, 0) for s in t])[:, 4]
        out['Delta_min'] = dict(E=float(cb.min()), k_over_X=float(t[np.argmin(cb)]))
        return out
