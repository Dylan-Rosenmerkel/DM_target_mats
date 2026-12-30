"""Functionals of the library libxc (Marques, Oliveira and Burnus 2012; Lehtola and others 2018), and the correlation between distant electrons that
the family vdW-DF adds (Dion and others 2004), from the library libvdwxc (Larsen and others 2017). GPAW brings both along.

They are called through ctypes: nothing has to be compiled. They are looked for in the environment variables LIBXC and LIBVDWXC, next to this Python,
and where the system keeps its libraries."""

import copy
import ctypes
import ctypes.util
import glob
import os
import re
import sys

import numpy as np

from .distant import RVV10
from .team import ALONE

LDA, GGA, META = 1, 2, 4  # families
HYBRID = {32: GGA, 64: META, 128: LDA}  # with exact exchange, and what the rest of them is
HAS_ENERGY, HAS_POTENTIAL, NONLOCAL, NEEDS_LAPLACIAN = 1 << 0, 1 << 1, 1 << 10, 1 << 15  # flags
YUKAWA = 1 << 9 | 1 << 12  # exact exchange whose range ends with exp(-omega r) and not with erfc(omega r)
FEW = 1e-10  # electrons per bohr^3: below that nothing is left to correlate
_FOUND = {}


def path(name):
    """Where the library 'xc' or 'vdwxc' is, or None."""
    here = [os.environ.get(f'LIB{name.upper()}', '')]
    for folder in {sys.prefix, os.path.dirname(os.path.dirname(sys.executable))}:
        for end in ('.so*', '*.dylib'):
            here += sorted(glob.glob(os.path.join(folder, 'lib', f'lib{name}{end}')))
    return next((x for x in here if x and os.path.exists(x)), None) or ctypes.util.find_library(name)


def _open(name):
    where = path(name)
    if not where:
        raise RuntimeError(
            f'This functional comes from the library lib{name}, which was not found. Install it (conda install -c conda-forge lib{name}) or name its '
            f'file in the variable LIB{name.upper()}.'
        )
    return ctypes.CDLL(where)


def load():
    """libxc, with the types of the functions that are used here."""
    if 'xc' not in _FOUND:
        L = _open('xc')
        numbers, size = ctypes.c_void_p, ctypes.c_size_t
        for name, back, takes in (
            ('xc_functional_get_number', ctypes.c_int, [ctypes.c_char_p]),
            ('xc_func_alloc', numbers, []),
            ('xc_func_init', ctypes.c_int, [numbers, ctypes.c_int, ctypes.c_int]),
            ('xc_func_get_info', numbers, [numbers]),
            ('xc_func_info_get_family', ctypes.c_int, [numbers]),
            ('xc_func_info_get_flags', ctypes.c_int, [numbers]),
            ('xc_hyb_cam_coef', None, [numbers] * 4),
            ('xc_func_set_dens_threshold', None, [numbers, ctypes.c_double]),
            ('xc_func_set_ext_params_name', None, [numbers, ctypes.c_char_p, ctypes.c_double]),
            ('xc_func_info_get_n_ext_params', ctypes.c_int, [numbers]),
            ('xc_func_info_get_ext_params_name', ctypes.c_char_p, [numbers, ctypes.c_int]),
            ('xc_lda_exc_vxc', None, [numbers, size, *[numbers] * 3]),
            ('xc_gga_exc_vxc', None, [numbers, size, *[numbers] * 5]),
            ('xc_mgga_exc_vxc', None, [numbers, size, *[numbers] * 9]),
        ):
            f = getattr(L, name)
            f.restype, f.argtypes = back, takes
        _FOUND['xc'] = L
    return _FOUND['xc']


# Where all electrons stand still for reasons of symmetry, as at the middle of a bond, both the kinetic energy and the slope of the density vanish and
# functionals of their ratio have no value; its derivatives there can be 1e17. At points with less than this part of the kinetic energy of free electrons
# of the same density the functional is taken as that of an even density.
STILL = 1e-3
FREE = 0.3 * (3 * np.pi**2) ** (2 / 3)  # kinetic energy of free electrons per volume: this times n^(5/3)
# electrons per bohr^3. The empty space around a molecule or a layer holds fewer: there the density is a small number with an error as large as itself,
# and many functionals make deep wells of its slope that catch electrons. So the functional turns into that of an even density from here down to a tenth
# of it. pw.x drops the slope at once
FAINT = 5e-6

# Parts of libxc that change so quickly from point to point that the grid of the density is too coarse for them. With it their energy is off by more than
# 0.15 meV per atom in h-BN (SCAN: 1.8), by an amount that jumps when the layers move; with twice the points along each direction by 0.04 (GX: 0.9).
# All parts of libxc 7 with the kinetic energy were tried.
ROUGH = set(
    """MGGA_X_SCAN MGGA_C_SCAN MGGA_X_MSCAN MGGA_C_MSCAN MGGA_X_REVSCAN MGGA_X_R4SCAN MGGA_C_LAK MGGA_X_MVS MGGA_X_GX MGGA_X_PBE_GX
    MGGA_X_MBEEF MGGA_X_MBEEFVDW MGGA_X_MCML MGGA_X_MS0 MGGA_X_MS1 MGGA_X_MS2 MGGA_X_MS2_REV MGGA_X_MSB86BL MGGA_X_RMSB86BL MGGA_X_MSPBEL
    MGGA_X_RMSPBEL MGGA_X_MSRPBEL MGGA_X_RMSRPBEL MGGA_X_M11_L MGGA_C_PI_M06_2X HYB_MGGA_X_SCAN0 HYB_MGGA_X_REVSCAN0 HYB_MGGA_X_MVSH
    HYB_MGGA_X_MS2H HYB_MGGA_X_M05_2X HYB_MGGA_X_M06_2X HYB_MGGA_X_PI_M06_2X HYB_MGGA_X_M06_HF HYB_MGGA_X_M08_HX HYB_MGGA_X_M08_SO""".split()
)


def fading(n, most=FAINT):
    """How much the slope and the motion of the electrons count at a density, between 0 and 1, and the derivative of that. All from `most` on, nothing
    below a tenth of it."""
    t = np.clip(np.log10(np.minimum(n, most) / most) + 1, 0, 1)
    return t * t * (3 - 2 * t), 6 * t * (1 - t) / (n * np.log(10))


def sensible(n, sigma, tau=None):
    """What a functional is asked instead of (n, sigma, tau), so that rounding and a rough first guess cannot lead it to places without electrons:
    (sigma, tau, back). back turns the derivatives there by the density, sigma and tau into those by the values given here. Three cases:
    - next to no kinetic energy: an even density (STILL);
    - less kinetic energy than one orbital of this density and slope has, sigma / 8 n, which no electrons can have: the slope that fits;
    - next to no electrons: an even density as well (FAINT)."""
    s, t = sigma, np.zeros(len(n)) if tau is None else tau
    if tau is not None:
        free = FREE * n ** (5 / 3)
        still = t < STILL * free
        s, t = np.where(still, 1e-20, s), np.where(still, STILL * free, t)
        steep = s > 8 * n * t
        s, moving = np.where(steep, 8 * n * t, s), t
    faint = np.flatnonzero(n < FAINT)
    if len(faint):
        counts, more = fading(n[faint])
        by_slope, by_motion = s[faint] * more, 0
        s = s.copy()
        s[faint] = np.maximum(s[faint] * counts, 1e-20)
        if tau is not None:
            even, own = free[faint], t[faint]
            by_motion = (own - even) * more + 5 / 3 * even / n[faint] * (1 - counts)
            t = t.copy()
            t[faint] = even + (own - even) * counts

    def back(by_n, by_s, by_t):
        if len(faint):
            by_n[faint] += by_s[faint] * by_slope + by_t[faint] * by_motion
            by_s[faint] *= counts
            by_t[faint] *= counts
        if tau is not None:
            by_n += np.where(steep, 8 * moving * by_s, 0)
            by_t += np.where(steep, 8 * n * by_s, 0)
            by_n += np.where(still, 5 / 3 * STILL * free / n * by_t, 0)
            by_s, by_t = np.where(steep | still, 0, by_s), np.where(still, 0, by_t)
        return by_n, by_s, by_t

    return s, t, back


class Part:
    """One functional of the library. constants: {name: value} of those that differ from the published ones. polarised: for two densities, one for each
    direction of the spin."""

    def __init__(self, name, constants=None, polarised=False):
        L = load()
        number = L.xc_functional_get_number(name.encode())
        if number < 0:
            raise ValueError(f'{name} is not in this version of libxc')
        self.name, self.p = name, L.xc_func_alloc()
        if L.xc_func_init(self.p, number, 2 if polarised else 1):
            raise ValueError(f'{name} cannot be used for a density {"with" if polarised else "without"} spin')
        L.xc_func_set_dens_threshold(self.p, FEW)
        info = L.xc_func_get_info(self.p)
        known = [
            L.xc_func_info_get_ext_params_name(info, i).decode()
            for i in range(L.xc_func_info_get_n_ext_params(info))
        ]
        for constant, value in (constants or {}).items():
            if constant not in known:
                raise ValueError(f'{name} has no constant {constant}. It has: {", ".join(known) or "none"}')
            L.xc_func_set_ext_params_name(self.p, constant.encode(), value)
        family, flags = L.xc_func_info_get_family(info), L.xc_func_info_get_flags(info)
        self.family = HYBRID.get(family, family)
        self.tau = self.family == META
        self.finer = 2 if name in ROUGH else 1
        if self.family not in (LDA, GGA, META) or flags & YUKAWA:
            raise ValueError(f'{name} is of a kind that this program does not have')
        self.share = (0.0, 0.0, 0.0)
        if family in HYBRID:
            omega, full, short = (np.zeros(1) for _ in range(3))
            L.xc_hyb_cam_coef(self.p, *(x.ctypes.data_as(ctypes.c_void_p) for x in (omega, full, short)))
            self.share = float(full[0]), float(short[0]), float(omega[0])
        if flags & NONLOCAL:
            raise ValueError(f'{name} contains a nonlocal correlation, which this program does not have')
        if flags & NEEDS_LAPLACIAN:
            raise ValueError(
                f'{name} needs the second derivatives of the density, which this program does not have'
            )
        if not (flags & HAS_ENERGY and flags & HAS_POTENTIAL):
            raise ValueError(f'{name} does not give both an energy and its potential')

    nonlocal_ = False

    def __call__(self, n, sigma, tau):
        """(energy per volume, derivatives by density, sigma and tau). For a polarised functional n and tau are [point, spin] and sigma is [point, 3], from
        the slopes of up and up, up and down, down and down."""
        L = load()
        e, (vn, vs, vt, vl) = np.zeros(len(n)), (np.zeros(x.shape) for x in (n, sigma, n, n))
        at = lambda *arrays: [x.ctypes.data_as(ctypes.c_void_p) for x in arrays]  # noqa: E731
        if self.family == LDA:
            L.xc_lda_exc_vxc(self.p, len(n), *at(n, e, vn))
        elif self.family == GGA:
            L.xc_gga_exc_vxc(self.p, len(n), *at(n, sigma, e, vn, vs))
        else:
            unused = np.zeros(n.shape)  # the second derivatives of the density
            L.xc_mgga_exc_vxc(self.p, len(n), *at(n, sigma, unused, tau, e, vn, vs, vl, vt))
        return e * n.reshape(len(n), -1).sum(axis=1), vn, vs, vt


class Distant:
    """The nonlocal correlation of vdW-DF1 or vdW-DF2: it couples all points of the crystal, so that it needs the whole grid."""

    KINDS = {'VDW_DF1': 1, 'VDW_DF2': 2}
    SLOPE = {
        1: 0.8491 / 9,
        2: 1.887 / 9,
    }  # how strongly the slope of the density counts in the local wave number q
    MOST = 20.0  # 1/bohr: the largest q of one direction of the spin
    SHARE = 1e-3
    tau, nonlocal_, share, finer = False, True, (0.0, 0.0, 0.0), 1

    def __init__(self, name):
        self.kind, self.shape = self.KINDS[name], None
        L = self.library = _FOUND.get('vdwxc') or _FOUND.setdefault('vdwxc', _open('vdwxc'))
        for new in (L.vdwxc_new, L.vdwxc_new_spin):
            new.restype, new.argtypes = ctypes.c_void_p, [ctypes.c_int]
        L.vdwxc_set_unit_cell.argtypes = [ctypes.c_void_p, *[ctypes.c_int] * 3, *[ctypes.c_double] * 9]
        L.vdwxc_init_serial.argtypes = [ctypes.c_void_p]
        L.vdwxc_calculate.restype, L.vdwxc_calculate.argtypes = ctypes.c_double, [ctypes.c_void_p] * 5
        L.vdwxc_calculate_spin.restype, L.vdwxc_calculate_spin.argtypes = (
            ctypes.c_double,
            [ctypes.c_void_p] * 9,
        )
        L.vdwxc_finalize.argtypes = [ctypes.c_void_p]

    def __call__(self, rho, sigma, cell):
        """(energy of the cell, derivatives by density and sigma for one volume element) on a grid [n1, n2, n3]. For a magnet [2, n1, n2, n3], where sigma
        is that of the electrons with one direction of the spin."""
        if rho.ndim == 3:
            return self._ask(rho, sigma, cell)
        slopes, back = self.limited(rho, sigma)
        e, vn, vs = self._ask(rho, slopes, cell)
        return e, *back(vn, vs)

    def limited(self, n, sigma):
        """The slopes that the library is asked for in a magnet, and back(vn, vs), which turns its derivatives into those by n and sigma. In the q of all
        electrons each direction of the spin counts with q_i n_i / n, where q_i = k + SLOPE sigma_i / 4 k n_i^2 and k^3 = 6 pi^2 n_i. For n_i -> 0 that has
        no limit: a direction with a millionth of the electrons can double the energy. So q_i is held below MOST as in Quantum ESPRESSO, whose authors
        published the version with spin (Thonhauser and others, Phys. Rev. Lett. 115, 136402 (2015)). And a direction that holds next to none of the
        electrons at a place (SHARE) takes over the q of the other one: its own is made of rounding there, and gives wells or walls of many eV."""
        k = np.cbrt(6 * np.pi**2 * n)
        each = 4 * k * n**2 / self.SLOPE[self.kind]
        # a smooth way to MOST: 1 - exp(-x - x^2 / 2 - ... - x^12 / 12), which is x as long as x is small
        x = np.minimum((k + sigma / each) / self.MOST, 4.0)
        powers = np.cumprod(np.broadcast_to(x, (12, *x.shape)), axis=0)
        rest = np.exp(-sum(p / i for i, p in enumerate(powers, 1)))
        own, by_x = self.MOST * (1 - rest), rest * (1 + powers[:-1].sum(axis=0))
        total = n.sum(axis=0)
        share = np.maximum(n - FEW, 1e-3 * FEW) / total
        counts, more = fading(share, self.SHARE)
        q = counts * own + (1 - counts) * own[::-1]
        above = np.maximum(q - k, 0)

        def back(vn, vs):
            by_q = np.where(above > 0, vs * each, 0)
            by_own = (by_q * counts + (by_q * (1 - counts))[::-1]) * by_x
            by_part = by_q * more * (own - own[::-1]) / total
            by_n = vn + by_part - (by_part * share).sum(axis=0)
            by_n = by_n + (by_q * (7 * above - k) + by_own * (k - 7 * sigma / each)) / (3 * n)
            some = total > 100 * FEW  # below that the numbers from the library are rounding
            return by_n * some, by_own / each * some

        return each * above, back

    def _ask(self, rho, sigma, cell):
        L, polarised = self.library, rho.ndim == 4
        p = ctypes.c_void_p((L.vdwxc_new_spin if polarised else L.vdwxc_new)(self.kind))
        L.vdwxc_set_unit_cell(p, *rho.shape[-3:], *np.ravel(cell))
        L.vdwxc_init_serial(p)
        rho, sigma = np.ascontiguousarray(rho, float).copy(), np.ascontiguousarray(sigma, float).copy()
        vn, vs = np.zeros(rho.shape), np.zeros(rho.shape)
        given = [y for x in (rho, sigma, vn, vs) for y in (x if polarised else [x])]
        e = (L.vdwxc_calculate_spin if polarised else L.vdwxc_calculate)(
            p, *(x.ctypes.data_as(ctypes.c_void_p) for x in given)
        )
        L.vdwxc_finalize(ctypes.byref(p))
        return e, vn, vs


class Library:
    """A weighted sum of functionals: 'GGA_X_WC+GGA_C_PBE', '0.5*GGA_X_PBE+GGA_C_PBE' or 'GGA_X_RPW86+LDA_C_PW+VDW_DF2'. The constants of a part can
    be changed: 'HYB_GGA_XC_HSE06(_beta=0.3)' has 30 % of exact exchange instead of 25 %, 'MGGA_X_R2SCAN+MGGA_C_R2SCAN+RVV10(b=11.95)' the partner
    of r2SCAN for the attraction between distant electrons (distant.py)."""

    def __init__(self, name, polarised=False):
        self.parts = []
        for x in name.replace(' ', '').split('+'):
            m = re.fullmatch(r'(?:(-?[\d.]+(?:e-?\d+)?)\*)?(\w+)(?:\(([\w=.,-]+)\))?', x)
            if not m:
                raise ValueError(f'{x} is not the name of a functional')
            part = m[2].upper()
            constants = {}
            for given in (m[3] or '').split(',') if m[3] else ():
                key, _, value = given.partition('=')
                constants[key] = float(value)  # a ValueError if it is not a number
            if part in Distant.KINDS:
                here = Distant(part)
            elif part == 'RVV10':
                here = RVV10(**constants)
            else:
                here = Part(part, constants, polarised)
            self.parts.append((float(m[1] or 1), here))
        self.tau = any(p.tau for _, p in self.parts)
        # exact exchange: (share of all of it, share of the part at short distance, omega) as in exchange.Coulomb, or None
        mixed = [(w * p.share[0], w * p.share[1], p.share[2]) for w, p in self.parts if any(p.share[:2])]
        if len(mixed) > 1:
            raise ValueError('Only one part of a functional may contain exact exchange.')
        self.share = mixed[0] if mixed else None

    def by_grid(self):
        """[(factor, functional)]: the parts that need a grid with this many times the points of the density along each direction."""
        out = []
        for factor in sorted({p.finer for _, p in self.parts}):
            f = copy.copy(self)
            f.parts = [x for x in self.parts if x[1].finer == factor]
            f.tau = any(p.tau for _, p in f.parts)
            out.append((factor, f))
        return out

    def __call__(self, rho, sigma, tau=None, cell=None, team=ALONE):
        """Energy per volume and its derivatives by the density, by sigma and by the kinetic energy (None without it), on arrays of any shape."""
        out = np.zeros((4, *rho.shape))
        use = rho > FEW
        n = rho[use]
        s, t, back = sensible(n, np.maximum(sigma[use], 1e-20), tau[use] if self.tau else None)
        local = np.zeros((4, len(n)))
        for weight, part in self.parts:
            if part.nonlocal_:
                e, *v = part(np.maximum(rho, FEW), np.maximum(sigma, 1e-20), cell)
                out[0] += weight * e / abs(np.linalg.det(cell))
                out[1] += weight * v[0]
                out[2] += weight * v[1]
                continue
            for x, y in zip(local, team.points(part, n, s, t)):
                x += weight * y
        for x, y in zip(out, (local[0], *back(*local[1:]))):
            x[use] += y
        return (*out[:3], out[3] if self.tau else None)


class Polarised(Library):
    """The same for two densities, one for each direction of the spin."""

    def __init__(self, name):
        super().__init__(name, True)

    def __call__(self, rho, sigma, tau=None, cell=None, team=ALONE):
        """Energy per volume, and its derivatives by the densities [spin], by sigma [up up, up down, down down] and by the kinetic energies [spin], or None.
        rho, tau: [spin, ...], sigma: [3, ...]."""
        shape = rho.shape[1:]
        e, by_n, by_s, by_t = np.zeros(shape), np.zeros(rho.shape), np.zeros(sigma.shape), np.zeros(rho.shape)
        use = rho.sum(axis=0) > FEW
        n, own, across = np.maximum(rho[:, use], FEW / 2), np.maximum(sigma[::2, use], 1e-20), sigma[1, use]
        # Exchange is that of two crystals without spin, each with twice the density of one direction. So the limits of sensible() are for those
        asked = [sensible(2 * n[i], 4 * own[i], 2 * tau[i, use] if self.tau else None) for i in (0, 1)]
        s = np.array([x[0] for x in asked]) / 4
        t = np.array([x[1] for x in asked]) / 2
        left, few = np.sqrt(s / own), n.sum(axis=0)
        # TPSS and revTPSS of libxc fail here and there below 1e-8, with derivatives of 1e30, unless the product of the slopes is zero
        mixed = np.where(few > FAINT / 100, across * left.prod(axis=0), 0)
        given = n.T.copy(), np.stack([s[0], mixed, s[1]], axis=1), t.T.copy()
        local = [np.zeros(n.shape[1]), *(np.zeros(x.shape) for x in given)]
        for weight, part in self.parts:
            if isinstance(part, Distant):
                more, vn, vs = part(np.maximum(rho, FEW / 2), np.maximum(sigma[::2], 1e-20), cell)
                e += weight * more / abs(np.linalg.det(cell))
                by_n += weight * vn
                by_s[::2] += weight * vs
                continue
            if part.nonlocal_:  # it knows only the density of all electrons
                total = sigma[0] + 2 * sigma[1] + sigma[2]
                more, vn, vs = part(np.maximum(rho.sum(axis=0), FEW), np.maximum(total, 1e-20), cell)
                e += weight * more / abs(np.linalg.det(cell))
                by_n += weight * vn
                by_s += weight * vs * np.array([1, 2, 1]).reshape(-1, *[1] * len(shape))
                continue
            for x, y in zip(local, team.points(part, *given)):
                x += weight * y
        e[use] += local[0]
        # Where sensible() has left only the smallest number of a slope, the product of both slopes counts as little as the slope itself. And none of
        # them counts where there are next to no electrons
        left = np.where((s > 1e-20) | (own <= 1e-20), left, 0).prod(axis=0) * (few > FAINT / 10)
        by_mixed = local[2][:, 1] * (left > 0)
        for i in (0, 1):
            _, _, back = asked[i]
            # mixed depends on what sensible() made of sigma, and on sigma itself
            through = by_mixed * mixed / 2
            x, y, z = back(local[1][:, i] / 2, (local[2][:, 2 * i] + through / s[i]) / 4, local[3][:, i] / 2)
            by_n[i, use] += 2 * x
            by_s[2 * i, use] += 4 * y - through / own[i]
            by_t[i, use] += 2 * z
        by_s[1, use] += by_mixed * left
        return e, by_n, by_s, by_t if self.tau else None
