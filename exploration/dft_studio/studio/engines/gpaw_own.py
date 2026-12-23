"""Functionals that a person made (studio/own_functionals.py), as a part of a GPAW script.

GPAW looks its functionals up by name. The scripts call every functional of this kind OWN and teach GPAW that name, so everything that works
with a named functional works with these too, and the restart file can be read by a script that starts with the same lines."""

SUM = """# {title}
class Own(XCKernel):
    \"\"\"A sum of parts of the libxc library, each with a weight.\"\"\"

    PARTS = {parts}

    def __init__(self, name):
        self.name = name
        self.parts = [(weight, LibXC(part)) for part, weight in self.PARTS.items()]
        self.type = max((part.type for _, part in self.parts), key=('LDA', 'GGA', 'MGGA').index)

    def calculate(self, e_g, n_sg, dedn_sg, *more):
        e_g[:] = 0.0
        for derivative in more[1::2]:
            derivative[:] = 0.0
        for weight, part in self.parts:
            e, v = np.zeros_like(e_g), np.zeros_like(dedn_sg)
            used = more[: {{'LDA': 0, 'GGA': 2, 'MGGA': 4}}[part.type]]
            used = [np.zeros_like(x) if i % 2 else x for i, x in enumerate(used)]
            part.calculate(e, n_sg, v, *used)
            e_g += weight * e
            dedn_sg += weight * v
            for total, x in zip(more[1::2], used[1::2]):
                total += weight * x
"""

EXCHANGE = """# {title}
def factor(s{names}):
    \"\"\"Enhancement of the exchange energy over that of a uniform electron gas; s: reduced density gradient.\"\"\"
    return {formula}


class Own(XCKernel):
    \"\"\"Exchange with the enhancement factor above, correlation from the libxc library.\"\"\"

    type = 'GGA'

    def __init__(self, name):
        self.name = name
        self.correlation = LibXC('{correlation}')

    @staticmethod
    def exchange(n, sigma):
        \"\"\"Energy per volume of n electrons without spin, and its derivatives with respect to n and to the squared gradient sigma.\"\"\"
        n = np.maximum(n, 1e-12)
        kf = (3 * np.pi**2 * n) ** (1 / 3)
        s = np.sqrt(np.maximum(sigma, 1e-28)) / (2 * kf * n)
        f = factor(s + 1e-30j) * np.ones_like(s)  # a tiny imaginary step gives the slope without rounding errors
        value, slope = f.real, f.imag / 1e-30
        uniform = -0.75 * (3 / np.pi) ** (1 / 3) * n ** (4 / 3)
        return uniform * value, 4 / 3 * uniform / n * (value - s * slope), uniform * slope / (s * 8 * kf**2 * n**2)

    def calculate(self, e_g, n_sg, dedn_sg, sigma_xg=None, dedsigma_xg=None, *more):
        if self.correlation.type == 'GGA':
            self.correlation.calculate(e_g, n_sg, dedn_sg, sigma_xg, dedsigma_xg)
        else:
            dedsigma_xg[:] = 0.0
            self.correlation.calculate(e_g, n_sg, dedn_sg)
        spins = len(n_sg)
        for i in range(spins):  # E[up, down] = (E[2 up] + E[2 down]) / 2
            e, v, w = self.exchange(spins * n_sg[i], spins**2 * sigma_xg[2 * i])
            e_g += e / spins
            dedn_sg[i] += v
            dedsigma_xg[2 * i] += spins * w
"""

TEACH = """

def teach():
    from gpaw import xc

    known = xc.LibXC
    xc.LibXC = lambda name, *a, **kw: Own(name) if name == 'OWN' else known(name, *a, **kw)


teach()
"""

SHARE = """

def use_share(fraction):
    \"\"\"Exact exchange with another weight; the rest of the functional is the sum above.\"\"\"
    from gpaw import hybrids

    known = hybrids.parse_name
    hybrids.parse_name = lambda name: ('OWN', fraction, *known(name)[2:])


use_share({fraction})
"""

IMPORTS = ('from gpaw.xc.kernel import XCKernel', 'from gpaw.xc.libxc import LibXC')


def preamble(f):
    """The part of the script that defines the functional. f: record of own_functionals."""
    own = f['definition']
    if own['kind'] == 'sum':
        return SUM.format(title=f['name'], parts=dict(own['parts'])) + TEACH
    if own['kind'] == 'hybrid':
        from ..own_functionals import HYBRIDS

        a = own['fraction']
        x = a / 0.25  # the parts of libxc hold a quarter
        parts = {HYBRIDS[own['base']]['part']: x, 'GGA_X_PBE': 1 - x, 'GGA_C_PBE': 1 - x}
        title = f'{f["name"]}: {own["base"]} with {100 * a:g} % exact exchange'
        return (
            SUM.format(title=title, parts={k: v for k, v in parts.items() if v})
            + TEACH
            + SHARE.format(fraction=a)
        )
    from ..formula import Formula

    names = ''.join(f', {x["id"]}={x["default"]!r}' for x in own['params'])
    return (
        EXCHANGE.format(
            title=f['name'],
            names=names,
            formula=Formula(own['formula']).python(),
            correlation=own['correlation'],
        )
        + TEACH
    )
