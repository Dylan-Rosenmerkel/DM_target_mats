"""Makes data/neutrons.json: how strongly every element and isotope scatters neutrons, and the magnetic form factors of ions.

    pip install periodictable        (public domain, P. Kienzle, NIST; needed only here)
    python data/make_neutrons.py

Its scattering lengths are those of the Atomic Institute of the Austrian Universities (H. Rauch and W. Waschkowski, Neutron Data Booklet, 2003)
with newer measurements, listed in periodictable/nsf.py. The form factors <j0> are those of P. J. Brown, International Tables for
Crystallography C, section 4.4.5.

elements: {symbol: {b, bi, coh, inc, abs, mass, resonant, isotopes: {A: {..., share}}}}: b + i bi is the bound coherent scattering length (fm),
coh, inc and abs are cross sections (barn), abs at a speed of 2200 m/s; share: natural abundance in percent.
ions: {symbol: {charge: [A, a, B, b, C, c, D]}}: <j0> = A exp(-a s^2) + B exp(-b s^2) + C exp(-c s^2) + D with s = Q / 4 pi."""

import json
import os

import periodictable

HERE = os.path.dirname(os.path.abspath(__file__))
KEYS = (('b', 'b_c'), ('coh', 'coherent'), ('inc', 'incoherent'), ('abs', 'absorption'))


def strength(n):
    """The numbers of one element or isotope, or None if nobody measured its scattering length."""
    if n is None or n.b_c is None:
        return None
    out = {k: getattr(n, name) for k, name in KEYS if getattr(n, name) is not None}
    out['bi'] = float(f'{n.b_c_complex.imag:.4g}')
    return out


def main():
    elements, ions = {}, {}
    for e in periodictable.elements:
        own = strength(e.neutron) if e.number else None
        if own:
            isotopes = {}
            for i in e:
                s = strength(i.neutron)
                if s:
                    isotopes[str(i.isotope)] = {**s, 'mass': i.mass, 'share': round(i.abundance or 0, 4)}
            elements[e.symbol] = {
                **own,
                'mass': e.mass,
                'resonant': bool(e.neutron.is_energy_dependent),
                'isotopes': isotopes,
            }
        found = {str(c): list(f.j0) for c, f in getattr(e, 'magnetic_ff', {}).items() if hasattr(f, 'j0')}
        if found:
            ions[e.symbol] = found
    with open(os.path.join(HERE, 'neutrons.json'), 'w') as f:
        json.dump({'elements': elements, 'ions': ions}, f, separators=(',', ':'))
    print(len(elements), 'elements,', len(ions), 'magnetic ones')


if __name__ == '__main__':
    main()
