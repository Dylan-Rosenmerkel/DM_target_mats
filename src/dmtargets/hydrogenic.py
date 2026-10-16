"""Effective-mass (hydrogenic) shallow-dopant estimates."""
import numpy as np

RY = 13.605693  # eV
A0 = 0.529177   # Angstrom


def ionization_energy(m_over_me, eps):
    return RY * m_over_me / eps**2


def bohr_radius_A(m_over_me, eps):
    return A0 * eps / m_over_me


def mott_density_cm3(m_over_me, eps, c=0.26):
    a = bohr_radius_A(m_over_me, eps) * 1e-8
    return (c / a) ** 3
