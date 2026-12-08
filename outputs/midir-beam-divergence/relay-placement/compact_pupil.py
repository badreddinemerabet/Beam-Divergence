"""Radial Fresnel propagation of the original compact plate pair at 4 µm."""
from pathlib import Path

import numpy as np
from scipy.special import j0


PROFILES = Path(__file__).resolve().parent.parent
WAVELENGTH = 4e-6
K = 2 * np.pi / WAVELENGTH
GAP = .1125
EXIT_RADIUS = .0075
FIRST_RADIUS = 1.85 * EXIT_RADIUS
WAIST = EXIT_RADIUS / np.sqrt(1.256431208626)


def radial_nodes(radius, panels):
    nodes, weights = np.polynomial.legendre.leggauss(12)
    step = radius / panels
    r = (np.arange(panels)[:, None] + (1 + nodes) / 2) * step
    return r.ravel(), np.tile(weights * step / 2, panels)


def plate_phase(number, radius):
    profile = np.loadtxt(PROFILES / f"compact-45cm-mask-{number}.dat")
    return K * np.interp(radius, profile[:, 0] * 1e-3, profile[:, 2] * 1e-6)


def launch(refinement):
    """Return pupil radius fractions, weighted complex field, and transmitted power."""
    um = WAVELENGTH * 1e6
    ri, wi = radial_nodes(FIRST_RADIUS, int(np.ceil(refinement * (510 / um + 36))))
    ro, wo = radial_nodes(EXIT_RADIUS, int(np.ceil(refinement * (325 / um + 32))))
    gaussian = np.sqrt(2 / np.pi) / WAIST * np.exp(-(ri / WAIST)**2)
    entrance = ri * wi * gaussian * np.exp(1j * (K * ri**2 / (2 * GAP) + plate_phase(1, ri)))
    field = np.empty(ro.size, complex)
    for start in range(0, ro.size, 48):
        sl = slice(start, start + 48)
        field[sl] = j0(K / GAP * np.outer(ro[sl], ri)) @ entrance
    field *= (-1j * K / GAP) * np.exp(1j * (K * ro**2 / (2 * GAP) + plate_phase(2, ro)))
    transmission = 2 * np.pi * ((wo * ro) @ abs(field)**2)
    return ro / EXIT_RADIUS, wo * ro * field, transmission
