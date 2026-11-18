"""Find the circular-pupil D90 diffraction limit and compare buildable pupils."""

from importlib import import_module
from math import factorial
from pathlib import Path

import numpy as np


optics = import_module('rank-optical-elements-100km')
bessel = import_module('design-pointing-tolerant-beam').bessel
WL = 4e-6
DESIGN_RANGE = 100_000.
BASELINE_APERTURE = .65
LARGER_APERTURE = 1.
WEAK_FOCUS = 160_000.
BETA = optics.APODIZER_TAPER


def finite_hankel(c, u, weights, order=0):
    """Symmetric quadrature matrix for c times the finite Hankel transform."""
    root = np.sqrt(u * weights)
    return c * np.outer(root, root) * bessel(order, c * np.outer(u, u))


def minimum_pupil(u, weights):
    low, high = 2., 4.
    for _ in range(43):
        c = (low + high) / 2
        eig, vec = np.linalg.eigh(finite_hankel(c, u, weights))
        index = np.argmax(abs(eig))
        if eig[index]**2 < .90:
            low = c
        else:
            high = c
    pupil = vec[:, index] / np.sqrt(u * weights)
    return c, pupil / pupil[0], eig[index]


def measured_metrics(aperture, z, focus, u, weights, amplitude):
    a = aperture / 2
    scale = 2 * np.pi * a / (WL * z)
    phase = np.pi * a**2 / WL * (1 / z - (0 if focus is None else 1 / focus))
    pupil = u * weights * amplitude * np.exp(1j * phase * u**2)
    launched = 2 * ((u * weights) @ abs(amplitude)**2)
    c = encircled_radius(u, pupil, launched)
    return c * 2 / scale, 1000 * optics.disk_power(scale * .15, u, pupil) / launched


def encircled_radius(u, pupil, launched):
    low, high = 0., 18.
    if optics.disk_power(high, u, pupil) < .9 * launched:
        raise ValueError('Increase the observation radius for this setup.')
    for _ in range(36):
        mid = (low + high) / 2
        if optics.disk_power(mid, u, pupil) < .9 * launched:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def far_field_half_angle(aperture, focus, u, weights, amplitude):
    a = aperture / 2
    phase = 0 if focus is None else -np.pi * a**2 / (WL * focus)
    pupil = u * weights * amplitude * np.exp(1j * phase * u**2)
    launched = 2 * ((u * weights) @ abs(amplitude)**2)
    return 1e6 * encircled_radius(u, pupil, launched) * WL / (2 * np.pi * a)


def main():
    u, weights = optics.sim.nodes(72)
    c90, prolate, eigenvalue = minimum_pupil(u, weights)
    u_ref, w_ref = optics.sim.nodes(100)
    c_ref, _, _ = minimum_pupil(u_ref, w_ref)
    np.testing.assert_allclose(c90, c_ref, atol=2e-11, rtol=0.)
    nonradial = [np.max(abs(np.linalg.eigvalsh(finite_hankel(c90, u, weights, order))))**2
                 for order in range(1, 8)]
    tail_bound = c90**2 / 4 * ((c90 / 2)**8 / factorial(8))**2
    assert max(nonradial) < .90 and tail_bound < .90

    # Extend the radial profile to arbitrary radii by its integral equation.
    def amplitude(radius):
        value = c90 * (bessel(0, c90 * np.outer(radius, u)) @ (u * weights * prolate)) / eigenvalue
        center = c90 * (u * weights @ prolate) / eigenvalue
        return value / center

    print('c90:', c90, 'nonzero angular order concentration:', nonradial, 'high-order bound:', tail_bound)
    print('Prolate rim amplitude:', amplitude([1.])[0])
    radial_fit = np.polynomial.polynomial.polyfit(u**2, amplitude(u), 6)
    print('Pupil coefficients in increasing powers of (r/a)^2:', radial_fit)
    print('Max pointwise pupil fit residual:', np.max(abs(amplitude(u) - np.polynomial.polynomial.polyval(u**2, radial_fit))))
    print('Minimum aperture for 0.85 m at 100 km:', 2 * c90 * WL * DESIGN_RANGE / (np.pi * .85))
    print('Minimum far-field half angles for apertures 65 cm and 1 m (urad):',
          [c90 * WL / (np.pi * a) * 1e6 for a in (BASELINE_APERTURE, LARGER_APERTURE)])

    gauss = np.exp(-BETA * u**2)
    configurations = [
        ('65 cm · tuned Gaussian, focused', BASELINE_APERTURE, DESIGN_RANGE, gauss, '#657d91', '--'),
        ('65 cm · prolate pupil, focused', BASELINE_APERTURE, DESIGN_RANGE, prolate, '#8d6545', ':'),
        ('1 m · prolate pupil, 100 km focus', LARGER_APERTURE, DESIGN_RANGE, prolate, '#8c5271', '--'),
        ('1 m · Gaussian, 160 km phase curvature', LARGER_APERTURE, WEAK_FOCUS, gauss, '#05776d', '-'),
        ('1 m · prolate pupil, collimated', LARGER_APERTURE, None, prolate, '#705098', '-.'),
    ]
    ranges = np.linspace(50_000., 400_000., 36)
    curves = []
    for name, aperture, focus, field, _, _ in configurations:
        metrics = np.array([measured_metrics(aperture, z, focus, u, weights, field) for z in ranges])
        curves.append(metrics)
        print(name, 'D90 (m) and collected mW per launched watt at 50, 100, 200, 400 km:', metrics[[0, 5, 15, 35]])
        print('  Far-field D90 half-angle (urad):', far_field_half_angle(aperture, focus, u, weights, field))
    larger_gaussian = measured_metrics(1., DESIGN_RANGE, DESIGN_RANGE, u, weights, gauss)
    print('1 m focused Gaussian at 100 km:', larger_gaussian, 'launch 1/e^2 diameter:', 1 / np.sqrt(BETA))
    print('Launch fraction for a clipped ideal Gaussian:', 1. - np.exp(-2 * BETA))
    print('Prolate transmission if made using an absorbing mask from a uniform input:', 2 * (u * weights @ amplitude(u)**2))
    np.testing.assert_allclose(curves[1][5, 0], 2 * c90 * WL * DESIGN_RANGE / (np.pi * BASELINE_APERTURE), atol=1e-9)
    render(amplitude, configurations, ranges, curves)


def render(amplitude, configurations, ranges, curves):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.2), layout='constrained')
    fig.suptitle('Reducing diffraction spread at 4 µm', fontsize=18, fontweight='bold', color='#193443')
    radius = np.linspace(0, 1, 241)
    axes[0].plot(radius, amplitude(radius)**2, color='#05776d', lw=2.3, label='Minimum-$D_{90}$ prolate')
    axes[0].plot(radius, np.exp(-2 * BETA * radius**2), color='#657d91', ls='--', lw=2, label='Tuned Gaussian')
    axes[0].set(xlabel='Radius / clear-aperture radius', ylabel='Launch irradiance / center irradiance',
                title='Pupil illumination')
    axes[0].legend(frameon=False)
    for (name, _, _, _, color, style), metrics in zip(configurations, curves):
        axes[1].plot(ranges / 1000, metrics[:, 0], color=color, ls=style, linewidth=2.3, label=name)
    axes[1].axvline(100, color='#9a9a9a', ls=':', lw=1)
    axes[1].set(xlabel='Propagation distance (km)', ylabel='Centered $D_{90}$ (m)', title='One fixed launch field per curve')
    axes[1].legend(loc='upper left', frameon=False, fontsize=8)
    for ax in axes:
        ax.grid(alpha=.23)
    fig.savefig(Path(__file__).with_name('minimum-d90-beam-benchmark.png'), dpi=180)


if __name__ == '__main__':
    main()
