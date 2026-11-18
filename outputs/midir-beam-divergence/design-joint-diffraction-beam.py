"""Jointly optimize a fixed pupil's 100 km width and far-field divergence."""

from importlib import import_module
from math import factorial
from pathlib import Path

import numpy as np


previous = import_module('design-minimum-d90-beam')
WL = previous.WL
Z = previous.DESIGN_RANGE
K = 2 * np.pi / WL
PREVIOUS_DIAMETER = 0.8467567212104469
PREVIOUS_ANGLE = 5.0125947729015055e-6
ORIGINAL_DIAMETER = 1.21015099
ORIGINAL_ANGLE = 6.660531560677813e-6


def principal(matrix):
    values, vectors = np.linalg.eigh(matrix)
    return values[-1], vectors[:, -1]


def concentration(c, u, weights, order=0):
    transform = previous.finite_hankel(c, u, weights, order)
    return transform @ transform


def build_matrices(diameter_aperture, diameter, angle, u, weights, order=0):
    a = diameter_aperture / 2
    arrival = concentration(K * a * diameter / (2 * Z), u, weights, order)
    angular = concentration(K * a * angle, u, weights, order)
    chirp = np.exp(0.5j * K * a**2 * u**2 / Z)
    return chirp.conj()[:, None] * arrival * chirp[None, :], angular


def balance(arrival, angular):
    """Minimize the spectral bound over mixtures of the two receiver metrics."""
    lo, hi = 0., 1.
    difference = arrival - angular
    for _ in range(29):
        p = (lo + hi) / 2
        upper, pupil = principal(angular + p * difference)
        if np.vdot(pupil, difference @ pupil).real < 0:
            lo = p
        else:
            hi = p
    return upper, pupil, p


def optimum(aperture, u, weights, reference=(ORIGINAL_DIAMETER, ORIGINAL_ANGLE), fixed_limit=None):
    """Shrink both reference widths by one factor, or hold one width fixed."""
    low, high = 0.3, 2.4
    for _ in range(25):
        factor = (low + high) / 2
        targets = [value * factor if fixed_limit != i else value for i, value in enumerate(reference)]
        arrival, angular = build_matrices(aperture, *targets, u, weights)
        upper, pupil, p = balance(arrival, angular)
        if upper < 0.90:
            low = factor
        else:
            high = factor
    amplitude = pupil / np.sqrt(u * weights)
    amplitude /= amplitude[0]
    return targets, amplitude, p, upper


def unrestricted_limit(u, weights):
    """Smallest phase-space product k R alpha attainable at 90% in both disks."""
    low, high = 0., 4.
    for _ in range(45):
        c = (low + high) / 2
        transfer = previous.finite_hankel(c, u, weights)
        top = np.max(abs(np.linalg.eigvalsh(transfer)))
        if top < 0.8:
            low = c
        else:
            high = c
    for order in range(1, 8):
        assert np.max(abs(np.linalg.eigvalsh(previous.finite_hankel(high, u, weights, order)))) < .8
    assert high / 2 * (high / 2)**8 / factorial(8) < .8
    return high


def gaussian_control(aperture, u, weights):
    """Tune Gaussian taper and quadratic phase together on successively refined grids."""
    a = aperture / 2
    phase = K * a**2 / (2 * Z)
    beta_center, curvature_center = 2., 0.5
    beta_steps, curvature_steps = 0.3, 0.05
    root = np.sqrt(u * weights)
    for refinement in range(5):
        beta = (np.linspace(0., 8.4, 29) if refinement == 0 else
                np.unique(np.maximum(0., beta_center + beta_steps * np.arange(-4, 5))))
        curvature = (np.linspace(0., 1., 21) if refinement == 0 else
                     np.unique(np.clip(curvature_center + curvature_steps * np.arange(-4, 5), 0., 1.)))
        b, g = (axis.ravel() for axis in np.meshgrid(beta, curvature))
        fields = root[:, None] * np.exp(-(b[None, :] + 1j * phase * g[None, :]) * u[:, None]**2)
        fields /= np.linalg.norm(fields, axis=0)
        lo, hi = 0.5, 2.
        for _ in range(26):
            f = (lo + hi) / 2
            arrival, angular = build_matrices(aperture, f * ORIGINAL_DIAMETER, f * ORIGINAL_ANGLE, u, weights)
            best = np.minimum((fields.conj() * (arrival @ fields)).sum(axis=0).real,
                              (fields.conj() * (angular @ fields)).sum(axis=0).real)
            index = np.argmax(best)
            if best[index] < 0.9:
                lo = f
            else:
                hi = f
        beta_center, curvature_center = b[index], g[index]
        beta_steps /= 4
        curvature_steps /= 4
    return beta_center, curvature_center, np.exp(-(beta_center + 1j * phase * curvature_center) * u**2)


def report(aperture, u, weights, field):
    values = [previous.measured_metrics(aperture, z, None, u, weights, field) for z in (50e3, 100e3, 200e3, 400e3)]
    alpha = previous.far_field_half_angle(aperture, None, u, weights, field)
    return np.asarray(values), alpha


def validate_modes(aperture, targets, weight, upper, u, w):
    np.testing.assert_allclose(upper, .90, atol=2e-7)
    c = max(K * aperture / 2 * targets[0] / (2 * Z), K * aperture / 2 * targets[1])
    tail_start = 8
    tail = (c / 2 * (c / 2)**tail_start / factorial(tail_start))**2
    while tail >= .1:
        tail_start += 1
        tail *= (c / (2 * tail_start))**2
    other = []
    for order in range(1, tail_start):
        arrival, angular = build_matrices(aperture, *targets, u, w, order)
        other.append(principal(weight * arrival + (1 - weight) * angular)[0])
    print(f'  max upper bound m=1 to {tail_start - 1}:', max(other), f'm>={tail_start}:', tail, flush=True)
    assert max(*other, tail) < upper


def main():
    u, w = previous.optics.sim.nodes(56)
    cmin = unrestricted_limit(u, w)
    minimum_product = 2e6 * cmin / K
    print('Unrestricted minimum kR alpha:', cmin, 'D90 times alpha (m urad):', minimum_product, flush=True)
    sweep = []
    for aperture in (0.65, 1., 1.25, 1.5, 1.75, 2., 2.3, 2.6):
        targets, field, mix, upper = optimum(aperture, u, w)
        print('Balanced aperture', aperture, 'target', targets[0], 1e6 * targets[1], flush=True)
        sweep.append((aperture, targets[0], targets[1] * 1e6))
        if aperture == 2.:
            balanced = field
            balanced_targets = targets
            validate_modes(aperture, targets, mix, upper, u, w)

    # Two other pupils for the same telescope, each prioritizing one metric.
    profiles = [balanced]
    for caps, fixed in (((.605, ORIGINAL_ANGLE), 0), ((ORIGINAL_DIAMETER, 3.33e-6), 1)):
        targets, field, mix, upper = optimum(2., u, w, caps, fixed)
        validate_modes(2., targets, mix, upper, u, w)
        profiles.append(field)

    beta, curvature, gaussian = gaussian_control(2., u, w)
    print('2 m Gaussian control: beta', beta, 'inverse curvature scaled by range', curvature, flush=True)
    profiles.append(gaussian)
    labels = ['Balanced structured pupil', '100 km width priority', 'Far-field angle priority', 'Retuned Gaussian']
    for name, field in zip(labels, profiles):
        stats, alpha = report(2., u, w, field)
        print(name, 'D90 and Rx mW/W at [50, 100, 200, 400] km:', stats.tolist(), 'angle:', alpha, flush=True)

    better_u, better_w = previous.optics.sim.nodes(84)
    better_targets, _, _, _ = optimum(2., better_u, better_w)
    np.testing.assert_allclose(balanced_targets, better_targets, atol=2e-8, rtol=1e-8)
    coeffs = np.polynomial.chebyshev.chebfit(2 * u**2 - 1, balanced, 15)
    bench = np.polynomial.chebyshev.chebval(2 * better_u**2 - 1, coeffs)
    stats, alpha = report(2., better_u, better_w, bench)
    np.testing.assert_allclose([stats[1, 0], alpha * 1e-6], balanced_targets, rtol=1e-6)
    print('Balanced pupil Chebyshev coefficients:')
    for idx, value in enumerate(coeffs):
        print(idx, f'{value.real:+.12g}', f'{value.imag:+.12g}')
    sample_amplitude = np.abs(np.polynomial.chebyshev.chebval(np.linspace(-1., 1., 4001), coeffs))
    mask_efficiency = 2 * (better_u * better_w @ np.abs(bench)**2) / sample_amplitude.max()**2
    print('Ideal transmission of balanced complex mask under uniform illumination:', mask_efficiency, flush=True)
    plot(np.asarray(sweep), u, profiles, labels, minimum_product)


def plot(sweep, u, fields, labels, min_product):
    import matplotlib.pyplot as plt

    colors = ['#087c70', '#94613c', '#5c5096', '#67788b']
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.1), layout='constrained')
    fig.suptitle('Less spread at 100 km and in the far field', color='#193443', weight='bold', fontsize=18)
    widths = np.linspace(0.49, 1.21, 200)
    axes[0].plot(widths, min_product / widths, color='#1a2737', lw=1.7, label='Fixed-beam lower limit')
    axes[0].plot(sweep[:, 1], sweep[:, 2], ':', color=colors[0], lw=1.5)
    axes[0].scatter(PREVIOUS_DIAMETER, PREVIOUS_ANGLE * 1e6, c='#8297a7', s=32, zorder=4)
    axes[0].annotate('Previous 1 m', (PREVIOUS_DIAMETER, PREVIOUS_ANGLE * 1e6), xytext=(8, 5), textcoords='offset points')
    axes[0].set(title='The two width targets trade off', xlabel='100 km $D_{90}$ (m)', ylabel='Far-field half-angle (µrad)')
    _, w = previous.optics.sim.nodes(len(u))
    for label, color, field in zip(labels, colors, fields):
        stats, alpha = report(2., u, w, field)
        axes[0].scatter(stats[1, 0], alpha, c=color, s=28, zorder=5)
        axes[1].plot(u, np.abs(field)**2 / np.abs(field).max()**2, color=color, label=label)
        axes[2].plot(u, np.unwrap(np.angle(field)), color=color, label=label)
    axes[1].set(title='Normalized launch irradiance', xlabel='Radius / aperture radius', ylabel='Fraction of peak irradiance')
    axes[2].set(title='Launch phase', xlabel='Radius / aperture radius', ylabel='Phase relative to center (rad)')
    axes[0].legend(loc='upper right', frameon=False, fontsize=8)
    axes[2].legend(loc='lower left', frameon=False, fontsize=8)
    for axis in axes:
        axis.grid(alpha=.25)
    fig.savefig(Path(__file__).with_name('joint-diffraction-beam-design.png'), dpi=180)


if __name__ == '__main__':
    main()
