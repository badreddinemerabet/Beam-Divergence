"""Design a fixed pupil for bounded pointing error using circular Zernike modes."""

from functools import lru_cache
from math import factorial
from pathlib import Path

import numpy as np


WAVELENGTH = 4e-6
TX_RADIUS = 0.325
RX_RADIUS = 0.15
FOCUS = 100_000.0
D90_CAP = 1.221
SCALE = 2 * np.pi * TX_RADIUS / WAVELENGTH


def bessel(order, x):
    """Power series for J_order over the modest arguments used in this benchmark."""
    term = (x / 2) ** order / float(factorial(order))
    result = term.copy()
    for j in range(1, 42):
        term = term * (-(x / 2) ** 2 / (j * (order + j)))
        result += term
    return result


@lru_cache(maxsize=None)
def radial_nodes(count):
    nodes, weights = np.polynomial.legendre.leggauss(count)
    return (nodes + 1) / 2, weights / 2


def normalization(n, m):
    return np.sqrt((n + 1) * (1 if m == 0 else 2) / np.pi)


def radial_polynomial(n, m, radius):
    result = np.zeros_like(radius)
    for j in range((n - m) // 2 + 1):
        coeff = (-1) ** j * factorial(n - j) / (
            factorial(j) * factorial((n + m) // 2 - j) * factorial((n - m) // 2 - j)
        )
        result += coeff * radius ** (n - 2 * j)
    return result


def disk_nodes(radius, nrad=8, nang=24):
    u, w = radial_nodes(nrad)
    angles = 2 * np.pi * np.arange(nang) / nang
    x = ((radius * u)[:, None] * np.cos(angles)).ravel()
    y = ((radius * u)[:, None] * np.sin(angles)).ravel()
    weights = np.repeat(radius**2 * u * w * (2 * np.pi / nang), nang)
    return x, y, weights


class PupilBasis:
    def __init__(self, degree):
        self.modes = [(n, m, kind) for n in range(degree + 1) for m in range(n % 2, n + 1, 2)
                      for kind in (('cos',) if m == 0 else ('cos', 'sin'))]
        self.parities = np.array([((-1) ** (m + (kind == 'sin')), (-1) ** (kind == 'sin'))
                                  for _, m, kind in self.modes])
        self.even = (self.parities == 1).all(axis=1)
        self.blocks = (self.parities[:, None] == self.parities[None, :]).all(axis=2)

    def pupil(self, x, y):
        u, theta = np.hypot(x, y), np.arctan2(y, x)
        return np.column_stack([
            normalization(n, m) * radial_polynomial(n, m, u)
            * (np.cos(m * theta) if kind == 'cos' else np.sin(m * theta))
            for n, m, kind in self.modes
        ])

    def transfer(self, z, sx, sy, radial_order=22):
        s, theta = np.hypot(sx, sy), np.arctan2(sy, sx)
        radial = {}
        if z == FOCUS:
            for n, m, _ in self.modes:
                if (n, m) not in radial:
                    # J_(n+1)(s)/s has limit 1/2 for n=0 and 0 otherwise.
                    radial[n, m] = (-1) ** ((n - m) // 2) * np.divide(
                        bessel(n + 1, s), s, out=np.full_like(s, 0.5 if n == 0 else 0), where=s != 0
                    )
        else:
            u, weights = radial_nodes(radial_order)
            defocus = np.exp(0.5j * SCALE * TX_RADIUS * (1 / z - 1 / FOCUS) * u**2)
            argument = s[:, None] * u
            for m in sorted({m for _, m, _ in self.modes}):
                orders = sorted({n for n, order, _ in self.modes if order == m})
                polynomials = np.column_stack([radial_polynomial(n, m, u) for n in orders])
                values = bessel(m, argument) @ (u[:, None] * weights[:, None] * defocus[:, None] * polynomials)
                radial.update({(n, m): values[:, i] for i, n in enumerate(orders)})
        return np.column_stack([
            normalization(n, m) * (-1j) ** m * radial[n, m]
            * (np.cos(m * theta) if kind == 'cos' else np.sin(m * theta))
            for n, m, kind in self.modes
        ])

    def receiver_matrix(self, z, angle_x=0., angle_y=0., radius=RX_RADIUS, nrad=8, nang=24):
        x, y, w = disk_nodes(SCALE * radius / z, nrad, nang)
        wave = self.transfer(z, x + SCALE * angle_x, y + SCALE * angle_y)
        return wave.conj().T @ (w[:, None] * wave)


def energy(coefficients, matrix):
    return np.einsum('...i,ij,...j->...', coefficients.conj(), matrix, coefficients).real


def design_pupil(edge, width_constraint):
    """Minimize a spectral upper bound and recover its top eigenvector."""
    def top(multiplier):
        values, vectors = np.linalg.eigh(edge + multiplier * width_constraint)
        return values[-1], vectors[:, -1]

    upper, pupil = top(0.)
    if energy(pupil, width_constraint) >= 0:
        return pupil, upper, 0.
    lo, hi = 0., 1.
    while energy(top(hi)[1], width_constraint) < 0:
        hi *= 2
        if hi > 128:
            raise RuntimeError('The diameter constraint appears infeasible in this basis.')
    for _ in range(45):
        mid = (lo + hi) / 2
        if energy(top(mid)[1], width_constraint) >= 0:
            hi = mid
        else:
            lo = mid
    upper, pupil = top(hi)
    return pupil * np.exp(-1j * np.angle(pupil[0])), upper, hi


def gaussian_projector(basis):
    x, y, weights = disk_nodes(1., 16, 48)
    weighted_modes = basis.pupil(x, y) * weights[:, None]

    def gaussian(beta_x, beta_y):
        bx, by = np.asarray(beta_x)[..., None], np.asarray(beta_y)[..., None]
        field = np.exp(-bx * x**2 - by * y**2)
        norm = np.sqrt(np.abs(field)**2 @ weights)[..., None]
        return (field / norm) @ weighted_modes

    return gaussian


def best_gaussian(gaussian, receiver_matrices, width, elliptical):
    # Successively refine a grid over the two taper coefficients and the
    # two residual quadratic phase coefficients. A fixed off-axis tilt is
    # excluded by the common centered and reflection-symmetric beam convention.
    bounds = np.array([[0., 6.], [0., 6.], [-2.4, 2.4], [-2.4, 2.4]])
    center = np.array([1., 1., 0., 0.])
    steps = np.array([0.375, 0.375, 0.4, 0.4])
    best = None
    for i in range(5):
        if i == 0:
            axes = [np.arange(low, high + step / 2, step) for (low, high), step in zip(bounds, steps)]
        else:
            axes = [np.unique(np.clip(value + np.arange(-4, 5) * step, low, high))
                    for value, step, (low, high) in zip(center, steps, bounds)]
        if elliptical:
            parameters = np.array(np.meshgrid(*axes)).reshape(4, -1).T
        else:
            taper, phase = np.meshgrid(axes[0], axes[2])
            parameters = np.column_stack([taper.ravel(), taper.ravel(), phase.ravel(), phase.ravel()])
        for batch in np.array_split(parameters, max(1, len(parameters) // 256)):
            bx, by, px, py = batch.T
            candidates = gaussian(bx + 1j * px, by + 1j * py)
            captures = np.min([energy(candidates, matrix) for matrix in receiver_matrices], axis=0)
            captures[energy(candidates, width) < 0.900000001] = -np.inf
            k = np.argmax(captures)
            if np.isfinite(captures[k]) and (best is None or captures[k] > best[0]):
                best = (captures[k], batch[k], candidates[k])
                center = batch[k]
        steps /= 3
    return best


def diameter(basis, coefficients):
    low, high = 0., 3.8
    if energy(coefficients, basis.receiver_matrix(FOCUS, radius=high / 2)) < 0.9:
        raise ValueError('D90 exceeds the range of the Bessel series benchmark.')
    for _ in range(28):
        trial = (low + high) / 2
        if energy(coefficients, basis.receiver_matrix(FOCUS, radius=trial / 2)) < 0.9:
            low = trial
        else:
            high = trial
    return high


def offset_scan(basis, coefficients, z, x_angles, y_angles, nrad=7, nang=20):
    """Integrate a circular receiver over every offset pair on a grid."""
    dx, dy, w = disk_nodes(SCALE * RX_RADIUS / z, nrad, nang)
    x, y = np.meshgrid(x_angles, y_angles, indexing='xy')
    centers = np.column_stack((x.ravel(), y.ravel())) * SCALE * 1e-6
    powers = []
    for batch in np.array_split(centers, max(1, int(np.ceil(len(centers) / 24)))):
        sx = (batch[:, 0, None] + dx).ravel()
        sy = (batch[:, 1, None] + dy).ravel()
        field = basis.transfer(z, sx, sy) @ coefficients.T
        power = np.sum(np.abs(field.reshape(len(batch), len(w), -1))**2 * w[None, :, None], axis=1)
        powers.append(power)
    return np.vstack(powers).reshape(len(y_angles), len(x_angles), -1)


def construct(basis, max_x, max_y, max_range, diameter_cap=D90_CAP):
    width = basis.receiver_matrix(FOCUS, radius=diameter_cap / 2, nrad=16, nang=48)
    corner = basis.receiver_matrix(max_range, max_x * 1e-6, max_y * 1e-6, nrad=12, nang=32)
    # Averaging over the four reflected corners cancels cross-parity blocks.
    corner *= basis.blocks
    wave, upper_bound, multiplier = design_pupil(corner, width - 0.9 * np.eye(len(basis.modes)))
    return wave, upper_bound, multiplier, width, corner


def add_interior_constraint(basis, corner, width, middle):
    h = width - 0.9 * np.eye(len(basis.modes))
    difference = corner - middle
    lo, hi = 0., 1.
    for _ in range(33):
        alpha = (lo + hi) / 2
        wave, upper, mu = design_pupil(middle + alpha * difference, h)
        if energy(wave, difference) < 0:
            lo = alpha
        else:
            hi = alpha
    return wave, upper, mu, alpha


NAMES = ('Previous tuned Gaussian', 'Retuned circular Gaussian', 'Retuned elliptical Gaussian',
         'Structured beam')
COLORS = ('#8493a1', '#996539', '#3966a1', '#0d7c70')


def check_transform(basis, wave):
    ux, uy, w = disk_nodes(1., 28, 120)
    values = basis.pupil(ux, uy) @ wave
    np.testing.assert_allclose(w @ np.abs(values)**2, 1., atol=2e-11)
    sx = np.array([0., 0.5, 2.3, 4.8, 6.2])
    sy = np.array([0., -0.3, 0.7, 2.5, -0.4])
    for z in (90_000., FOCUS, 110_000.):
        angle = 0.5 * SCALE * TX_RADIUS * (1 / z - 1 / FOCUS) * (ux**2 + uy**2)
        integrand = np.exp(1j * (angle - sx[:, None] * ux - sy[:, None] * uy))
        direct = integrand @ (w * values) / (2 * np.pi)
        np.testing.assert_allclose(basis.transfer(z, sx, sy) @ wave, direct, atol=2e-12)
    s = SCALE * RX_RADIUS / FOCUS
    airy = 1 - bessel(0, np.array(s))**2 - bessel(1, np.array(s))**2
    np.testing.assert_allclose(basis.receiver_matrix(FOCUS)[0, 0].real, airy, atol=2e-13)


def benchmark(basis, limit_x, cap):
    wave, upper, mu, width, corner = construct(basis, limit_x, 1., 110_000., cap)
    active = [corner]
    x_dense = np.linspace(0, limit_x, 201)
    alpha, interior_x = 1., None
    for _ in range(6):
        powers = offset_scan(basis, wave[None, :], 110_000., x_dense, [1.]).ravel()
        j = powers.argmin()
        if abs(powers[j] - upper) < 2e-8:
            break
        interior_x = x_dense[j]
        middle = basis.receiver_matrix(110_000., interior_x * 1e-6, 1e-6) * basis.blocks
        active = [corner, middle]
        wave, upper, mu, alpha = add_interior_constraint(basis, corner, width, middle)
    assert np.linalg.norm(wave[basis.even]) > 1 - 1e-10
    check_transform(basis, wave)
    gaussian = gaussian_projector(basis)
    circular = best_gaussian(gaussian, active, width, False)
    elliptical = best_gaussian(gaussian, active, width, True)
    profiles = np.stack((gaussian(0.8730276117, 0.8730276117), circular[2], elliptical[2], wave))
    diameters = [diameter(basis, profile) for profile in profiles]
    print(f'D90 cap {cap} m, pointing limit {limit_x} urad', flush=True)
    print('certificate (mW/W)', 1000 * upper, 'mu', mu, 'edge weight', alpha, 'interior x', interior_x, flush=True)
    print('Gaussian parameters', circular[1], elliptical[1],
          'Gaussian projected norms', np.linalg.norm(profiles[:3], axis=1), flush=True)

    x = np.unique(np.append(np.linspace(0, limit_x, 101), interior_x)) if interior_x is not None else np.linspace(0, limit_x, 101)
    y = np.linspace(0, 1., 5)
    ranges = np.linspace(90_000., 110_000., 5)
    results = 1000 * np.array([offset_scan(basis, profiles, z, x, y) for z in ranges])
    check = results[-1, -1, -1] / 1000
    better_quad = basis.receiver_matrix(110_000., limit_x * 1e-6, 1e-6, nrad=18, nang=56)
    np.testing.assert_allclose(check, energy(profiles, better_quad), atol=2e-11)
    for i, name in enumerate(NAMES):
        index = np.unravel_index(results[..., i].argmin(), results[..., i].shape)
        print(f'{name}: D90={diameters[i]:.6f} m, centered={results[2, 0, 0, i]:.6f}, '
              f'floor={results[..., i].min():.6f} mW/W at {(ranges[index[0]], x[index[2]], y[index[1]])}', flush=True)
    print('Modes with |coefficient| > 0.0001', flush=True)
    for mode, coefficient in zip(basis.modes, wave):
        if abs(coefficient) > 0.0001:
            print(mode, f'{coefficient.real:+.10f}{coefficient.imag:+.10f}j', flush=True)
    return profiles, x, results


def plot(basis, main, compact):
    import matplotlib

    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    profiles, x, results = main
    _, x_compact, powers_compact = compact
    figure, axes = plt.subplots(2, 2, figsize=(12.6, 8.3), layout='constrained')
    figure.suptitle('Pointing-tolerant structured beam for a 100 km mid-IR link', x=0.04, ha='left',
                    color='#193443', fontsize=21, weight='bold')
    for axis, xs, powers, caption in ((axes[0, 0], x_compact, powers_compact, 'Compact design · D₉₀ ≤ 1.221 m'),
                                      (axes[0, 1], x, results, 'Extended pointing window · D₉₀ ≤ 1.500 m')):
        for i, (name, color) in enumerate(zip(NAMES, COLORS)):
            axis.semilogy(xs, powers[-1, -1, :, i], color=color, linewidth=2.3,
                          linestyle=('--' if i < 3 else '-'), label=name)
        axis.set(title=caption, xlabel='Horizontal pointing error (µrad)', ylabel='Collected power (mW/W launched)')
        axis.grid(alpha=0.25, which='both')
    axes[0, 0].legend(loc='lower left', frameon=False, fontsize=8)

    pixels = np.linspace(-1., 1., 221)
    gx, gy = np.meshgrid(pixels, pixels)
    inside = gx**2 + gy**2 <= 1
    field = basis.pupil(gx[inside], gy[inside]) @ profiles[-1]
    intensity = np.full_like(gx, np.nan)
    intensity[inside] = np.abs(field / np.abs(field).max())**2
    entrance = axes[1, 0].imshow(intensity, origin='lower', extent=(-32.5, 32.5, -32.5, 32.5),
                                 cmap='viridis', vmin=0, vmax=1)
    axes[1, 0].set(title='Extended design · launch irradiance', xlabel='Horizontal (cm)', ylabel='Vertical (cm)')
    figure.colorbar(entrance, ax=axes[1, 0], shrink=0.9, label='Fraction of peak irradiance')

    z = 110_000.
    gx, gy = np.meshgrid(np.linspace(-1.4, 1.4, 221), np.linspace(-0.82, 0.82, 181))
    arrival = basis.transfer(z, SCALE / z * gx.ravel(), SCALE / z * gy.ravel()) @ profiles[-1]
    physical = np.abs(arrival.reshape(gx.shape) * SCALE / z)**2
    beam = axes[1, 1].imshow(physical, origin='lower', extent=(-1.4, 1.4, -0.82, 0.82),
                             cmap='magma', norm=LogNorm(vmin=0.005, vmax=3))
    for error, color in ((0., '#80f1fc'), (8.65, 'white'), (10., '#71d9aa')):
        y = 0. if error == 0. else z * 1e-6
        aperture = plt.Circle((z * error * 1e-6, y), RX_RADIUS, fill=False, color=color, linestyle='--', linewidth=1.4)
        axes[1, 1].add_patch(aperture)
    axes[1, 1].set(title='Extended design · 110 km arrival and receiver positions',
                   xlabel='Horizontal (m)', ylabel='Vertical (m)')
    figure.colorbar(beam, ax=axes[1, 1], shrink=0.9, label='Irradiance (W/m² for 1 W launched)')
    out = Path(__file__).with_name('pointing-tolerant-beam-benchmark.png')
    figure.savefig(out, dpi=180)
    print(out, flush=True)


if __name__ == '__main__':
    design_basis = PupilBasis(10)
    compact = benchmark(design_basis, 8., D90_CAP)
    extended = benchmark(design_basis, 10., 1.5)
    plot(design_basis, extended, compact)
