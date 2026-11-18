"""Screen direct 4 µm transmitter pupils for power in the weakest channel states."""

from dataclasses import dataclass
from functools import lru_cache
from importlib import import_module
from math import factorial
from pathlib import Path

import numpy as np


optics = import_module('design-pointing-tolerant-beam')
limits = import_module('design-minimum-d90-beam')
WAVELENGTH = 4e-6
TX_RADIUS = .50
RX_RADIUS = .15
DISTANCE = 500_000.
WAVENUMBER = 2 * np.pi / WAVELENGTH
SCALE = WAVENUMBER * TX_RADIUS / DISTANCE
SMALL_DISK_FACTOR = (SCALE * RX_RADIUS / 2.)**2
BOTTOM_FRACTION = .10
CONCENTRATION = .90
WIDTH_FACTOR = 1.15
BUDGET_FACTORS = (1.01, 1.04, 1.075, 1.11, WIDTH_FACTOR, 1.20, 1.25)
GAUSSIAN_KEY = 'Tuned Gaussian'
SINGLE_KEY = 'Optimized single'
MIX_KEY = 'Three-pattern mixture'
SHARED_WIDTH_FACTOR = 1.145


@dataclass
class Pupils:
    points: np.ndarray
    weights: np.ndarray
    basis: np.ndarray
    order: tuple


def bracket_root(function, target, low, high, iterations=35):
    if not function(low) <= target <= function(high):
        raise ValueError('Target is outside the integration bracket')
    for _ in range(iterations):
        center = (low + high) / 2
        if function(center) < target:
            low = center
        else:
            high = center
    return (low + high) / 2


def pupils(radial_nodes, angles, maximum_order):
    radius, weights = optics.radial_nodes(radial_nodes)
    theta = 2 * np.pi * np.arange(angles) / angles
    measures = np.broadcast_to((2. / angles * radius * weights)[:, None], (radial_nodes, angles)).ravel()
    coords = np.stack([np.outer(radius, np.cos(theta)).ravel(), np.outer(radius, np.sin(theta)).ravel()], axis=1)
    basis, order = [], []
    for degree in range(maximum_order + 1):
        for harmonic in range(degree % 2, degree + 1, 2):
            profile = optics.radial_polynomial(degree, harmonic, radius)
            multiplier = np.sqrt((degree + 1) * (1 if harmonic == 0 else 2))
            for parity in (('c',) if harmonic == 0 else ('c', 's')):
                angular = (np.cos if parity == 'c' else np.sin)(harmonic * theta)
                basis.append(multiplier * np.outer(profile, angular).ravel())
                order.append((degree, harmonic, parity))
    basis = np.stack(basis, axis=1)
    np.testing.assert_allclose(basis.T @ (measures[:, None] * basis), np.eye(len(order)), atol=6e-13, rtol=0.)
    return Pupils(coords, measures, basis, tuple(order))


def disk_quadrature(radial_nodes, angles):
    radius, weights = optics.radial_nodes(radial_nodes)
    theta = (2 * np.pi / angles) * (np.arange(angles) + .25)
    coords = np.stack([np.outer(radius, np.cos(theta)).ravel(), np.outer(radius, np.sin(theta)).ravel()], axis=1)
    weights = np.repeat(2. / angles * radius * weights, angles)
    return coords, weights


def focus_matrix(pupil, bandwidth, launch_chirp=0.):
    return finite_disk(pupil.order, float(bandwidth), float(launch_chirp))


def bench_dimensions():
    scale = np.sqrt(10 / DISTANCE)
    return 2 * TX_RADIUS * scale, 2 * RX_RADIUS * scale


def retained_mode_bound(bandwidth):
    first, second, _ = modal_spectrum(bandwidth)
    return max(0., (CONCENTRATION - second) / (first - second))


def spectrum_report(minimum):
    factors = np.unique(np.r_[np.linspace(1., 1.32, 61), WIDTH_FACTOR])
    bounds = np.array([retained_mode_bound(factor * minimum) for factor in factors])
    return factors, bounds


@lru_cache(maxsize=256)
def finite_disk(order, bandwidth, launch_chirp):
    radius, weights = optics.radial_nodes(48)
    weighted_radius = 2 * radius * weights
    argument = bandwidth * radius
    patterns = []
    kernels = {}
    for degree, harmonic, _ in order:
        if launch_chirp == 0.:
            sign = (-1)**((degree - harmonic) // 2)
            field = 2 * sign * np.sqrt(degree + 1) * optics.bessel(degree + 1, argument) / argument
        else:
            if harmonic not in kernels:
                kernels[harmonic] = optics.bessel(harmonic, np.outer(argument, radius))
            envelope = np.sqrt(degree + 1) * optics.radial_polynomial(degree, harmonic, radius)
            field = kernels[harmonic] @ (weighted_radius * envelope * np.exp(1j * launch_chirp * radius**2))
        patterns.append(field)
    fields = np.stack(patterns, axis=1)
    same_mode = np.array([[left[1:] == right[1:] for right in order] for left in order])
    return bandwidth**2 / 4 * (fields.conj().T @ (weighted_radius[:, None] * fields)) * same_mode


def modal_spectrum(bandwidth):
    radius, weights = optics.radial_nodes(74)
    extrema = []
    for harmonic in range(7):
        strengths = abs(np.linalg.eigvalsh(limits.finite_hankel(bandwidth, radius, weights, harmonic)))**2
        extrema.extend(np.tile(np.sort(strengths)[-3:], 2 if harmonic > 0 else 1))
    top = np.sort(extrema)[-3:][::-1]
    high_order_bound = (bandwidth / 2 * (bandwidth / 2)**7 / factorial(7))**2
    assert high_order_bound < top[-1]
    return top


def components(pupil):
    strengths = {(1, 1): .84, (2, 0): .63, (2, 2): .66, (3, 1): .40, (3, 3): .39, (4, 0): .34}
    return np.array([strengths.get((degree, harmonic), 0.) for degree, harmonic, _ in pupil.order])


def phase_weights(pupil, count, strength, seed, profile='nominal'):
    strengths = strength * components(pupil)
    if profile == 'tilt corrected':
        strengths[[degree == 1 for degree, _, _ in pupil.order]] *= .5
    elif profile == 'more high order':
        strengths[[degree >= 3 for degree, _, _ in pupil.order]] *= 1.5
    elif profile != 'nominal':
        raise ValueError(profile)
    return np.random.default_rng(seed).normal(size=(count, len(strengths))) * strengths


def receive_operator(pupil, radius_count=3, angles=12):
    disk, weights = disk_quadrature(radius_count, angles)
    transfer = np.exp(-1j * SCALE * RX_RADIUS * (pupil.points @ disk.T))
    return transfer, weights


def spatial_fields(pupil, screens, launch, transfer, phases_on_grid=False):
    phases = np.exp(1j * (screens if phases_on_grid else screens @ pupil.basis.T)) * pupil.weights
    combined = (transfer[:, :, None] * launch[:, None, :]).reshape(len(pupil.weights), -1)
    return (phases @ combined).reshape(len(screens), transfer.shape[1], launch.shape[1])


def channel_matrices(pupil, screens, blocks=256):
    transfer, weights = receive_operator(pupil, radius_count=2, angles=8)
    matrices = []
    for start in range(0, len(screens), blocks):
        wave = spatial_fields(pupil, screens[start:start + blocks], pupil.basis, transfer)
        matrices.append(wave.conj().transpose(0, 2, 1) @ (weights[None, :, None] * wave))
    return np.concatenate(matrices)


def expected_power(channels, covariance):
    return (channels.reshape(len(channels), -1) @ covariance.T.reshape(-1)).real


def lower_tail(values, fraction=BOTTOM_FRACTION):
    count = max(1, int(round(fraction * len(values))))
    return np.partition(values, count - 1)[:count].mean()


def candidate_statistics(pupil, screens, controls, blocks=256, radius_count=3, angles=12, phases_on_grid=False):
    transfer, weights = receive_operator(pupil, radius_count, angles)
    fields = np.column_stack([mode for modes, _ in controls.values() for mode in modes.T])
    all_powers = []
    for start in range(0, len(screens), blocks):
        arrival = spatial_fields(pupil, screens[start:start + blocks], fields, transfer, phases_on_grid=phases_on_grid)
        all_powers.append(SMALL_DISK_FACTOR * np.einsum('r,nrk->nk', weights, abs(arrival)**2))
    all_powers = np.concatenate(all_powers, axis=0)
    outcomes, column = {}, 0
    for name, (_, fractions) in controls.items():
        outcomes[name] = all_powers[:, column:column + len(fractions)] @ fractions
        column += len(fractions)
    return outcomes


def gaussian(pupil, taper, defocus=0.):
    radius_squared = np.sum(pupil.points**2, axis=1)
    field = np.exp(-(taper + 1j * defocus) * radius_squared)
    return field / np.sqrt(np.dot(pupil.weights, abs(field)**2))


def psd_trace_projection(matrix):
    values, vectors = np.linalg.eigh(matrix)
    ranked = values[::-1]
    shifts = (np.cumsum(ranked) - 1.) / np.arange(1, len(ranked) + 1)
    shift = shifts[np.flatnonzero(ranked > shifts)[-1]]
    return (vectors * np.maximum(values - shift, 0.)) @ vectors.conj().T


def concentration_repair(candidate, disk, top):
    concentration = np.trace(candidate @ disk).real
    if concentration >= CONCENTRATION:
        return candidate
    ratio = (CONCENTRATION - concentration) / (np.trace(top @ disk).real - concentration)
    return (1 - ratio) * candidate + ratio * top


def solve_covariance(channels, disk, steps=180):
    tail_count = max(1, int(round(BOTTOM_FRACTION * len(channels))))
    _, disk_modes = np.linalg.eigh(disk)
    strongest = disk_modes[:, -1]
    top = np.outer(strongest, strongest)
    disk_row = disk.T.ravel()

    def disk_value(point):
        return np.dot(point.ravel(), disk_row).real

    def project(point):
        projected = psd_trace_projection(point)
        if disk_value(projected) >= CONCENTRATION:
            return projected
        low, high = 0., .02
        while disk_value(psd_trace_projection(point + high * disk)) < CONCENTRATION:
            high *= 2
        for _ in range(18):
            middle = (low + high) / 2.
            projected = psd_trace_projection(point + middle * disk)
            if disk_value(projected) < CONCENTRATION:
                low = middle
            else:
                high = middle
        return psd_trace_projection(point + high * disk)

    estimate = top.copy()
    best = estimate, lower_tail(expected_power(channels, estimate))
    running = np.zeros_like(estimate)
    for step in range(steps):
        scores = expected_power(channels, estimate)
        tail = np.argpartition(scores, tail_count - 1)[:tail_count]
        gradient = channels[tail].mean(axis=0)
        estimate = project(estimate + .60 / (1 + .075 * step)**.65 * gradient)
        running += estimate
        if (step + 1) % 6 == 0:
            average = running / (step + 1)
            for candidate in (estimate, average):
                score = lower_tail(expected_power(channels, candidate))
                if score > best[1]:
                    best = candidate, score
    return best


def components_of(covariance, max_rank=None):
    values, vectors = np.linalg.eigh(covariance)
    ranking = np.flatnonzero(values > 2e-7)[::-1]
    if max_rank is not None:
        ranking = ranking[:max_rank]
    fractions = values[ranking] / values[ranking].sum()
    return vectors[:, ranking], fractions


def discrete_width(state, pupil, launch_chirp=0.):
    transfer = lambda bandwidth: float(np.trace(focus_matrix(pupil, bandwidth, launch_chirp) @ state).real)
    return 2 * bracket_root(transfer, CONCENTRATION, 2., 10.) / SCALE


def gaussian_width(taper, launch_chirp):
    radius, weights = optics.radial_nodes(70)
    field = np.sqrt(radius * weights) * np.exp((-taper + 1j * launch_chirp) * radius**2)
    field /= np.linalg.norm(field)
    transfer = lambda bandwidth: np.linalg.norm(limits.finite_hankel(bandwidth, radius, weights) @ field)**2
    return 2 * bracket_root(transfer, CONCENTRATION, 2., 10.) / SCALE


def small_gaussian_sweep(pupil, screens, target_width, fine=True, angle_chirp=None):
    sample_bandwidth = SCALE * target_width / 2
    approximate = limits.optics.sim
    radial_nodes, radial_weights = approximate.nodes(70)
    root = np.sqrt(radial_nodes * radial_weights)
    operator = limits.finite_hankel(sample_bandwidth, radial_nodes, radial_weights)
    squared_radius = np.sum(pupil.points**2, axis=1)
    maximum_phase = WAVENUMBER * TX_RADIUS**2 / (2 * DISTANCE)
    sweep = [(taper, focus) for taper in np.arange(0., 4.01, .025)
             for focus in np.unique(np.r_[np.linspace(-.75, .75, 31), -maximum_phase / 2., 0.])]
    tapers, phases = np.array(sweep).T
    pupil_fields = root[:, None] * np.exp(-radial_nodes[:, None]**2 * (tapers + 1j * phases))
    pupil_fields /= np.linalg.norm(pupil_fields, axis=0)
    feasible = np.sum(abs(operator @ pupil_fields)**2, axis=0) >= CONCENTRATION
    if angle_chirp is not None:
        angular_fields = pupil_fields * np.exp(1j * angle_chirp * radial_nodes[:, None]**2)
        feasible &= np.sum(abs(operator @ angular_fields)**2, axis=0) >= CONCENTRATION
    if not np.any(feasible):
        return None
    taper, phase = tapers[feasible], phases[feasible]
    launch = np.exp(-squared_radius[:, None] * (taper + 1j * phase))
    launch /= np.sqrt(pupil.weights @ abs(launch)**2)
    screen_factor = np.exp(1j * (screens @ pupil.basis.T)) * pupil.weights
    near_axis = abs(screen_factor @ launch)**2
    merits = np.array([lower_tail(column) for column in near_axis.T])
    if not fine:
        index = np.argmax(merits)
        return float(taper[index]), float(phase[index])
    candidates = np.argsort(merits)[-10:]
    resolved = {str(number): (launch[:, [number]], np.ones(1)) for number in candidates}
    exact = candidate_statistics(pupil, screens, resolved, radius_count=2, angles=8)
    index = max(candidates, key=lambda number: lower_tail(exact[str(number)]))
    return float(taper[index]), float(phase[index])


def dual_bound(channels, disk, outcome):
    tail_count = max(1, int(round(BOTTOM_FRACTION * len(outcome))))
    weakest = np.argpartition(outcome, tail_count - 1)[:tail_count]
    matrix = channels[weakest].mean(axis=0)
    identity = np.eye(len(disk))

    def at(multiplier):
        value, vectors = np.linalg.eigh(matrix + multiplier * (disk - CONCENTRATION * identity))
        gradient = np.vdot(vectors[:, -1], disk @ vectors[:, -1]).real - CONCENTRATION
        return value[-1], gradient

    if at(0.)[1] >= 0:
        return at(0.)[0]
    low, high = 0., .05
    while at(high)[1] < 0:
        high *= 2
    for _ in range(30):
        center = (low + high) / 2
        if at(center)[1] < 0:
            low = center
        else:
            high = center
    return at((low + high) / 2)[0]


def solve_pure(channels, disk, seeds, width_guard=3e-7, iterations=150):
    target = CONCENTRATION + width_guard
    tail_count = max(1, int(round(BOTTOM_FRACTION * len(channels))))
    eigenvalues, basis = np.linalg.eigh(disk)
    basis = basis[:, ::-1]
    stretches = np.sqrt((eigenvalues[-1] - target) / (eigenvalues[-1] - eigenvalues[-2::-1]))
    channels_flat = channels.reshape(len(channels), -1)

    def project(point):
        return point / max(1., np.linalg.norm(point))

    def score(point, gradient=False):
        offset = stretches * point
        dominant = np.sqrt(1 - np.vdot(offset, offset).real)
        field = basis @ np.r_[dominant, offset]
        powers = (channels_flat @ np.outer(field.conj(), field).ravel()).real
        lower = np.argpartition(powers, tail_count - 1)[:tail_count]
        tail = powers[lower].mean()
        if gradient:
            derivative = basis.conj().T @ (channels[lower].mean(axis=0) @ field)
            return tail, field, 2 * stretches * (derivative[1:] - derivative[0].real * offset / dominant)
        return tail, field

    highest, best = -1., None
    for seed in seeds:
        coefficients = basis.conj().T @ seed / np.linalg.norm(seed)
        point = project(coefficients[1:] * np.exp(-1j * np.angle(coefficients[0])) / stretches + 0j)
        momentum, second = np.zeros_like(point), np.zeros_like(point.real)
        for iteration in range(1, iterations + 1):
            value, field, gradient = score(point, gradient=True)
            if highest < value:
                highest, best = value, field
            momentum = .87 * momentum + .13 * gradient
            second = .965 * second + .035 * abs(gradient)**2
            step = .040 / (1 + (iteration / 40)**1.2)
            point = project(point + step * (momentum / (1 - .87**iteration)) /
                            (np.sqrt(second / (1 - .965**iteration)) + 1e-7))
    return np.outer(best, best.conj()), highest


def truncated_mixture(covariance, disk, top, max_rank):
    modes, fractions = components_of(covariance, max_rank)
    candidate = (modes * fractions) @ modes.conj().T
    return concentration_repair(candidate, disk, top)


def symmetric_mixture(pupil, side_power=.155):
    radial_pairs = [(0, .920), (2, -.387), (4, .050)]
    odd_pairs = [(1, .904), (3, -.419), (5, .058)]
    mode_vectors = np.zeros((len(pupil.order), 3))
    for degree, value in radial_pairs:
        mode_vectors[pupil.order.index((degree, 0, 'c')), 0] = value
    for degree, value in odd_pairs:
        mode_vectors[pupil.order.index((degree, 1, 'c')), 1] = value
        mode_vectors[pupil.order.index((degree, 1, 's')), 2] = value
    mode_vectors /= np.linalg.norm(mode_vectors, axis=0)
    powers = np.array([1 - side_power, side_power / 2, side_power / 2])
    return (mode_vectors * powers) @ mode_vectors.T


def equal_dwell_fields(pupil, covariance):
    vectors, weights = components_of(covariance)
    assert len(weights) == 3
    mixer = np.exp(2j * np.pi / 3 * np.outer(np.arange(3), np.arange(3)))
    pupils = vectors @ (np.sqrt(weights)[:, None] * mixer)
    np.testing.assert_allclose(pupils @ pupils.conj().T / 3, covariance, atol=4e-7, rtol=0)
    np.testing.assert_allclose(np.sum(abs(pupils)**2, axis=0), np.ones(3), atol=1e-11, rtol=0)
    return pupil.basis @ pupils, np.ones(3) / 3


def schell_models(pupil, channels, phase_edge, plane_width):
    direction, weights = np.polynomial.hermite.hermgauss(9)
    shifts = np.stack(np.meshgrid(direction, direction), axis=-1).reshape(-1, 2) * np.sqrt(2.)
    ray_weights = np.outer(weights, weights).ravel() / np.pi
    position_phase = pupil.points @ shifts.T
    projection = pupil.basis.T * pupil.weights
    fitters = []
    bandwidth = plane_width / 2 * SCALE
    defocus_grid = (-.20, -.10, 0., .10, .20)
    for offset in defocus_grid:
        launch_focus = phase_edge / 2. + offset
        angular_disk = focus_matrix(pupil, bandwidth, launch_focus - phase_edge)
        arrival_disk = focus_matrix(pupil, bandwidth, launch_focus)
        for taper in np.linspace(.65, 2.55, 20):
            base = gaussian(pupil, taper)
            for tilt in np.linspace(0., 1.2, 25):
                fields = base[:, None] * np.exp(1j * tilt * position_phase)
                projected = projection @ fields
                covariance = ((projected * ray_weights) @ projected.conj().T).real
                if min(np.trace(covariance @ arrival_disk).real,
                       np.trace(covariance @ angular_disk).real) >= CONCENTRATION:
                    fitters.append((covariance, taper, tilt, launch_focus))
    ch_flat = channels.reshape(len(channels), -1)
    nominal_phase = np.sum(pupil.points**2, axis=1)
    focused_fitters = []
    for launch_focus in (phase_edge / 2. + np.array(defocus_grid)):
        select = [index for index, item in enumerate(fitters) if item[-1] == launch_focus]
        screens = np.exp(1j * launch_focus * nominal_phase)
        transfer = pupil.basis.T @ ((pupil.weights * screens)[:, None] * pupil.basis)
        projects = np.asarray([transfer @ fitters[index][0] @ transfer.conj().T for index in select])
        flat_modes = projects.transpose(0, 2, 1).reshape(len(select), -1)
        estimate = (ch_flat @ flat_modes.T).real
        tails = [lower_tail(column) for column in estimate.T]
        focused_fitters.extend([(power, fitters[index]) for power, index in zip(tails, select)])
    best = sorted(focused_fitters, key=lambda item: item[0], reverse=True)[:5]
    return [item[1][1:] for item in best], ray_weights, shifts


def sharpened_design(design, verification, baseline_width, phase_edge, channels, training, holdout):
    half_chirp = phase_edge / 2
    limit = focus_matrix(design, baseline_width / 2 * SCALE, half_chirp).real
    phase_factor = np.exp(1j * half_chirp * np.sum(verification.points**2, axis=1))
    covariance = symmetric_mixture(design, .145)
    assert np.trace(limit @ covariance).real >= CONCENTRATION
    patterns, weights = equal_dwell_fields(verification, covariance)
    controls = {'Compact mixture': (phase_factor[:, None] * patterns, weights)}

    gaussian_settings = small_gaussian_sweep(design, training, baseline_width, angle_chirp=-phase_edge)
    controls['Same-cap Gaussian'] = (gaussian(verification, *gaussian_settings)[:, None], np.ones(1))
    centered_coefficients = components_of(covariance)[0]
    rotated = np.exp(1j * half_chirp * np.sum(design.points**2, axis=1))
    transform = design.basis.T @ ((design.weights * rotated)[:, None] * design.basis)
    inverse = np.linalg.inv(transform)
    half_range_channels = transform.conj().T @ channels @ transform
    same_size_seeds = [*centered_coefficients.T, *[centered_coefficients @ np.exp(2j * np.pi / 3 *
                       state * np.arange(3)) for state in (1., 2.)]]
    same_size_seeds.append(inverse @ (design.basis.T @ (design.weights * gaussian(design, *gaussian_settings))))
    single_widths = []
    for guard in (2e-7, .002, .005):
        single, _ = solve_pure(half_range_channels, limit, same_size_seeds, width_guard=guard, iterations=120)
        widths = tuple(discrete_width(single, design, chirp) for chirp in (half_chirp, -half_chirp))
        if max(widths) <= baseline_width:
            single_modes, single_weights = components_of(single)
            controls['Same-cap optimized single'] = (phase_factor[:, None] * (verification.basis @ single_modes), single_weights)
            single_widths = widths
            break

    radius_squared = np.sum(verification.points**2, axis=1)
    schell_candidates, ray_weights, shifts = schell_models(design, channels, phase_edge, baseline_width)
    check_schell = {}
    metrics = {}
    coordinates, receiver_weights = disk_quadrature(30, 40)
    probe_radius = baseline_width * SCALE / 2
    check_transfer = np.exp(-1j * probe_radius * (verification.points @ coordinates.T)).T
    angular_chirp = np.exp(-1j * phase_edge * radius_squared)
    for parameters in schell_candidates:
        taper, tilt, focus = parameters
        field = gaussian(verification, taper, -focus)[:, None] * np.exp(1j * tilt * (verification.points @ shifts.T))
        arrival = check_transfer @ (verification.weights[:, None] * field)
        angular = check_transfer @ ((verification.weights * angular_chirp)[:, None] * field)
        concentration = tuple(probe_radius**2 / 4 * np.dot(receiver_weights, abs(plane)**2 @ ray_weights)
                              for plane in (arrival, angular))
        if min(concentration) >= CONCENTRATION:
            check_schell[parameters] = field, ray_weights
            metrics[parameters] = concentration
    assert check_schell, 'No independently verified Gaussian–Schell model at both caps'
    models = candidate_statistics(verification, training, check_schell, blocks=80, radius_count=2, angles=8)
    settings = max(models, key=lambda key: lower_tail(models[key]))
    taper, tilt, focus = settings
    nodes, hermite_weights = np.polynomial.hermite.hermgauss(13)
    validation_shifts = np.stack(np.meshgrid(nodes, nodes), axis=-1).reshape(-1, 2) * np.sqrt(2.)
    validation_weights = np.outer(hermite_weights, hermite_weights).ravel() / np.pi
    validation_fields = (gaussian(verification, taper, -focus)[:, None] *
                         np.exp(1j * tilt * (verification.points @ validation_shifts.T)))
    controls['Gaussian–Schell'] = validation_fields, validation_weights
    coarse_schell = candidate_statistics(verification, holdout[:64], {'coarse': check_schell[settings]},
                                          radius_count=2, angles=8)['coarse']
    fine_schell = candidate_statistics(verification, holdout[:64], {'fine': controls['Gaussian–Schell']},
                                        radius_count=2, angles=8)['fine']
    np.testing.assert_allclose(coarse_schell, fine_schell, atol=5e-9, rtol=3e-5)
    _, powers = components_of(covariance)
    print('Compact design beam budget =', baseline_width, 'm,', baseline_width / (2e-6 * DISTANCE), 'µrad', flush=True)
    print('Compact mixture D90 and alpha90:', discrete_width(covariance, design, half_chirp),
          discrete_width(covariance, design, -half_chirp) / (2e-6 * DISTANCE), 'side power:', 1 - powers[0], flush=True)
    print('Compact retuned Gaussian taper and defocus:', gaussian_settings, 'D90 and alpha90:',
          gaussian_width(gaussian_settings[0], -gaussian_settings[1]),
          gaussian_width(gaussian_settings[0], -phase_edge-gaussian_settings[1]) / (2e-6 * DISTANCE), flush=True)
    print('Retuned single complex pupil D90 and alpha90:', single_widths, flush=True)
    schell_widths = []
    disk_points = verification.points @ coordinates.T
    for pupil_fields in (validation_fields, angular_chirp[:, None] * validation_fields):
        fields = verification.weights[:, None] * pupil_fields

        def check_circle(bandwidth):
            waves = np.exp(-1j * bandwidth * disk_points).T @ fields
            return bandwidth**2 / 4 * (receiver_weights @ (abs(waves)**2 @ validation_weights))

        schell_widths.append(2 / SCALE * bracket_root(check_circle, CONCENTRATION, probe_radius * .97, probe_radius,
                                                     iterations=18))
    print('Compact conventional Schell taper, tilt RMS and focus phase:', settings,
          'verified spot/angle concentrations:', metrics[settings], 'widths:', schell_widths, flush=True)
    output = candidate_statistics(verification, holdout, controls, blocks=80, radius_count=2, angles=8)
    for name, received in output.items():
        print(f'  {name}: {metric_table(received)} mW/W', flush=True)
    print('Compact gain interval versus same-cap Gaussian:',
          paired_bootstrap(output['Compact mixture'], output['Same-cap Gaussian']), flush=True)
    print('Compact gain interval versus Gaussian–Schell:',
          paired_bootstrap(output['Compact mixture'], output['Gaussian–Schell']), flush=True)
    return covariance, output, controls, gaussian_settings, settings, schell_widths


def metric_table(values):
    return 1000 * np.array([values.mean(), np.quantile(values, .10), lower_tail(values),
                            np.quantile(values, .01), lower_tail(values, .01)])


def paired_bootstrap(first, second, count=600):
    generator = np.random.default_rng(504)
    trials = []
    for _ in range(count):
        rows = generator.integers(0, len(first), size=len(first))
        numerator, denominator = lower_tail(first[rows]), lower_tail(second[rows])
        trials.append(10 * np.log10(numerator / denominator))
    return np.quantile(trials, [.025, .975])


def von_karman_screens(pupil, count, rms, seed, blocks=160):
    generator = np.random.default_rng(seed)
    length, grid_size = 4., 112
    spacing = length / grid_size
    grid = np.fft.fftfreq(grid_size, d=spacing)
    radial_frequency = np.hypot(grid[:, None], grid[None, :])
    outer = 1 / 20.
    inner = 5.92 / (2 * np.pi * .008)
    spectrum_root = (radial_frequency**2 + outer**2)**(-11 / 12) * np.exp(-.5 * (radial_frequency / inner)**2)
    spectrum_root[0, 0] = 0
    position = (pupil.points * TX_RADIUS + length / 2) / spacing
    indices = np.floor(position).astype(int)
    x_index, y_index = indices.T
    x_fraction, y_fraction = (position - indices).T
    result = []
    for start in range(0, count, blocks):
        points = generator.normal(size=(min(blocks, count - start), grid_size, grid_size))
        phase = np.fft.ifft2(np.fft.fft2(points, axes=(-2, -1)) * spectrum_root, axes=(-2, -1)).real
        sampled = ((1-x_fraction) * (1-y_fraction) * phase[:, y_index, x_index] +
                   x_fraction * (1-y_fraction) * phase[:, y_index, x_index+1] +
                   (1-x_fraction) * y_fraction * phase[:, y_index+1, x_index] +
                   x_fraction * y_fraction * phase[:, y_index+1, x_index+1])
        result.append(sampled - (sampled @ pupil.weights)[:, None])
    result = np.concatenate(result)
    return result * (rms / np.sqrt((result**2 @ pupil.weights).mean()))


def contract_at_fixed_tail(design, verification, phase_edge, training, holdout, gaussian_settings, schell_settings):
    half_chirp = phase_edge / 2
    nominal = symmetric_mixture(design, .145)
    coefficients, _ = components_of(nominal)
    witnesses = []
    for pupil, phase in ((design, training), (verification, holdout)):
        chirp = np.exp(1j * half_chirp * np.sum(pupil.points**2, axis=1))
        basis = chirp[:, None] * (pupil.basis @ coefficients)
        by_mode = {str(index): (basis[:, [index]], np.ones(1)) for index in range(3)}
        powers = candidate_statistics(pupil, phase, by_mode, radius_count=2, angles=8)
        witnesses.append((powers['0'], .5 * (powers['1'] + powers['2'])))

    nodes, weights = np.polynomial.hermite.hermgauss(9)
    shifts = np.stack(np.meshgrid(nodes, nodes), axis=-1).reshape(-1, 2) * np.sqrt(2.)
    schell_taper, schell_tilt, schell_focus = schell_settings
    fields = gaussian(design, schell_taper, -schell_focus)[:, None] * np.exp(1j * schell_tilt * (design.points @ shifts.T))
    calibration_masks = {'Same-cap Gaussian': (gaussian(design, *gaussian_settings)[:, None], np.ones(1)),
                         'Gaussian–Schell': (fields, np.outer(weights, weights).ravel() / np.pi)}
    calibration = candidate_statistics(design, training, calibration_masks, blocks=80, radius_count=2, angles=8)
    settings = {}
    selected_stats = {}
    base_train, odd_train = witnesses[0]
    base_test, odd_test = witnesses[1]
    p_grid = np.r_[np.arange(0., .145, .001), .145]
    for name, train in calibration.items():
        target = lower_tail(train) * (1.06 if name == 'Same-cap Gaussian' else 1.03)
        index = next((idx for idx, p in enumerate(p_grid) if lower_tail(base_train + p * (odd_train - base_train)) >= target),
                     len(p_grid) - 1)
        side_power = p_grid[index]
        covariance = symmetric_mixture(design, side_power)
        smallest_width = discrete_width(covariance, design, half_chirp)
        received = base_test + side_power * (odd_test - base_test)
        settings[name] = (float(side_power), smallest_width, float(target * 1000))
        selected_stats[name] = received
        print('Matched-tail against', name, 'odd-mode fraction, D90, train target mW/W:', settings[name],
              'held-out stats:', metric_table(received), flush=True)
    return settings, selected_stats


def screen():
    design = pupils(18, 36, 5)
    verification = pupils(26, 56, 5)
    radial_nodes, radial_weights = optics.radial_nodes(74)

    def exact_capacity(bandwidth):
        return np.max(abs(np.linalg.eigvalsh(limits.finite_hankel(bandwidth, radial_nodes, radial_weights))))**2

    minimum = bracket_root(exact_capacity, .90, 2., 4.)
    diffraction_limit = 2 * minimum / SCALE
    cap_width = WIDTH_FACTOR * diffraction_limit
    limit = focus_matrix(design, WIDTH_FACTOR * minimum)
    _, angular_modes = np.linalg.eigh(focus_matrix(design, minimum))
    prolate = np.outer(angular_modes[:, -1], angular_modes[:, -1])
    _, tight_modes = np.linalg.eigh(limit)
    top = np.outer(tight_modes[:, -1], tight_modes[:, -1])
    print('Minimum D90:', diffraction_limit, 'm; cap:', cap_width, 'm; ideal clear-air receiver mW/W:',
          1000 * exact_capacity(SCALE * RX_RADIUS), flush=True)
    assert abs(discrete_width(prolate, design) - diffraction_limit) < 2e-4
    edge_phase = WAVENUMBER * TX_RADIUS**2 / (2 * DISTANCE)
    bandwidth = WIDTH_FACTOR * minimum
    _, second, _ = modal_spectrum(bandwidth)
    np.testing.assert_allclose(modal_spectrum(bandwidth)[:2], np.linalg.eigvalsh(limit)[-2:][::-1], atol=.0001, rtol=0)
    assert second < CONCENTRATION
    concentration_bound = retained_mode_bound(bandwidth)
    print('At cap, full-field eigenvalues:', modal_spectrum(bandwidth), 'maximum power outside leading mode:',
          1 - concentration_bound, 'largest effective mode count:', 1 / (concentration_bound**2 + (1 - concentration_bound)**2),
          flush=True)

    training = phase_weights(design, 3072, 1., 711)
    channels = channel_matrices(design, training)
    mixed, train_score = solve_covariance(channels.real.copy(), limit, steps=300)
    ranking, fractions = components_of(mixed)
    bound = dual_bound(channels, limit, expected_power(channels, mixed))
    print('Training covariance fractions:', fractions, 'train tail:', 1000 * SMALL_DISK_FACTOR * train_score,
          'empirical upper:', 1000 * SMALL_DISK_FACTOR * bound, flush=True)

    assert fractions[0] > .6
    gaussian_parameters = small_gaussian_sweep(design, training, cap_width)
    rng = np.random.default_rng(1204)
    seeds = [*[mode.astype(complex) for mode in ranking.T], tight_modes[:, -1].astype(complex)]
    gaussian_seed = design.basis.T @ (design.weights * gaussian(design, *gaussian_parameters))
    seeds.append(gaussian_seed)
    seeds.extend([ranking @ (rng.standard_normal(len(fractions)) + 1j * rng.standard_normal(len(fractions)))
                  for _ in range(6)])
    pure, pure_score = solve_pure(channels, limit, seeds)
    print('Tail-tuned Gaussian:', gaussian_parameters, 'optimized single pupil train tail:',
          1000 * SMALL_DISK_FACTOR * pure_score, flush=True)

    by_covariance = {'Prolate': prolate, SINGLE_KEY: pure,
                     'Two-pattern mixture': truncated_mixture(mixed, limit, top, 2),
                     MIX_KEY: truncated_mixture(mixed, limit, top, 3),
                     'Simplified three-pattern': symmetric_mixture(design)}
    controls = {GAUSSIAN_KEY: (gaussian(verification, *gaussian_parameters)[:, None], np.ones(1))}
    widths = {GAUSSIAN_KEY: (gaussian_width(gaussian_parameters[0], -gaussian_parameters[1]),
                            gaussian_width(gaussian_parameters[0], -edge_phase - gaussian_parameters[1]) / 2e-6 / DISTANCE)}
    for name, covariance in by_covariance.items():
        modes, weights = components_of(covariance)
        controls[name] = (verification.basis @ modes, weights)
        widths[name] = (discrete_width(covariance, design),
                        discrete_width(covariance, design, -edge_phase) / 2e-6 / DISTANCE)
        np.testing.assert_allclose(expected_power(channels[:9], covariance) * SMALL_DISK_FACTOR,
                                   candidate_statistics(design, training[:9], {name: (design.basis @ modes, weights)},
                                                        radius_count=2, angles=8)[name], atol=1e-9, rtol=2e-6)
        assert widths[name][0] <= cap_width + .00002
        assert np.max(weights) >= concentration_bound - .0002
        print(f'{name}: fractions = {weights}; concentration at cap = {np.trace(covariance @ limit).real:.8f}', flush=True)
    assert widths[GAUSSIAN_KEY][0] <= cap_width
    print('Selected mixture pupil coefficients (columns in descending power):\n',
          np.array2string(components_of(by_covariance[MIX_KEY])[0], precision=8), flush=True)
    print('Bench apertures in mm at 10 m:', 1000 * np.array(bench_dimensions()), flush=True)
    clear_power = candidate_statistics(verification, np.zeros((1, len(design.order))), controls)
    for name, (width, angle) in widths.items():
        print(f'{name}: clear D90 = {width:.6f} m, clear alpha90 = {angle:.6f} µrad, clear receive = '
              f'{1000 * clear_power[name][0]:.6f} mW/W', flush=True)
    np.testing.assert_allclose(clear_power['Prolate'][0], np.trace(prolate @ focus_matrix(design, SCALE * RX_RADIUS)),
                               rtol=2e-9)

    rng_cases = [(1., 'nominal'), (.65, 'nominal'), (1.35, 'nominal'), (1., 'tilt corrected'),
                 (1., 'more high order')]
    benchmarks = {}
    holdout = phase_weights(verification, 10000, 1., 394)
    for case_index, (severity, profile) in enumerate(rng_cases):
        label = f'{severity:g}× {profile}'
        tests = holdout if case_index == 0 else phase_weights(verification, 5200, severity, 525+case_index, profile)
        benchmarks[label] = candidate_statistics(verification, tests, controls)
        print(label, ' [mean, Q10, lower 10% mean, Q1, lower 1% mean]:', flush=True)
        bench = benchmarks[label]
        for name, values in bench.items():
            print(f'  {name}: {metric_table(values)} mW/W', flush=True)

    nominal = benchmarks['1× nominal']
    fine_disk = candidate_statistics(verification, holdout[:48], controls, radius_count=5, angles=28)
    for name in controls:
        np.testing.assert_allclose(fine_disk[name], nominal[name][:48], atol=8e-12, rtol=3e-7)
    equal_dwell = equal_dwell_fields(verification, by_covariance[MIX_KEY])
    cycle = candidate_statistics(verification, holdout[:48], {'cycle': equal_dwell})['cycle']
    np.testing.assert_allclose(cycle, nominal[MIX_KEY][:48], atol=4e-12, rtol=3e-9)
    for control in (GAUSSIAN_KEY, SINGLE_KEY):
        print('Nominal paired Monte Carlo interval (dB) against', control,
              paired_bootstrap(nominal[MIX_KEY], nominal[control]), flush=True)
    compact, compact_bench, compact_sources, compact_gaussian, compact_schell, _ = sharpened_design(
        design, verification, diffraction_limit * SHARED_WIDTH_FACTOR, edge_phase, channels, training, holdout)
    reductions, tighter = contract_at_fixed_tail(
        design, verification, edge_phase, training, holdout, compact_gaussian, compact_schell)
    for name, received in tighter.items():
        print('Narrower setting against', name, 'paired lower-tail gain interval in dB:',
              paired_bootstrap(received, compact_bench[name]), flush=True)
    modal_rms = np.linalg.norm(components(verification))
    stress = von_karman_screens(verification, 4500, modal_rms, 616)
    benchmarks['Von Kármán pupil'] = candidate_statistics(verification, stress, controls, phases_on_grid=True)
    print(f'Von Kármán pupil screen, matched phase RMS {modal_rms:.4f} rad:', flush=True)
    for name, values in benchmarks['Von Kármán pupil'].items():
        print(f'  {name}: {metric_table(values)} mW/W', flush=True)
    stress_complex = candidate_statistics(verification, stress, compact_sources, blocks=76, radius_count=2, angles=8,
                                          phases_on_grid=True)
    for name, values in stress_complex.items():
        print(f'  Equal-cap von Kármán {name}: {metric_table(values)} mW/W', flush=True)

    tradeoff = []
    for factor in BUDGET_FACTORS:
        test_disk = focus_matrix(design, factor * minimum)
        if factor == WIDTH_FACTOR:
            stats = nominal
        else:
            cov, _ = solve_covariance(channels.real, test_disk, steps=145)
            trial_modes, _ = components_of(cov)
            trial_seeds = [gaussian_seed, *trial_modes.T, *[trial_modes @ (
                           rng.normal(size=trial_modes.shape[1]) + 1j * rng.normal(size=trial_modes.shape[1]))
                           for _ in range(2)]]
            single, _ = solve_pure(channels, test_disk, trial_seeds, iterations=90)
            chosen_gaussian = small_gaussian_sweep(design, training, factor * diffraction_limit, fine=False)
            test_controls = {}
            if chosen_gaussian is not None:
                test_controls[GAUSSIAN_KEY] = (gaussian(verification, *chosen_gaussian)[:, None], np.ones(1))
            _, spot_vectors = np.linalg.eigh(test_disk)
            cap_mode = np.outer(spot_vectors[:, -1], spot_vectors[:, -1])
            for name, data in ((SINGLE_KEY, single), (MIX_KEY, truncated_mixture(cov, test_disk, cap_mode, 3))):
                vectors, weights = components_of(data)
                test_controls[name] = (verification.basis @ vectors, weights)
            stats = candidate_statistics(verification, holdout, test_controls)
        tradeoff.append((factor, *[1000 * lower_tail(stats[name]) if name in stats else np.nan for name in
                                     (GAUSSIAN_KEY, SINGLE_KEY, MIX_KEY)]))
        print('Budget cap / clear limit; Gaussian, single, mixture lower-tail:', tradeoff[-1], flush=True)
    save_artifacts(verification, by_covariance[MIX_KEY], widths, benchmarks, np.array(tradeoff), minimum, cap_width,
                   compact, compact_bench, reductions, tighter)


def save_artifacts(pupil, mixed, widths, benchmarks, tradeoff, minimum, cap_width, compact, compact_bench, reductions, tighter):
    import matplotlib

    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    stem = Path(__file__).with_name('direct-coherence-diversity-benchmark')
    modes, fractions = components_of(mixed)
    compact_modes, compact_fractions = components_of(compact)
    np.savez_compressed(stem.with_suffix('.npz'), modes=modes, power_fractions=fractions,
                        mode_order=np.array(pupil.order), scale=SCALE, range_m=DISTANCE, wavelength_m=WAVELENGTH,
                        widths=np.array(list(widths.values())), names=np.array(list(widths)), tradeoff=tradeoff,
                        compact_modes=compact_modes, compact_power_fractions=compact_fractions,
                        compact_focus_phase=WAVENUMBER * TX_RADIUS**2 / (4 * DISTANCE),
                        compact_stats_mw_w=np.array([metric_table(values) for values in compact_bench.values()]),
                        compact_names=np.array(list(compact_bench)),
                        narrow_controls=np.array(list(reductions)), narrow_settings=np.array(list(reductions.values())),
                        narrow_stats_mw_w=np.array([metric_table(values) for values in tighter.values()]))

    ink, stone, violet, teal, ochre = '#1a3443', '#6c8190', '#6c5192', '#08796f', '#ac602e'
    palette = {GAUSSIAN_KEY: stone, 'Prolate': ochre, SINGLE_KEY: violet, MIX_KEY: teal}
    plt.rcParams.update({'font.size': 10.3, 'axes.labelcolor': ink, 'text.color': ink, 'axes.titleweight': 'bold',
                         'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#a7b9c3'})
    fig, axes = plt.subplots(2, 2, figsize=(11.7, 7.8), layout='constrained')
    fig.suptitle('A direct 4 µm uplink: beam width versus deep fades', fontsize=18, color=ink, weight='bold')

    probability, performance, fade, bound = axes.ravel()
    curves = [('Compact mixture', 'Three patterns', teal), ('Same-cap Gaussian', 'Tuned Gaussian', stone),
              ('Gaussian–Schell', 'Gaussian–Schell', ochre),
              ('Same-cap optimized single', 'Optimized single pupil', violet)]
    for name, legend, color in curves:
        if name not in compact_bench:
            continue
        measured = 1000 * np.sort(compact_bench[name])
        likelihood = (np.arange(len(measured)) + 1) / len(measured) * 100
        probability.plot(measured, likelihood, color=color, lw=2 if name == 'Compact mixture' else 1.55, label=legend)
    probability.set(xlim=(0, 1.05), ylim=(0, 21), xlabel='Power at the 30 cm receiver (mW/W)',
                    ylabel='States below that power (%)', title='Deep fades at shared diameter and angle caps')
    probability.legend(frameon=False, fontsize=8.5)

    clearance = 100 * (tradeoff[:, 0] - 1)
    for column, name in enumerate((GAUSSIAN_KEY, SINGLE_KEY, MIX_KEY), 1):
        performance.plot(clearance, tradeoff[:, column], 'o-', color=palette[name],
                         lw=2 if name == MIX_KEY else 1.45, ms=4, label=name)
    performance.axvline(15, color='#a1aeb3', ls=':', lw=1)
    performance.set(xlabel='Allowed increase over minimum clear-air D90 (%)',
                    ylabel='Average power in weakest 10% (mW/W)', title='What relaxing the beam budget buys')
    performance.legend(frameon=False, fontsize=8.5)

    labels = ['Weaker', 'Nominal', 'Stronger', 'Reduced tilt', 'More high order', 'von Kármán']
    cases = ['0.65× nominal', '1× nominal', '1.35× nominal', '1× tilt corrected', '1× more high order',
             'Von Kármán pupil']
    for xpos, key in enumerate(cases):
        reference = lower_tail(benchmarks[key][GAUSSIAN_KEY])
        values = [lower_tail(benchmarks[key][name]) for name in (SINGLE_KEY, MIX_KEY)]
        gains = 10 * np.log10(np.array(values) / reference)
        for offset, gain, name in zip((-.17, .17), gains, (SINGLE_KEY, MIX_KEY)):
            fade.bar(xpos + offset, gain, .30, color=palette[name], label=name if xpos == 0 else None)
    fade.axhline(0, color='#7e929c', lw=.85)
    fade.set(xticks=np.arange(len(labels)), xticklabels=labels, ylabel='Gain over tuned Gaussian (dB)',
             title='Does the gain survive a different screen?')
    fade.tick_params(axis='x', labelsize=8.9, rotation=13)
    fade.legend(frameon=False, fontsize=8.5)

    factors, retained = spectrum_report(minimum)
    extra_power = 100 * (1 - retained)
    chosen = 100 * (1 - retained_mode_bound(WIDTH_FACTOR * minimum))
    chosen_spectrum = focus_matrix(pupil, WIDTH_FACTOR * minimum)
    _, eigenvectors = np.linalg.eigh(chosen_spectrum)
    realized = 100 * (1 - np.vdot(eigenvectors[:, -1], mixed @ eigenvectors[:, -1]).real)
    bound.plot(100 * (factors - 1), extra_power, color=ink, lw=1.8, label='Upper bound')
    bound.fill_between(100 * (factors - 1), extra_power, 0, facecolor=teal, alpha=.07)
    bound.scatter([15], [chosen], edgecolor=ink, facecolor='white', s=63, zorder=5)
    bound.scatter([15], [realized], color=teal, s=38, zorder=6, label='Three-pattern design')
    bound.set(xlim=(0, 32), ylim=(0, 43), xlabel='Allowed increase over minimum clear-air D90 (%)',
              ylabel='Power outside the leading mode (%)', title='Diffraction limits how much diversity fits')
    bound.legend(frameon=False, fontsize=8.5)

    for axis in axes.ravel():
        axis.grid(alpha=.22)
        axis.set_axisbelow(True)
    fig.savefig(stem.with_suffix('.png'), dpi=180, facecolor='white')


if __name__ == '__main__':
    screen()
