"""Finite-aperture Fresnel benchmark for an aligned, passive two-hop link."""

from functools import lru_cache
from importlib import import_module
from math import factorial
from pathlib import Path

import numpy as np


optics = import_module('tune-beams')
WAVENUMBER = 2 * np.pi / 4e-6
LENGTH = 100_000.
TX_RADIUS = .325
RELAY_RADIUS = .50
RX_RADIUS = .15
THROUGHPUT = .98
EQUAL_AREA_RADIUS = np.hypot(TX_RADIUS, RELAY_RADIUS)
OLD_GAUSSIAN_TAPER = 1.11270
JOINT_REFERENCE = (.8467567212104469, 5.0125947729015055e-6)


def maximize(function, left, right, iterations=27):
    ratio = (np.sqrt(5.) - 1.) / 2.
    middle_left = right - ratio * (right - left)
    middle_right = left + ratio * (right - left)
    value_left, value_right = function(middle_left), function(middle_right)
    endpoints = [(left, function(left)), (right, function(right))]
    for _ in range(iterations):
        if value_left < value_right:
            left, middle_left, value_left = middle_left, middle_right, value_right
            middle_right = left + ratio * (right - left)
            value_right = function(middle_right)
        else:
            right, middle_right, value_right = middle_right, middle_left, value_left
            middle_left = right - ratio * (right - left)
            value_left = function(middle_left)
    return max([*endpoints, (middle_left, value_left), (middle_right, value_right)], key=lambda result: result[1])


def threshold(function, target, low, high, iterations=32):
    if function(low) > target or function(high) < target:
        raise ValueError('Stopping points do not bracket the target')
    for _ in range(iterations):
        midpoint = (low + high) / 2.
        if function(midpoint) < target:
            low = midpoint
        else:
            high = midpoint
    return (low + high) / 2.


class RadialPropagation:
    def __init__(self, count):
        self.nodes, self.weights = optics.nodes(count)
        self.root_weight = np.sqrt(self.nodes * self.weights)
        self.argument = np.outer(self.nodes, self.nodes)
        self.measure = np.outer(self.root_weight, self.root_weight)

    def operator(self, bandwidth):
        return bandwidth * self.measure * optics.j0(bandwidth * self.argument)

    def gaussian(self, taper):
        field = self.root_weight * np.exp(-taper * self.nodes**2)
        return field / np.linalg.norm(field)

    def fraction(self, bandwidth, field):
        return np.linalg.norm(self.operator(bandwidth) @ field)**2

    @lru_cache(maxsize=None)
    def capacity(self, bandwidth):
        return np.max(np.abs(np.linalg.eigvalsh(self.operator(bandwidth))))**2

    def principal_field(self, bandwidth):
        eigenvalues, eigenvectors = np.linalg.eigh(self.operator(bandwidth))
        return eigenvectors[:, np.argmax(np.abs(eigenvalues))]

    def intensity(self, radii, aperture, propagated_from, field):
        scale = WAVENUMBER * aperture / propagated_from
        kernel = optics.j0(scale * np.outer(radii, self.nodes))
        return scale**2 / (2 * np.pi) * np.abs(kernel @ (self.root_weight * field))**2

    def relay_first(self, fraction, relay_radius=RELAY_RADIUS):
        return self.operator(WAVENUMBER * TX_RADIUS * relay_radius / (LENGTH * fraction))

    def relay_second(self, fraction, radius, relay_radius=RELAY_RADIUS):
        return self.operator(WAVENUMBER * relay_radius * radius / (LENGTH * (1 - fraction)))

    def taper_at(self, fraction, radius, relay_radius=RELAY_RADIUS):
        cascade = self.relay_second(fraction, radius, relay_radius) @ self.relay_first(fraction, relay_radius)
        return maximize(lambda taper: np.linalg.norm(cascade @ self.gaussian(taper))**2, 0., 4.)

    def best_geometry(self, radius, relay_radius=RELAY_RADIUS):
        @lru_cache(maxsize=None)
        def taper_at(fraction):
            return self.taper_at(fraction, radius, relay_radius)

        sites = np.linspace(.04, .96, 47)
        measured = np.array([taper_at(float(fraction))[1] for fraction in sites])
        peaks = np.flatnonzero((measured[1:-1] >= measured[:-2]) & (measured[1:-1] >= measured[2:])) + 1
        candidates = [(float(sites[0]), measured[0]), (float(sites[-1]), measured[-1])]
        for index in peaks:
            candidates.append(maximize(lambda fraction: taper_at(fraction)[1], sites[index - 1], sites[index + 1]))
        position, fraction = max(candidates, key=lambda result: result[1])
        taper, _ = taper_at(position)
        return position, taper, fraction

    def relay_locations_upper(self, radius, relay_radius=RELAY_RADIUS, intervals=256):
        first_scale = WAVENUMBER * TX_RADIUS * relay_radius / LENGTH
        second_scale = WAVENUMBER * relay_radius * radius / LENGTH

        def upper_capacity(bandwidth):
            return 1. if bandwidth >= 9. else self.capacity(bandwidth)

        divisions = np.linspace(0., 1., intervals + 1)
        first = np.array([1., *[upper_capacity(first_scale / pos) for pos in divisions[1:-1]]])
        second = np.array([*[upper_capacity(second_scale / (1 - pos)) for pos in divisions[1:-1]], 1.])
        return np.max(first * second) * THROUGHPUT


def cartesian_bench(count, left_length, right_length, taper, diameter):
    """Check the dechirped radial model against physical phases on a 2D grid."""
    tx_radius, relay_radius, rx_radius = np.array([TX_RADIUS, RELAY_RADIUS, RX_RADIUS]) / 100.
    left, right = left_length / 10_000., right_length / 10_000.
    focal_length = left * right / (left + right)
    axis = (np.arange(count) + .5) * 2. / count - 1.

    def radius_squared(coordinates):
        return coordinates[:, None]**2 + coordinates[None, :]**2

    def chirp(coordinates, distance):
        return np.exp(0.5j * WAVENUMBER * radius_squared(coordinates) / distance)

    def propagate(field, entrance, exit_plane, distance):
        step = entrance[1] - entrance[0]
        kernel = np.exp(-1j * WAVENUMBER / distance * np.outer(exit_plane, entrance))
        transformed = kernel @ (field * chirp(entrance, distance)) @ kernel.T
        return transformed * chirp(exit_plane, distance) * step**2 * WAVENUMBER / (2j * np.pi * distance)

    launch_axis = axis * tx_radius
    launch_radii = radius_squared(launch_axis) / tx_radius**2
    launch = (launch_radii <= 1) * np.exp(-taper * launch_radii) * chirp(launch_axis, -left)
    launch /= np.linalg.norm(launch) * (2 * tx_radius / count)
    relay_axis = axis * relay_radius
    caught_field = propagate(launch, launch_axis, relay_axis, left) * (radius_squared(relay_axis) <= relay_radius**2)
    outgoing = np.sqrt(THROUGHPUT) * caught_field * chirp(relay_axis, -focal_length)
    rx_axis = axis * rx_radius
    received = propagate(outgoing, relay_axis, rx_axis, right)
    rx_weights = abs(received)**2 * (2 * rx_radius / count)**2
    return np.array([np.linalg.norm(caught_field)**2 * (2 * relay_radius / count)**2,
                     rx_weights[radius_squared(rx_axis) <= rx_radius**2].sum(),
                     rx_weights[radius_squared(rx_axis) <= (diameter / 200.)**2].sum()])


def search_balanced(propagation):
    """Equal fractional reductions of absolute arrival width and absolute angular width."""
    reference_width, reference_angle = JOINT_REFERENCE
    angular_scale = WAVENUMBER * RELAY_RADIUS
    edge_phase = angular_scale * RELAY_RADIUS * propagation.nodes[:, None]**2 / (2 * LENGTH)

    def grid(positions, tapers, strengths):
        launches = np.stack([propagation.gaussian(taper) for taper in tapers], axis=1)
        fields = []
        for position in positions:
            phase = edge_phase / (1 - position)
            incident = np.sqrt(THROUGHPUT) * propagation.relay_first(position) @ launches
            output = (np.exp(-1j * phase * strengths)[:, :, None] * incident[:, None, :]).reshape(len(phase), -1)
            fields.append((position, output, np.exp(1j * phase) * output))

        def best(factor):
            angular = propagation.operator(angular_scale * reference_angle * factor)
            result = (0., 0., 0., 0.)
            for position, output, arrival in fields:
                bandwidth = angular_scale * reference_width * factor / (2 * LENGTH * (1 - position))
                at_distance = propagation.operator(bandwidth) @ arrival
                scores = np.minimum(np.sum(abs(at_distance)**2, axis=0), np.sum(abs(angular @ output)**2, axis=0))
                index = int(np.argmax(scores))
                if scores[index] > result[0]:
                    result = (scores[index], position, tapers[index % len(tapers)], strengths[index // len(tapers)])
            return result

        factor = threshold(lambda factor: best(factor)[0], .9, .60, 1.10, 22)
        return factor, np.array(best(factor)[1:])

    factor, settings = grid(np.linspace(.25, .75, 26), np.linspace(.6, 3.6, 21), np.linspace(0., .55, 23))
    spans = np.array([.02, .15, .025])
    for _ in range(3):
        factor, settings = grid(*[np.linspace(value - span, value + span, 9) for value, span in zip(settings, spans)])
        spans /= 3
    return factor, settings


def main():
    design = RadialPropagation(36)
    fine = RadialPropagation(84)
    diameter = 2 * threshold(lambda radius: THROUGHPUT * design.best_geometry(radius)[2], .9, .1, .24, 24)
    position, taper, _ = design.best_geometry(diameter / 2.)
    left_length, right_length = LENGTH * position, LENGTH * (1 - position)
    relay_focal_length = 1. / (1. / left_length + 1. / right_length)
    balanced_pos = TX_RADIUS / (TX_RADIUS + RX_RADIUS)
    balanced_c = WAVENUMBER * RELAY_RADIUS * (TX_RADIUS + RX_RADIUS) / LENGTH
    balanced_ideal = THROUGHPUT * fine.capacity(balanced_c)**2
    balanced_operator = fine.relay_second(balanced_pos, RX_RADIUS) @ fine.relay_first(balanced_pos)
    np.testing.assert_allclose(THROUGHPUT * np.linalg.norm(balanced_operator, ord=2)**2, balanced_ideal, atol=3e-13)

    relay_pupil = fine.relay_first(position) @ fine.gaussian(taper)
    capture = np.linalg.norm(relay_pupil)**2
    output_pupil = np.sqrt(THROUGHPUT) * relay_pupil
    relay_scale = WAVENUMBER * RELAY_RADIUS / right_length
    relay_fraction = lambda radius: fine.fraction(relay_scale * radius, output_pupil)
    geometric_receiver_power = relay_fraction(RX_RADIUS) / THROUGHPUT
    actual_diameter = 2 * threshold(relay_fraction, .9, .03, .8)
    diameter_relative = 2 * threshold(relay_fraction, .9 * capture * THROUGHPUT, .03, .8)
    fit_taper, fit_at_rx = fine.taper_at(position, RX_RADIUS)
    ideal_rx = THROUGHPUT * np.linalg.norm(fine.relay_second(position, RX_RADIUS) @ fine.relay_first(position), ord=2)**2
    np.testing.assert_allclose(actual_diameter, diameter, atol=5e-8, rtol=0)
    assert 0. < geometric_receiver_power <= capture <= 1.

    old_scale = WAVENUMBER * TX_RADIUS / LENGTH
    old_gaussian = fine.gaussian(OLD_GAUSSIAN_TAPER)
    old_fraction = lambda radius: fine.fraction(old_scale * radius, old_gaussian)
    old_diameter = 2 * threshold(old_fraction, .9, .05, 1.2)
    old_rx = old_fraction(RX_RADIUS)
    c90 = threshold(fine.capacity, .9, 2., 4.)
    equal_area_scale = WAVENUMBER * EQUAL_AREA_RADIUS / LENGTH
    equal_area_lowest_d = 2 * c90 / equal_area_scale
    equivalent_rx = fine.capacity(equal_area_scale * RX_RADIUS)
    equal_area_pupil = fine.principal_field(c90)
    equal_area_fraction = lambda radius: fine.fraction(equal_area_scale * radius, equal_area_pupil)
    larger_rx = fine.capacity((WAVENUMBER / LENGTH) * RX_RADIUS)
    larger_lowest_d = 2 * c90 / (WAVENUMBER / LENGTH)

    higher_bessel = import_module('design-pointing-tolerant-beam').bessel
    direct_c = equal_area_scale * RX_RADIUS
    for bandwidth in (direct_c, c90, WAVENUMBER * RX_RADIUS / LENGTH):
        angular_limits = [np.max(np.abs(np.linalg.eigvalsh(
            bandwidth * fine.measure * higher_bessel(order, bandwidth * fine.argument)
        )))**2 for order in range(1, 7)]
        tail_bound = (bandwidth / 2. * (bandwidth / 2.)**7 / factorial(7))**2
        assert max(*angular_limits, tail_bound) < fine.capacity(bandwidth)

    theta = np.pi * fine.nodes
    airy_check = 1 - (fine.weights @ np.cos(direct_c * np.sin(theta)))**2 - (
        fine.weights @ np.cos(theta - direct_c * np.sin(theta)))**2
    np.testing.assert_allclose(fine.fraction(direct_c, fine.gaussian(0.)), airy_check, rtol=1e-12)
    relay_bench_scale = WAVENUMBER * (RELAY_RADIUS / 100) / (right_length / 10_000)
    np.testing.assert_allclose(fine.fraction(relay_bench_scale * (RX_RADIUS / 100), output_pupil), relay_fraction(RX_RADIUS))
    radial_lower = 2 * threshold(lambda radius: design.relay_locations_upper(radius), .9, .1, diameter / 2, 21)
    np.testing.assert_allclose(design.relay_locations_upper(radial_lower / 2), fine.relay_locations_upper(radial_lower / 2),
                               atol=2e-11, rtol=0.)
    bench = cartesian_bench(540, left_length, right_length, taper, actual_diameter)
    np.testing.assert_allclose(bench, [capture, relay_fraction(RX_RADIUS), .9], atol=3e-4, rtol=0.)

    balanced_c90 = threshold(lambda bandwidth: fine.capacity(bandwidth)**2, .9 / THROUGHPUT, 2., 5.)
    balanced_relay_radius = balanced_c90 * LENGTH / (WAVENUMBER * (TX_RADIUS + RX_RADIUS))
    smallest_radius = threshold(lambda radius: THROUGHPUT * design.best_geometry(RX_RADIUS, radius)[2],
                               .9, .43, .52, 17)
    necessary_radius = threshold(lambda radius: design.relay_locations_upper(RX_RADIUS, radius),
                                .9, .43, smallest_radius, 17)
    smallest_position, smallest_taper, _ = design.best_geometry(RX_RADIUS, smallest_radius)

    relay_phase = np.exp(-1j * WAVENUMBER * (RELAY_RADIUS * fine.nodes)**2 / (2 * right_length))
    old_phase = np.exp(-1j * WAVENUMBER * (TX_RADIUS * fine.nodes)**2 / (2 * LENGTH))
    alpha90 = threshold(lambda angle: fine.fraction(WAVENUMBER * RELAY_RADIUS * angle, output_pupil * relay_phase),
                        .9, 0., 4e-5)
    alpha90_relative = threshold(lambda angle: fine.fraction(WAVENUMBER * RELAY_RADIUS * angle, output_pupil * relay_phase),
                                 .9 * THROUGHPUT * capture, 0., 4e-5)
    old_alpha90 = threshold(lambda angle: fine.fraction(WAVENUMBER * TX_RADIUS * angle, old_gaussian * old_phase),
                            .9, 0., 2e-5)

    waist = 2 * TX_RADIUS / np.sqrt(taper)
    print(f'Position = {left_length / 1000:.7f} km; hops = {left_length:.5f}, {right_length:.5f} m; '
          f'relay focal length = {relay_focal_length:.5f} m; Gaussian beta = {taper:.8f}, launch 1/e^2 diameter = {waist:.7f} m')
    print(f'Relay: capture = {capture:.9f}, outgoing = {THROUGHPUT * capture:.9f}, '
          f'Rx = {relay_fraction(RX_RADIUS):.9f}, absolute D90 = {actual_diameter:.9f} m, '
          f'D90 of outgoing power = {diameter_relative:.9f} m, far-field half-angles (absolute, relative) = '
          f'{alpha90 * 1e6:.7f}, {alpha90_relative * 1e6:.7f} urad')
    print(f'Equal-hop point at {balanced_pos * LENGTH / 1000:.7f} km: ideal Rx = {balanced_ideal:.9f}; '
          f'same site retapered Gaussian Rx = {THROUGHPUT * fine.taper_at(balanced_pos, RX_RADIUS)[1]:.9f}')
    print(f'At chosen site tuned specifically for 30 cm: Gaussian beta = {fit_taper:.8f}, '
          f'Rx = {THROUGHPUT * fit_at_rx:.9f}, ideal quadratic relay Rx = {ideal_rx:.9f}')
    print(f'Old Gaussian: D90 = {old_diameter:.9f} m, Rx = {old_rx:.9f}, angle = {old_alpha90 * 1e6:.7f} urad')
    print(f'Direct bounds: for area-equivalent {2*EQUAL_AREA_RADIUS:.8f} m Tx, D90 >= {equal_area_lowest_d:.9f} m and '
          f'Rx <= {equivalent_rx:.9f}; for 2 m Tx, D90 >= {larger_lowest_d:.9f} m and Rx <= {larger_rx:.9f}')
    print(f'Radial lower bound over relay sites with same hardware: {radial_lower:.8f} m')
    print(f'Minimum relay diameter for 90% in 30 cm: radial lower bound = {2 * necessary_radius:.8f} m; '
          f'Gaussian design = {2 * smallest_radius:.8f} m at {smallest_position * LENGTH / 1000:.6f} km, '
          f'beta = {smallest_taper:.6f}; matched-prolate sufficient diameter = {2 * balanced_relay_radius:.8f} m')
    print('10 m independent 2D bench: aperture capture, collected power, power inside calculated D90:', bench.tolist())
    print(f'Crossover throughput fixed relay: equal area Rx = {equivalent_rx / geometric_receiver_power:.8f}; '
          f'finite absolute D90 threshold = {0.9 / capture:.8f}; 90% in 30 cm = {0.9 / geometric_receiver_power:.8f}; '
          f'beat equal area D90 = {THROUGHPUT * .9 / relay_fraction(equal_area_lowest_d / 2):.8f}')
    for throughput in (0.90, .94, .95, .97, .98, 1.):
        diameter_at_loss = (2 * threshold(lambda radius: relay_fraction(radius) * throughput / THROUGHPUT,
                                           .9, .03, 3.) if throughput * capture > .9 else float('inf'))
        print(f'  At throughput {throughput:.2f}, fixed design: D90 = {diameter_at_loss:.9f} m, '
              f'Rx = {throughput * geometric_receiver_power:.9f}')

    balanced_factor, (joint_position, joint_taper, joint_strength) = search_balanced(design)
    joint_left, joint_right = joint_position * LENGTH, (1 - joint_position) * LENGTH
    joint_focal_length = 1. / (1. / joint_left + joint_strength / joint_right)
    joint_phase = WAVENUMBER * (RELAY_RADIUS * fine.nodes)**2 / (2 * joint_right)
    joint_incident = fine.relay_first(joint_position) @ fine.gaussian(joint_taper)
    joint_out = np.sqrt(THROUGHPUT) * joint_incident * np.exp(-1j * joint_strength * joint_phase)
    joint_landing = lambda radius: fine.fraction(WAVENUMBER * RELAY_RADIUS / joint_right * radius,
                                                 joint_out * np.exp(1j * joint_phase))
    joint_diameter = 2 * threshold(joint_landing, .9, .1, 1.)
    joint_angle = threshold(lambda angle: fine.fraction(WAVENUMBER * RELAY_RADIUS * angle, joint_out), .9, 0., 2e-5)
    np.testing.assert_allclose(np.maximum(joint_diameter / JOINT_REFERENCE[0], joint_angle / JOINT_REFERENCE[1]),
                               balanced_factor, atol=1e-6, rtol=0.)
    print(f'Weak-focus relay: site = {joint_left / 1000:.7f} km, beta = {joint_taper:.7f}, fraction of refocus = '
          f'{joint_strength:.8f}, effective f = {joint_focal_length:.7f} m, D90 = {joint_diameter:.8f} m, '
          f'angle = {joint_angle * 1e6:.8f} urad, Rx = {joint_landing(RX_RADIUS):.9f}')

    direct_model = import_module('design-joint-diffraction-beam')
    joint_direct, joint_direct_amp, _, _ = direct_model.optimum(2 * EQUAL_AREA_RADIUS, fine.nodes, fine.weights, JOINT_REFERENCE)
    joint_direct_field = fine.root_weight * joint_direct_amp
    joint_direct_field /= np.linalg.norm(joint_direct_field)
    joint_direct_chirp = np.exp(.5j * WAVENUMBER * (EQUAL_AREA_RADIUS * fine.nodes)**2 / LENGTH)
    joint_direct_rx = fine.fraction(equal_area_scale * RX_RADIUS, joint_direct_field * joint_direct_chirp)
    print(f'Equal-area direct under joint objective: D90 = {joint_direct[0]:.8f} m, '
          f'angle = {joint_direct[1] * 1e6:.8f} urad, Rx = {joint_direct_rx:.9f}')

    test_positions = np.linspace(.20, .85, 131)
    receiver_curve = np.array([design.taper_at(fraction, RX_RADIUS)[1] for fraction in test_positions]) * THROUGHPUT
    tradeoff_points = ((old_diameter, old_alpha90, '65 cm direct Gaussian'), (*JOINT_REFERENCE, '1 m direct Gaussian'),
                       (*joint_direct, 'Equal-area direct'), (joint_diameter, joint_angle, 'Weak-focus relay'),
                       (actual_diameter, alpha90, 'Smallest-spot relay'))
    figure(fine, left_length, right_length, output_pupil, old_gaussian, relay_fraction, old_fraction, equal_area_pupil,
           equal_area_fraction, actual_diameter, equal_area_lowest_d, test_positions, receiver_curve, balanced_pos,
           balanced_ideal, tradeoff_points)


def figure(fine, left_length, right_length, relay_pupil, gaussian, relay_fraction, direct_fraction, equal_area_pupil,
           equal_area_fraction, diameter, direct_bound, test_positions, receiver_curve, balance_position, balance_ideal,
           tradeoff_points):
    import matplotlib

    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    ink, teal, gray, gold = '#1b3243', '#047d73', '#647b8f', '#ad581e'
    plt.rcParams.update({'font.size': 10, 'axes.labelcolor': ink, 'text.color': ink, 'axes.titleweight': 'bold',
                         'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#adbcc4'})
    fig, ((profile, power), (sites, tradeoff)) = plt.subplots(2, 2, figsize=(11.1, 7.6), layout='constrained')
    fig.suptitle('A passive focusing relay for a 100 km mid-IR link', fontsize=19, weight='bold', color=ink)

    x_axis = np.linspace(-.65, .65, 500)
    profile.plot(x_axis, fine.intensity(x_axis, TX_RADIUS, LENGTH, gaussian), color=gray, lw=2, label='65 cm direct Gaussian')
    profile.plot(x_axis, fine.intensity(x_axis, EQUAL_AREA_RADIUS, LENGTH, equal_area_pupil), color=gold, lw=1.6,
                 linestyle='--', label='Equal-area direct (best $D_{90}$)')
    profile.plot(x_axis, fine.intensity(x_axis, RELAY_RADIUS, right_length, relay_pupil), color=teal, lw=2.6, label='65 cm + relay')
    profile.axvspan(-RX_RADIUS, RX_RADIUS, color=teal, alpha=.10, linewidth=0)
    profile.set(title='Arrival irradiance across the center', xlabel='Offset across the receiver plane (m)',
                ylabel='Irradiance per launched watt (1/m²)', xlim=(-.65, .65), ylim=(0, None))
    profile.legend(loc='upper right', frameon=False, fontsize=9)

    test_diameters = np.linspace(0., 1.45, 250)
    power.plot(test_diameters, [100 * direct_fraction(item / 2) for item in test_diameters], color=gray, lw=2)
    power.plot(test_diameters, [100 * equal_area_fraction(item / 2) for item in test_diameters], color=gold,
               lw=1.6, linestyle='--')
    power.plot(test_diameters, [100 * relay_fraction(item / 2) for item in test_diameters], color=teal, lw=2.6)
    power.axhline(90, color=ink, linewidth=.85, linestyle=':')
    power.axvline(2 * RX_RADIUS, color=teal, linewidth=1.2, alpha=.72, linestyle=':', label='30 cm receiver')
    power.axvline(direct_bound, color=gold, linewidth=1.2, linestyle='--', label='Equal-area direct $D_{90}$ limit')
    power.scatter([diameter], [90], color=teal, s=36, zorder=4, edgecolor='white', linewidth=.6)
    power.set(title='Power inside a centered circle', xlabel='Circle diameter at 100 km (m)',
              ylabel='Fraction of launched power (%)', xlim=(0, 1.43), ylim=(0, 101), yticks=np.arange(0, 101, 20))
    power.legend(loc='lower right', frameon=False, fontsize=9)

    sites.plot(test_positions * LENGTH / 1000, receiver_curve * 100, color=teal, lw=2.35, label='Retuned Gaussian')
    sites.axhline(90, color=ink, linewidth=.85, linestyle=':')
    chosen_percent = 100 * relay_fraction(RX_RADIUS)
    sites.scatter([left_length / 1000], [chosen_percent], color=teal, edgecolor='white', s=54, zorder=5,
                  linewidth=.9, label='Smallest-spot setting')
    sites.scatter([balance_position * LENGTH / 1000], [balance_ideal * 100], marker='x', color=gold, s=43, zorder=5,
                  label='Equal-hop mode match (ideal)')
    sites.set(title='Where to put the relay', xlabel='Distance from transmitter (km)',
              ylabel='Power in 30 cm receiver (%)', ylim=(35, 100), xlim=(20, 85))
    sites.legend(loc='lower right', frameon=False, fontsize=9)
    colors = [gray, '#59759d', gold, '#528e3c', teal]
    for (width, angle, name), color in zip(tradeoff_points, colors):
        tradeoff.scatter(width, angle * 1e6, color=color, s=44, zorder=5, label=name)
    tradeoff.set(title='A small spot can have a wider far field', xlabel='Arrival $D_{90}$ (m)',
                 ylabel='Far-field 90% half-angle (µrad)', xlim=(.2, 1.32), ylim=(3, 21))
    tradeoff.legend(loc='upper right', frameon=False, fontsize=8.5)
    for axis in (profile, power, sites, tradeoff):
        axis.grid(alpha=.21)
        axis.set_axisbelow(True)
    fig.savefig(Path(__file__).with_name('passive-relay-100km.png'), dpi=190, facecolor='white')


if __name__ == '__main__':
    main()
