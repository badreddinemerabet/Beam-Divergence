"""Compare optical elements driven by one uniform circular input at 4 µm."""
from importlib import import_module
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np


sys.dont_write_bytecode = True
shaper = import_module("two-phase-shaper")
previous = import_module("simulate-collimated-gaussians-100km")
sim = shaper.sim
OUT = Path(__file__).resolve().parent
TX = .65
RX = .30
Z = 100_000.
SCALE = np.pi * TX / (shaper.WAVELENGTH * Z)
FREE_PHASE = SCALE * TX / 4
APODIZER_TAPER = 1.11270


def disk_power(s, u, pupil):
    """Power in a centered disk, normalized to one incident watt."""
    t, wt = sim.nodes(48)
    field = sim.j0(s * np.outer(t, u)) @ pupil
    return 2 * s**2 * ((t * wt) @ abs(field)**2)


def metrics(u, w, field):
    pupil = w * u * field
    launched = 2 * np.dot(w * u, abs(field)**2)
    target = .9 * launched
    low, high = 0., 12.
    if disk_power(high, u, pupil) < target:
        raise RuntimeError("The integration range does not include 90% of launched power.")
    for _ in range(35):
        mid = (low + high) / 2
        if disk_power(mid, u, pupil) < target:
            low = mid
        else:
            high = mid
    return np.array([(low + high) / SCALE, 1000 * disk_power(SCALE * RX / 2, u, pupil), launched])


def estimate_batch(u, w, fields, c, kernel):
    """Estimate D90 on a screen for fast ranking before quadrature refinement."""
    pupil = (u * w)[:, None] * fields
    launch = 2 * ((u * w) @ abs(fields)**2)
    density = 2 * c[:, None] * abs(kernel @ pupil)**2
    bands = .5 * np.diff(c)[:, None] * (density[1:] + density[:-1])
    cumulative = np.vstack((np.zeros(fields.shape[1]), np.cumsum(bands, axis=0)))
    diameters = [2 * np.interp(.9 * p, col, c, right=np.inf) / SCALE
                 for p, col in zip(launch, cumulative.T)]
    return np.array(diameters), 1000 * disk_power(SCALE * RX / 2, u, pupil)


def best_one_plate(u, w):
    # Search for quadratic and quartic corrections beyond conventional focus.
    # Complex conjugation preserves radial intensity, so one sign of quartic suffices.
    c = np.linspace(0., 12., 1201)
    kernel = sim.j0(np.outer(c, u))
    best = (0., 0.)
    for b, d in ((np.arange(-16., 17., 1.), np.arange(0., 13., 1.)),
                 (np.arange(-1., 1.01, .10), np.arange(-1., 1.01, .10))):
        coeff = np.array([(p + best[0], q + best[1]) for p in b for q in d])
        fields = np.exp(1j * (np.outer(u**2, coeff[:, 0]) + np.outer(u**4, coeff[:, 1])))
        widths, receive = estimate_batch(u, w, fields, c, kernel)
        within_resolution = np.flatnonzero(widths <= widths.min() + .0001)
        best = tuple(coeff[within_resolution[np.argmax(receive[within_resolution])]])
    return best


def first_phase(u, gap, taper, margin):
    """Map cumulative uniform input power into a Gaussian-tapered output pupil."""
    r = np.linspace(0., 1., 8193)
    target_r = margin * np.sqrt(-np.log1p(r**2 * np.expm1(-2 * taper)) / (2 * taper))
    q = np.pi * shaper.A**2 / (shaper.WAVELENGTH * gap)
    gradient = 2 * q * (target_r - r)
    phase = np.r_[0., np.cumsum(.5 * (gradient[1:] + gradient[:-1]) * np.diff(r))]
    return np.interp(u, r, phase)


def after_gap(v, gap, u, w, phases):
    q = np.pi * shaper.A**2 / (shaper.WAVELENGTH * gap)
    pupil = (u * w * np.exp(1j * q * u**2))[:, None] * np.exp(1j * phases)
    h = sim.j0(2 * q * np.outer(v, u)) @ pupil
    return (-2j * q * np.exp(1j * q * v**2))[:, None] * h


def search_pair():
    u, w = shaper.panel_nodes(1., 64)
    c = np.linspace(0., 12., 1001)
    kernel = sim.j0(np.outer(c, u))
    trials = []
    for gap in (.25, .45, .65, .90):
        designs = [(gap, taper, margin) for taper in (.85, 1., 1.11, 1.2, 1.35)
                   for margin in (.985, 1., 1.015, 1.03)]
        phase = np.stack([first_phase(u, *design) for design in designs], axis=1)
        fields = abs(after_gap(u, gap, u, w, phase))
        widths, receive = estimate_batch(u, w, fields, c, kernel)
        trials.extend(zip(designs, widths, receive))
    best_width = min(width for _, width, _ in trials)
    near_best = [trial for trial in trials if trial[1] <= 1.005 * best_width]
    return max(near_best, key=lambda trial: trial[2])[0], len(trials)


def sample_pair(design):
    first = np.linspace(0., 1., 4001)
    second = np.linspace(0., 1., 4001)
    first_values = first_phase(first, *design)
    u, w = shaper.panel_nodes(1., 128)
    arrived = after_gap(second, design[0], u, w, np.interp(u, first, first_values)[:, None])[:, 0]
    second_values = -np.unwrap(np.angle(arrived))
    second_values -= second_values[0]
    return (first, first_values), (second, second_values)


def pair_pupil(design, profiles, panels):
    u, w = shaper.panel_nodes(1., panels)
    phase = np.interp(u, *profiles[0])[:, None]
    field = after_gap(u, design[0], u, w, phase)[:, 0] * np.exp(1j * np.interp(u, *profiles[1]))
    return u, w, field


def pair_metrics(design, profiles, panels):
    return metrics(*pair_pupil(design, profiles, panels))


def plot(names, values, reference):
    fig, ax = plt.subplots(figsize=(10.7, 5.4))
    fig.subplots_adjust(left=.105, right=.96, top=.78, bottom=.17)
    fig.text(.105, .925, "Optical elements for a narrower beam at 100 km", fontsize=21, weight="bold", color="#193543")
    fig.text(.105, .853, "4 µm  ·  65 cm transmitter  ·  30 cm receiver  ·  Equal power into each design",
             fontsize=10, color="#435b68")
    colors = ("#007f82", "#b4582c", "#2d7295", "#7b8794")
    offsets = ((9, -16), (9, 2), (-9, 12), (9, -12))
    for (d90, received, _), name, color, offset in zip(values, names, colors, offsets):
        ax.scatter(d90, received, color=color, s=75, zorder=3)
        ax.annotate(name, (d90, received), xytext=offset, textcoords="offset points", color=color,
                    ha="right" if offset[0] < 0 else "left", fontsize=9)
    ax.scatter(*reference, marker="x", color="#4a5865", s=65, lw=1.5)
    ax.annotate("Original 30 cm Gaussian", reference, xytext=(-8, 7), textcoords="offset points",
                ha="right", fontsize=9, color="#4a5865")
    ax.set(xlabel="D₉₀ at 100 km (m)  ·  Smaller is better", ylabel="Receiver power (mW per incident watt)",
           xlim=(1.05, max(2.86, values[:, 0].max() + .20)), ylim=(0, 158))
    ax.grid(alpha=.22)
    ax.spines[["top", "right"]].set_visible(False)
    fig.text(.105, .052, "Diffraction, aperture clipping and mask attenuation included. Ideal optical surfaces.",
             fontsize=9, color="#435b68")
    fig.savefig(OUT / "optical-element-comparison-100km.png", dpi=210)
    plt.close(fig)


def main():
    u, w = sim.nodes(80)
    b, d = best_one_plate(u, w)
    control = metrics(u, w, np.exp(1j * FREE_PHASE * u**2))
    focused = metrics(u, w, np.ones_like(u))
    shaped_plate = metrics(u, w, np.exp(1j * (b * u**2 + d * u**4)))
    filtered = metrics(u, w, np.exp(-APODIZER_TAPER * u**2))
    np.testing.assert_allclose(focused[1] / 1000, previous.model.airy(SCALE * RX / 2), rtol=1e-9)
    np.testing.assert_allclose(filtered[2], -np.expm1(-2 * APODIZER_TAPER) / (2 * APODIZER_TAPER), rtol=1e-9)
    design, count = search_pair()
    tables = sample_pair(design)
    pair = pair_metrics(design, tables, 160)
    np.testing.assert_allclose(pair, pair_metrics(design, tables, 128), rtol=7e-5)
    if pair[2] > 1.00001:
        raise RuntimeError("Pair launches more power than enters the design.")
    reference = previous.propagation(.30, previous.model.BETA, Z, 80)[0]
    labels = ("Two-element shaper", "Absorbing mask + focus", "Single focusing optic", "Clear opening")
    data = np.stack((pair, filtered, shaped_plate, control))
    print(f"Phase-plate residual quadratic, quartic (rad): {b:.6g}, {d:.6g}", flush=True)
    print(f"Two-element gap/taper/margin, selected from {count} designs: {design}", flush=True)
    print(f"Original 30 cm (D90 m, mW/W): {reference}", flush=True)
    print(f"Uniform focused cross-check (D90 m, mW/W, launch fraction): {focused}", flush=True)
    for label, (d90, rx, launched) in zip(labels, data):
        print(f"{label}: D90={d90:.9f} m, receive={rx:.9f} mW/W, launch={launched:.9f}", flush=True)
    for offset in (-.001, .001):
        shifted = (design[0] + offset, *design[1:])
        d90, rx, _ = pair_metrics(shifted, tables, 128)
        print(f"Fixed plates with {1000 * offset:+.0f} mm spacing error: D90={d90:.6f} m, receive={rx:.5f} mW/W",
              flush=True)
    plot(labels, data, reference)


if __name__ == "__main__":
    main()
