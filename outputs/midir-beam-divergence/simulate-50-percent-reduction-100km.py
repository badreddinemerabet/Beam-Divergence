"""Optimize circular Gaussian launches for a 50% D90 reduction at 100 km and 4 µm."""
from importlib import import_module
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np


sys.dont_write_bytecode = True
previous = import_module("simulate-collimated-gaussians-100km")
OUT = Path(__file__).resolve().parent
DISTANCE = 100_000.
FOCUSED_BETA = 1.11270


def collimated_optimum(tx):
    def width(beta):
        return previous.propagation(tx, beta, DISTANCE, 48)[0][0]

    grid = np.linspace(.65, 4.25, 13)
    index = int(np.argmin([width(beta) for beta in grid]))
    if not 0 < index < len(grid) - 1:
        raise RuntimeError(f"Fill optimum for {tx} m is outside the search range.")
    low, high = grid[index - 1], grid[index + 1]
    ratio = (np.sqrt(5) - 1) / 2
    left, right = high - ratio * (high - low), low + ratio * (high - low)
    d_left, d_right = width(left), width(right)
    for _ in range(19):
        if d_left <= d_right:
            high, right, d_right = right, left, d_left
            left = high - ratio * (high - low)
            d_left = width(left)
        else:
            low, left, d_left = left, right, d_right
            right = low + ratio * (high - low)
            d_right = width(right)
    return (low + high) / 2


def figure(apertures, widths, cases, target):
    navy, teal, orange, grey = "#233f51", "#007e80", "#b75326", "#748491"
    fig, (sweep, arrival) = plt.subplots(1, 2, figsize=(11.4, 4.9))
    fig.subplots_adjust(left=.081, right=.972, top=.75, bottom=.18, wspace=.30)
    fig.text(.081, .935, "Halving beam spread at 100 km", fontsize=22, weight="bold", color=navy)
    fig.text(.081, .855, "4 µm  ·  Circular transmitter apertures  ·  Diffraction only", fontsize=10.5, color=navy)
    for curve, color, label in zip(widths.T, (teal, orange), ("Collimated", "Focused at 100 km")):
        sweep.plot(100 * apertures, curve, "o-", color=color, lw=1.9, ms=4, label=label)
    sweep.axhline(target, color=grey, ls="--", lw=1.2, label="50% target")
    sweep.scatter([30], [cases[0][1][0]], color=navy, s=42, zorder=4, label="Original 30 cm baseline")
    sweep.set(title="What transmitter size meets the target?", xlabel="Clear transmitter diameter (cm)",
              ylabel="D₉₀ at 100 km (m)", xlim=(27, 97), ylim=(.65, 2.82))
    sweep.legend(frameon=False, loc="upper right", fontsize=8.5)

    diameters = np.linspace(0., 3.1, 3001)
    radius = diameters / 2
    for (beta, (d90, _), irradiance, label), color in zip(cases, (navy, teal, orange)):
        integrand = 2 * np.pi * radius * irradiance(radius)
        bands = .5 * np.diff(radius) * (integrand[1:] + integrand[:-1])
        fraction = np.r_[0., np.cumsum(bands)] / -np.expm1(-2 * beta)
        np.testing.assert_allclose(np.interp(d90, diameters, fraction), .9, atol=2e-6)
        arrival.plot(diameters, 100 * fraction, color=color, lw=2.0, label=f"{label} · {d90:.2f} m")
        arrival.scatter(d90, 90, color=color, zorder=4, s=26)
    arrival.axhline(90, color=grey, ls="--", lw=1.2)
    arrival.set(title="How much power fits inside each circle?", xlabel="Circle diameter at 100 km (m)",
                ylabel="Launched power enclosed (%)", xlim=(0, 3.1), ylim=(0, 103))
    arrival.legend(frameon=False, loc="lower right", fontsize=8.5)
    for ax in (sweep, arrival):
        ax.grid(alpha=.22)
        ax.set_axisbelow(True)
        ax.spines[["right", "top"]].set_visible(False)
    fig.savefig(OUT / "fifty-percent-reduction-100km.png", dpi=210)
    plt.close(fig)


def main():
    apertures = np.array([.30, .40, .45, .50, .55, .60, .65, .70, .75, .80, .90, .95])
    betas = {round(tx, 2): collimated_optimum(tx) for tx in apertures}
    widths = np.array([
        [previous.propagation(tx, beta, DISTANCE, 64, focus_m)[0][0]
         for beta, focus_m in ((betas[round(tx, 2)], np.inf), (FOCUSED_BETA, DISTANCE))]
        for tx in apertures
    ])
    cases = []
    bench_scale = .01
    for tx, beta, focus_m, label in (
        (.30, previous.model.BETA, np.inf, "30 cm baseline"),
        (.70, betas[.70], np.inf, "70 cm collimated"),
        (.65, FOCUSED_BETA, DISTANCE, "65 cm focused"),
        (.90, FOCUSED_BETA, DISTANCE, "90 cm focused"),
    ):
        metrics, irradiance = previous.propagation(tx, beta, DISTANCE, 96, focus_m)
        low_resolution = previous.propagation(tx, beta, DISTANCE, 64, focus_m)[0]
        np.testing.assert_allclose(metrics, low_resolution, rtol=1e-8)
        bench = previous.propagation(
            tx * bench_scale, beta, DISTANCE * bench_scale**2, 96,
            focus_m * bench_scale**2, receiver_radius=previous.RECEIVER_RADIUS * bench_scale,
        )[0]
        np.testing.assert_allclose(bench, metrics * [bench_scale, 1], rtol=1e-8)
        cases.append((beta, metrics, irradiance, label))
        print(f"{label}: 1/e^2 launch diameter {100 * tx / np.sqrt(beta):.6f} cm, "
              f"D90 {metrics[0]:.9f} m, received power {metrics[1]:.7f} mW/W", flush=True)
    target = .5 * cases[0][1][0]
    latest_45_cm = previous.propagation(.45, 1.11270, DISTANCE, 64)[0][0]
    assert all(metrics[0] < target for _, metrics, _, _ in cases[1:])
    assert cases[3][1][0] < .5 * latest_45_cm
    print(f"50% threshold versus the original baseline: {target:.9f} m", flush=True)
    print("Aperture m, optimum beta for collimation, collimated D90 m, focused D90 m", flush=True)
    for tx, (flat, focus) in zip(apertures, widths):
        print(f"{tx:.2f} {betas[round(tx, 2)]:.6f} {flat:.9f} {focus:.9f}", flush=True)
    figure(apertures, widths, cases[:3], target)


if __name__ == "__main__":
    main()
