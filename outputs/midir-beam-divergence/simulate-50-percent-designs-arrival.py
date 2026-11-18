"""Plot the original and two 50%-reduction designs along the 100 km link."""
from importlib import import_module
import sys

import numpy as np


sys.dont_write_bytecode = True
solver = import_module("simulate-collimated-gaussians-100km")
DESIGNS = (
    (.30, solver.model.BETA, np.inf),
    (.70, 1.451845, np.inf),
    (.65, 1.11270, 100_000.),
)
LABELS = ("30 cm collimated baseline", "70 cm collimated", "65 cm focused at 100 km")
COLORS = ("#29465b", "#057879", "#b54d26")


def field_width(irradiance, fraction, search_limit):
    target = fraction * irradiance(0)[0]
    radii = np.linspace(0., search_limit, 401)
    crossings = np.flatnonzero(irradiance(radii) <= target)
    if not crossings.size or crossings[0] == 0:
        raise RuntimeError("The arrival profile does not bracket the intensity threshold.")
    index = crossings[0]
    low, high = radii[index - 1:index + 1]
    for _ in range(30):
        mid = (low + high) / 2
        if irradiance(mid)[0] > target:
            low = mid
        else:
            high = mid
    return low + high


def run(distances_km, nodes):
    return [[solver.propagation(tx, beta, distance * 1000, nodes, focus_m)
             for tx, beta, focus_m in DESIGNS] for distance in distances_km]


def main():
    distances_km = np.arange(10, 101, 5)
    coarse = np.array([[result for result, _ in rows] for rows in run(distances_km, 64)])
    refined = run(distances_km, 112)
    results = np.array([[result for result, _ in rows] for rows in refined])
    np.testing.assert_allclose(results, coarse, rtol=2e-8)
    np.testing.assert_allclose(results[-1, :, 0], [2.637728823, 1.261443375, 1.210150991], rtol=1e-8)

    arrival = [irradiance for _, irradiance in refined[-1]]
    for label, metrics, irradiance in zip(LABELS, results[-1], arrival):
        d90, received = metrics
        radius = np.linspace(0., solver.RECEIVER_RADIUS, 701)
        power_check = 1000 * np.trapezoid(2 * np.pi * radius * irradiance(radius), radius)
        np.testing.assert_allclose(power_check, received, rtol=1e-6)
        print(f"{label}: D90 {d90:.7f} m, FWHM {field_width(irradiance, .5, d90 / 2):.7f} m, "
              f"peak {irradiance(0)[0]:.7f} W/m² per W input, {received:.7f} mW/W collected")

    print("Distance km, plus D90 m and collected mW/W for each design:")
    for distance, values in zip(distances_km, results):
        print(distance, *[f"{value:.6f}" for value in values.ravel()])
    solver.figure(
        distances_km, results, arrival, labels=LABELS, colors=COLORS,
        title="Beam arrival profiles at 100 km", filename="fifty-percent-designs-100km-arrival.png",
    )


if __name__ == "__main__":
    main()
