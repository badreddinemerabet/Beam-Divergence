"""Measure compact-plate receiver power and arrival widths at 100 km."""

import argparse
from importlib import import_module
from pathlib import Path
import sys

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receiver-diameters", type=float, nargs="+", default=[.30, .90],
                        help="Centered receiver diameters in meters.")
    args = parser.parse_args()
    if any(not np.isfinite(size) or size <= 0 for size in args.receiver_diameters):
        parser.error("Receiver diameters must be finite positive numbers.")
    sys.dont_write_bytecode = True
    project = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(project))
    model = import_module("consolidate-100km-beam-metrics")
    u, w = model.shaper.panel_nodes(1., 144)
    phases = model.phases(["compact-45cm-mask-1.dat", "compact-45cm-mask-2.dat"], 500 * model.shaper.A)
    field = model.gaussian_pair(1.85, .45, phases, u)
    for diameter in args.receiver_diameters:
        fwhm, d50, d80, d90, received, launch = model.stats(
            .45, u, w, field, receiver_radius_m=diameter / 2)
        fraction = received / 1000
        if diameter == .30:
            np.testing.assert_allclose(received, 62.52419679, atol=.0001)
        if diameter == .90:
            np.testing.assert_allclose(received, 448.36267225, atol=.0002)
        print(f"Receiver diameter {diameter:.3f} m, radius {diameter/2:.3f} m")
        print(f"FWHM {fwhm:.6f} m, half-width {fwhm/2:.6f} m")
        print(f"D50 {d50:.6f} m, D80 {d80:.6f} m, D90 {d90:.6f} m")
        print(f"Launched {launch:.6f}% of input, collected {received:.6f} mW per input W")
        print(f"Received/input {100*fraction:.6f}% = {10*np.log10(fraction):.6f} dB")


if __name__ == "__main__":
    main()
