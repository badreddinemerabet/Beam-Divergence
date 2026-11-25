"""Recompute the common 100 km benchmarks from saved phase profiles and input settings."""
from importlib import import_module
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
project = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project))
solver = import_module("improve-phase-shaper-100km")
uniform = import_module("rank-optical-elements-100km")
shaper = solver.m
sim = solver.sim
receiver_radius = .15
dist = 100_000.


def phases(paths, radius_factor):
    return [tuple(np.loadtxt(project / path, usecols=(0, 1), unpack=True) /
                  np.array([[radius_factor], [1.]])) for path in paths]


def stats(tx, u, w, field, *, receiver_radius_m=receiver_radius):
    scale = np.pi * tx / (shaper.WAVELENGTH * dist)
    pupil = w * u * field
    launched = 2 * (w * u) @ abs(field)**2
    t, wt = sim.nodes(40)

    def radial(s):
        return abs(sim.j0(np.outer(np.atleast_1d(s), u)) @ pupil)**2

    def disk(s):
        return 2 * s**2 * ((t * wt) @ radial(s * t))

    diameters = []
    for fraction in (.5, .8, .9):
        low, high = 0., 12.
        assert disk(high) > fraction * launched
        for _ in range(32):
            mid = (low + high) / 2
            if disk(mid) < fraction * launched:
                low = mid
            else:
                high = mid
        diameters.append((low + high) / scale)
    sample = np.linspace(0, 12, 4001)
    intensity = radial(sample)
    first_below = np.flatnonzero(intensity <= .5 * intensity[0])[0]
    j = slice(first_below - 1, first_below + 1)
    fwhm = 2 * np.interp(.5 * intensity[0], intensity[j][::-1], sample[j][::-1]) / scale
    return [fwhm, *diameters, 1000 * disk(scale * receiver_radius_m), 100 * launched]


def gaussian(tx, beta, focused, u):
    phase = 0 if focused else np.pi * (tx / 2)**2 / (shaper.WAVELENGTH * dist)
    return np.sqrt(2 * beta) * np.exp((-beta + 1j * phase) * u**2)


def gaussian_pair(clear, gap, profiles, u):
    out = solver.gap_field(clear, gap, profiles[:1], u, 144)[:, 0]
    return np.sqrt(2 * solver.BETA) * out * np.exp(1j * np.interp(u, *profiles[1]))


def saved_designs():
    u, w = sim.nodes(96)
    v, vw = shaper.panel_nodes(1., 144)
    compact = phases(["compact-45cm-mask-1.dat", "compact-45cm-mask-2.dat"], 500 * shaper.A)
    retuned = phases(["retuned-100km-first-phase.dat", "retuned-100km-second-phase.dat"], 1000 * shaper.A)
    receiver_matched = phases(["receiver-matched-phase-1.dat", "receiver-matched-phase-2.dat"], 1000 * shaper.A)
    designs = []
    for name, tx, beta, focused in (
        ("30 cm baseline collimated Gaussian", .30, solver.BETA, False),
        ("30 cm 100 km-focused tuned Gaussian", .30, solver.BETA, True),
        ("45 cm collimated Gaussian", .45, 1.11270, False),
        ("45 cm focused Gaussian", .45, 1.11270, True),
        ("60 cm focused Gaussian", .60, 1.11270, True),
        ("65 cm focused Gaussian", .65, 1.11270, True),
        ("70 cm collimated Gaussian", .70, 1.451845, False),
        ("90 cm focused Gaussian", .90, 1.11270, True),
    ):
        designs.append((name, tx, u, w, gaussian(tx, beta, focused, u)))
    designs += [
        ("30 cm original Gaussian input phase plates", .30, v, vw,
         np.sqrt(2 * solver.BETA) * solver.original(v, 144)[:, 0]),
        ("30 cm retuned Gaussian input phase plates", .30, v, vw, gaussian_pair(1.85, .45, retuned, v)),
        ("45 cm compact Gaussian input phase plates", .45, v, vw, gaussian_pair(1.85, .45, compact, v)),
        ("65 cm uniform input, clear opening", .65, u, w, np.exp(1j * uniform.FREE_PHASE * u**2)),
        ("65 cm uniform input, single focusing optic", .65, u, w, np.ones_like(u)),
        ("65 cm uniform input, absorbing mask + focus", .65, u, w, np.exp(-uniform.APODIZER_TAPER * u**2)),
        ("65 cm uniform input, two-element shaper + focus", .65,
         *uniform.pair_pupil((.25, 1., 1.03), uniform.sample_pair((.25, 1., 1.03)), 144)),
        ("65 cm uniform input, receiver-matched shaper + focus", .65,
         *uniform.pair_pupil((.34,), receiver_matched, 144)),
    ]
    return designs


def main():
    values = {name: stats(tx, u, w, field) for name, tx, u, w, field in saved_designs()}
    for name, result in values.items():
        print(name, " | ", " | ".join(f"{value:.6f}" for value in result))
    for name, known in (
        ("30 cm baseline collimated Gaussian", [2.63772882, 25.06196409]),
        ("30 cm original Gaussian input phase plates", [5.04259, 30.54052]),
        ("45 cm compact Gaussian input phase plates", [1.74921159, 62.52419679]),
        ("65 cm uniform input, receiver-matched shaper + focus", [1.30317974, 130.03188678]),
    ):
        np.testing.assert_allclose(values[name][3:5], known, rtol=5e-6)


if __name__ == "__main__":
    main()
