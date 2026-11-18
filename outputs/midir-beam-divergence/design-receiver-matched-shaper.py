"""Design a circular phase pair around receiver power and an encircled-power limit."""
from importlib import import_module
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np


sys.dont_write_bytecode = True
model = import_module("rank-optical-elements-100km")
SIM = model.sim
GAP_OFFSETS = np.array([-.005, 0., .005])
CORRECTIONS = ((0., 1., 0.), (1., 2., 1.))


def disk_operator(diameter, u, w):
    s = model.SCALE * diameter / 2
    t, wt = SIM.nodes(64)
    hankel = s * np.sqrt(t * wt)[:, None] * SIM.j0(s * np.outer(t, u)) * np.sqrt(u * w)
    return hankel.T @ hankel


def receiver_matched_pupil(d90, u, w):
    inner = disk_operator(model.RX, u, w)
    outer = disk_operator(d90, u, w)

    def mode(weight):
        values, vectors = np.linalg.eigh(inner + weight * outer)
        pupil = vectors[:, -1]
        return values[-1], pupil, pupil @ outer @ pupil

    low, high = 0., 1.
    while mode(high)[2] < .90:
        high *= 2
        if high > 1e5:
            raise ValueError(f"Infeasible D90 target: {d90} m")
    for _ in range(34):
        mid = (low + high) / 2
        if mode(mid)[2] < .90:
            low = mid
        else:
            high = mid
    eigenvalue, pupil, capture = mode(high)
    np.testing.assert_allclose(capture, .9, atol=2e-9)
    pupil = pupil / np.sqrt(u * w)
    if np.any(pupil * pupil[0] <= 0):
        raise ValueError("This remapper requires a positive target amplitude.")
    fit = np.polynomial.Polynomial.fit(u**2, np.log(pupil / pupil[0]), 4, domain=[0, 1])
    return fit, 1000 * (eigenvalue - .90 * high)


def first_phase(u, gap, profile, guard):
    target_radius = np.linspace(0., guard, 12289)
    density = target_radius * np.exp(2 * profile(target_radius**2))
    cumulative = np.r_[0., np.cumsum(.5 * np.diff(target_radius) * (density[:-1] + density[1:]))]
    input_radius = np.linspace(0., 1., 8193)
    mapped_radius = np.interp(input_radius**2, cumulative / cumulative[-1], target_radius)
    q = np.pi * model.shaper.A**2 / (model.shaper.WAVELENGTH * gap)
    gradient = 2 * q * (mapped_radius - input_radius)
    phase = np.r_[0., np.cumsum(.5 * np.diff(input_radius) * (gradient[:-1] + gradient[1:]))]
    return np.interp(u, input_radius, phase)


def correction(waves, weights):
    # Each gap contributes its field after removing a constant phase offset.
    aligned = waves * np.exp(-1j * np.angle(waves[:, :1]))
    return -np.angle(np.tensordot(weights, aligned, axes=1))


def search(profiles, limit):
    u, w = model.shaper.panel_nodes(1., 64)
    c = np.linspace(0., 12., 1201)
    kernel = SIM.j0(np.outer(c, u))
    candidates = []
    for gap in (.13, .18, .22, .25, .34):
        designs = [(target, gap, guard) for target in profiles for guard in (1., 1.015, 1.03, 1.045)]
        first = np.column_stack([first_phase(u, gap, profiles[target], guard) for target, _, guard in designs])
        waves = np.array([model.after_gap(u, gap + offset, u, w, first) for offset in GAP_OFFSETS])
        for weights in CORRECTIONS:
            flat = waves * np.exp(1j * correction(waves, weights))[None, :, :]
            estimates = [model.estimate_batch(u, w, field, c, kernel) for field in flat]
            widths, powers = np.array(estimates).transpose(1, 0, 2)
            for i, design in enumerate(designs):
                candidates.append((design, weights, max(widths[:, i]), min(powers[:, i])))
    admissible = [item for item in candidates if item[2] <= limit + .0005]
    return sorted(admissible, key=lambda item: item[3], reverse=True)[:6], len(candidates)


def freeze_pair(design, weights, profile):
    _, gap, guard = design
    r = np.linspace(0., 1., 4001)
    first = first_phase(r, gap, profile, guard)
    u, w = model.shaper.panel_nodes(1., 144)
    phase = np.interp(u, r, first)[:, None]
    waves = np.array([model.after_gap(r, gap + offset, u, w, phase)[:, 0] for offset in GAP_OFFSETS])
    second = np.unwrap(correction(waves, weights))
    return (r, first), (r, second - second[0])


def evaluate(gap, profiles, offsets, panels):
    return np.array([model.pair_metrics((gap + delta,), profiles, panels) for delta in offsets])


def export(design, phase_tables, weights):
    _, gap, _ = design
    for number, (radius, phase) in enumerate(phase_tables, 1):
        header = (
            f"Receiver-matched numerical phase prescription, plate {number}, 4.000 um.\n"
            f"Uniform input amplitude over 30 mm diameter; clear diameter of each plate is 30 mm.\n"
            f"Nominal free-space gap {1000 * gap:.3f} mm; simulated spacing perturbation +/-5 mm.\n"
            f"Second-plate correction weights at gaps (minus, nominal, plus): {weights}.\n"
            "Map the second-plate pupil to the 650 mm launch opening; apply ordinary focus at 100 km.\n"
            "Phase and OPD are relative to the center; these are scalar thin-element prescriptions.\n"
            "radius_mm  unwrapped_phase_rad  relative_opd_um"
        )
        np.savetxt(model.OUT / f"receiver-matched-phase-{number}.dat",
                   np.c_[1000 * model.shaper.A * radius, phase, 1e6 * model.shaper.WAVELENGTH * phase / (2 * np.pi)],
                   header=header, fmt="%.9f")


def plot(offsets, old, new, limit, ceilings):
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.3, 4.8))
    fig.subplots_adjust(left=.09, right=.963, top=.76, bottom=.20, wspace=.29)
    fig.text(.09, .94, "Receiver-matched phase plates at 100 km", fontsize=21, weight="bold", color="#183542")
    fig.text(.09, .86, "4 µm  ·  65 cm transmitter  ·  30 cm receiver  ·  Diffraction only", fontsize=10, color="#435b68")
    labels = ("Previous phase pair", "Receiver-matched pair")
    for values, color, label in zip((old, new), ("#356c91", "#ad4e26"), labels):
        left.plot(offsets * 1000, values[:, 0], "o-", color=color, lw=1.9, ms=4, label=label)
        right.plot(offsets * 1000, values[:, 1], "o-", color=color, lw=1.9, ms=4, label=label)
    left.axhline(limit, color="#6a7380", ls="--", lw=1.1, label="50% reduction limit")
    right.axhline(ceilings[-1], color="#6a7380", ls="--", lw=1.1, label="Ideal pupil at the limit")
    left.set(title="Beam spread with a spacing error", ylabel="D₉₀ (m)")
    right.set(title="Receiver power with a spacing error", ylabel="mW per incident watt")
    for ax in (left, right):
        ax.set_xlabel("Error in spacing between phase plates (mm)")
        ax.grid(alpha=.22)
        ax.spines[["right", "top"]].set_visible(False)
    left.legend(frameon=False, fontsize=8, loc="best")
    right.legend(frameon=False, fontsize=8, loc="upper right", bbox_to_anchor=(1., .91))
    fig.text(.09, .045, "Each simulated pair uses fixed phase profiles across all spacing offsets.",
             fontsize=9, color="#435b68")
    fig.savefig(model.OUT / "receiver-matched-shaper-100km.png", dpi=210)
    plt.close(fig)


def main():
    baseline = model.previous.propagation(.30, model.previous.model.BETA, model.Z, 80)[0]
    limit = .5 * baseline[0]
    old_design = (.25, 1., 1.03)
    old_tables = model.sample_pair(old_design)
    u, w = SIM.nodes(72)
    targets = (1.212, 1.221, 1.245, 1.275, 1.305, limit)
    ideals = {target: receiver_matched_pupil(target, u, w) for target in targets}
    print("Ideal radial-pupil limits (D90 m, mW/W launched):",
          [(target, value) for target, (_, value) in ideals.items()], flush=True)

    candidates, count = search({target: fit for target, (fit, _) in ideals.items()}, limit)
    offsets = np.linspace(-.005, .005, 11)
    old = evaluate(old_design[0], old_tables, offsets, 112)
    finalists = []
    for design, weights, _, _ in candidates:
        tables = freeze_pair(design, weights, ideals[design[0]][0])
        results = evaluate(design[1], tables, GAP_OFFSETS, 112)
        if max(results[:, 0]) <= limit:
            finalists.append((design, weights, tables, min(results[:, 1])))
    finalists.sort(key=lambda item: item[3], reverse=True)
    for design, weights, tables, _ in finalists:
        new = evaluate(design[1], tables, offsets, 144)
        if max(new[:, 0]) <= limit:
            break
    else:
        raise RuntimeError("No design passed the full spacing sweep.")
    np.testing.assert_allclose(new[::5], evaluate(design[1], tables, GAP_OFFSETS, 168), rtol=1e-5)
    np.testing.assert_allclose(old[5, :2], [1.22095681, 126.1380837], rtol=5e-6)
    print(f"Searched {count} phase-pair settings; winning (target, gap, guard): {design}, weights {weights}", flush=True)
    for name, values in (("Previous", old), ("Receiver-matched", new)):
        print(f"{name} nominal D90 (m), receiver (mW/W), launch fraction: {values[5]}", flush=True)
        print(f"{name} worst observed D90 and receiver power: {max(values[:, 0]):.7f} m, "
              f"{min(values[:, 1]):.7f} mW/W", flush=True)
    nominal_only = freeze_pair(design, CORRECTIONS[0], ideals[design[0]][0])
    a = evaluate(design[1], nominal_only, GAP_OFFSETS, 112)
    print(f"Nominal-only correction at the selected geometry: worst D90={max(a[:, 0]):.7f} m, "
          f"minimum power={min(a[:, 1]):.7f} mW/W across the three design spacings", flush=True)
    ceilings = [value for _, value in ideals.values()]
    export(design, tables, weights)
    plot(offsets, old, new, limit, ceilings)


if __name__ == "__main__":
    main()
