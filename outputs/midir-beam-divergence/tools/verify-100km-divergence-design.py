"""Compare practical launch designs and export the optional scaled phase plates."""
from importlib import import_module
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np


def root(function, target, upper):
    low, high = 0.0, upper
    for _ in range(38):
        middle = (low + high) / 2
        if function(middle) < target:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def concentration(model, c, nodes):
    """Maximum power fraction from the fundamental circular Slepian mode."""
    u, w = model.sim.nodes(nodes)
    measure = np.sqrt(u * w)
    operator = c * model.sim.j0(c * np.outer(u, u)) * np.outer(measure, measure)
    return float(np.max(abs(np.linalg.eigvalsh(operator)))**2)


def metrics(model, tx, u, w, field):
    """Return launch fraction, receiver power (mW/W), and D50/D80/D90 (m)."""
    pupil = ((u * w) * field)[:, None]
    launch = float(4 * model.BETA * ((u * w) @ abs(field)**2))
    scale = np.pi * tx / (model.m.WAVELENGTH * model.Z)

    def disk(s):
        return float(model.power(s, pupil, u, order=40)[0])

    widths = [2 * root(disk, p * launch, 12) / scale for p in (0.5, 0.8, 0.9)]
    return np.array([launch, 1000 * disk(scale * model.m.RX / 2), *widths])


def simulate(model, tables, panels):
    m = model.m
    u, w = m.panel_nodes(1., panels)
    g = 1.11270
    gaussian = np.exp(-g * u**2) * np.sqrt(g / model.BETA)
    a = .45 / 2
    free_space_phase = np.pi * a**2 / (m.WAVELENGTH * model.Z) * u**2
    shaped = model.gap_field(1.85, .45, [tables[0]], u, panels)[:, 0]
    shaped *= np.exp(1j * np.interp(u, *tables[1]))
    return np.stack([
        metrics(model, .30, u, w, np.exp(-model.BETA * u**2)),
        metrics(model, .45, u, w, gaussian * np.exp(1j * free_space_phase)),
        metrics(model, .45, u, w, gaussian),
        metrics(model, .45, u, w, shaped),
    ])


def export_plates(project, m, tables):
    paths = []
    for number, (u, phase) in enumerate(tables, start=1):
        path = project / f"compact-45cm-mask-{number}.dat"
        header = (
            f"Continuous radial thin-element phase prescription, plate {number}, wavelength 4.000 um.\n"
            "Compact realization: 112.5 mm plate-to-plate effective free-space gap.\n"
            "Collimated Gaussian 1/e^2 intensity diameter of 13.382 mm at plate 1.\n"
            "Plate 2 is imaged at 0.30x magnification onto a 4.5 mm bench launch stop.\n"
            "The ordinary 10 m launch focus is separate from these shaping phases.\n"
            "Phase and equivalent OPD are relative to the center. Radius is physical.\n"
            "radius_mm  unwrapped_phase_rad  relative_opd_um"
        )
        np.savetxt(path, np.c_[500 * m.A * u, phase, 1e6 * m.WAVELENGTH * phase / (2 * np.pi)],
                   header=header, fmt="%.9f")
        paths.append(path)
        print(f"Plate {number}: clear diameter {1000 * m.A * u[-1]:.5f} mm, "
              f"OPD excursion {1e6 * m.WAVELENGTH * np.ptp(phase) / (2 * np.pi):.5f} um")
    return paths


def figure(project, results, target):
    labels = ["30 cm\noriginal Gaussian", "45 cm\ncollimated Gaussian",
              "45 cm\nfocused Gaussian", "45 cm\nnew plates + focus"]
    colors = ["#758998", "#1c6c94", "#248886", "#af5427"]
    fig, axes = plt.subplots(1, 2, figsize=(11.7, 4.8))
    fig.subplots_adjust(left=.08, right=.98, top=.75, bottom=.20, wspace=.32)
    fig.text(.08, .94, "Reducing beam spread at 100 km", fontsize=22, weight="bold", color="#18303d")
    fig.text(.08, .86, "4 µm  ·  30 cm receiver  ·  equal input power  ·  diffraction only",
             fontsize=10.5, color="#435b68")
    values = [results[:, 4], results[:, 1]]
    titles = ["Diameter containing 90% of launched power", "Power collected by the receiver"]
    ylabels = ["D₉₀ (m)", "mW per incident watt"]
    for ax, data, title, ylabel in zip(axes, values, titles, ylabels):
        bars = ax.bar(labels, data, color=colors, width=.64, zorder=3)
        ax.bar_label(bars, fmt="%.3f" if ax is axes[0] else "%.2f", padding=4, fontsize=9)
        ax.set(title=title, ylabel=ylabel, ylim=(0, max(data) * 1.25))
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(axis="x", labelsize=8, length=0, pad=9)
        ax.grid(axis="y", alpha=.22)
    axes[0].axhline(target, color="#233c4b", ls="--", lw=1.1, label="30% reduction target")
    axes[0].legend(loc="upper right", frameon=False, fontsize=8)
    fig.text(.08, .039, "Widths use power after the launch stop. Receiver power uses input before clipping.",
             fontsize=9, color="#435b68")
    fig.savefig(project / "divergence-design-100km.png", dpi=210)
    plt.close(fig)


def main():
    project = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(project))
    model = import_module("improve-phase-shaper-100km")
    tables = model.make_tables((1.85, .45, 1.05, 1.002), 144)
    results = simulate(model, tables, 176)
    np.testing.assert_allclose(results, simulate(model, tables, 144), rtol=7e-5)
    np.testing.assert_allclose(results[[0, 3], 1], [25.12231, 62.524197], rtol=1e-6)
    target = 0.70 * results[0, 4]
    c90 = root(lambda c: concentration(model, c, 48), 0.9, 5)
    np.testing.assert_allclose(c90, root(lambda c: concentration(model, c, 80), 0.9, 5), rtol=1e-9)
    field_scale = 2 * model.m.WAVELENGTH * model.Z / np.pi
    print(f"All-field lower limit at 30 cm: {field_scale * c90 / .30:.9f} m")
    print(f"Target: {target:.9f} m; theoretical minimum clear aperture: {field_scale * c90 / target:.9f} m")
    print("Rows: 30cm Gaussian, 45cm collimated Gaussian, 45cm focused Gaussian, 45cm two plates.")
    print("Columns: launch fraction, power mW/W, D50, D80, D90 (m).")
    print(results)
    print("D90 reduction (%):", 100 * (1 - results[:, 4] / results[0, 4]))
    assert results[1, 4] < target and results[3, 4] < target
    paths = export_plates(project, model.m, tables)
    readback = []
    for path in paths:
        r_mm, phase = np.loadtxt(path, usecols=(0, 1), unpack=True)
        readback.append((r_mm / (500 * model.m.A), phase))
    np.testing.assert_allclose(results, simulate(model, readback, 144), rtol=7e-5)
    figure(project, results, target)


if __name__ == "__main__":
    main()
