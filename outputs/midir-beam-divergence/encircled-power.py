"""Compare encircled power for the focused top-hat and the Step 7 mask."""
from importlib import import_module
from pathlib import Path
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

sys.dont_write_bytecode = True
phase_mask = import_module("test-phase-mask")
sim = phase_mask.sim
OUTPUT = Path(__file__).resolve().parent
BEAMS = (phase_mask.REFERENCE, phase_mask.beam(-0.225, -1.175))
RECEIVER_CM = 100 * sim.CORE
PUPIL_RADIUS = sim.APERTURE
K = 2 * np.pi / sim.WAVELENGTH


def encircled_power(distance_km, radial_frequency, pupil_order, beams=BEAMS):
    """Integrate irradiance in disks. Shape: distance, beam, disk radius."""
    u, weights = sim.nodes(pupil_order)
    focus = np.array([beam.focus for beam in beams])
    quartic = np.array([beam.quartic for beam in beams])
    quadratic = K * PUPIL_RADIUS**2 / 2000 * (1 / distance_km[:, None] - focus)
    phase = quadratic[..., None] * u**2 + quartic[None, :, None] * u**4
    pupil = weights * u * np.exp(1j * phase)
    kernel = sim.j0(radial_frequency[:, None] * u).T

    # s = k*a*r/z and H(s) = integral_0^1 exp(i*phase(u)) J0(s*u) u du.
    # Unit launch power in the top-hat gives dP/ds = 2*s*|H(s)|^2.
    power_density = 2 * radial_frequency * ((pupil.real @ kernel)**2 + (pupil.imag @ kernel)**2)
    increments = (power_density[..., 1:] + power_density[..., :-1]) * np.diff(radial_frequency) / 2
    return np.concatenate((np.zeros(pupil.shape[:-1] + (1,)), np.cumsum(increments, axis=-1)), axis=-1)


def radius_cm(distance_km, radial_frequency):
    """Convert dimensionless radial frequency to physical radius."""
    return 100_000 * distance_km * radial_frequency / (K * PUPIL_RADIUS)


def half_power_diameters(distance_km, radial_frequency, encircled):
    if not np.isfinite(encircled).all() or np.any(encircled[..., -1] < 0.5):
        raise RuntimeError("The radius grid must resolve 50% of launched power.")
    s50 = np.array([[np.interp(0.5, curve, radial_frequency) for curve in pair]
                    for pair in encircled])
    return 2 * radius_cm(distance_km[:, None], s50)


def verify(distance_km, s, encircled, diameter_cm):
    delta_mm = 10 * (diameter_cm[:, 1] - diameter_cm[:, 0])
    indices = np.unique(np.r_[np.arange(0, len(distance_km), 20),
                               np.argmax(delta_mm), np.argmin(delta_mm), np.argmax(diameter_cm, axis=0)])
    refined_s = np.linspace(0, s[-1], 2 * len(s) - 1)
    refined = encircled_power(distance_km[indices], refined_s, 160)
    refined_diameter = half_power_diameters(distance_km[indices], refined_s, refined)
    diameter_error_mm = 10 * np.max(np.abs(refined_diameter - diameter_cm[indices]))
    power_error_pp = 100 * np.max(np.abs(refined[..., ::2] - encircled[indices]))

    # At its 10 km focus the uniform reference pupil has an Airy diffraction
    # pattern with encircled power 1 - J0(s)^2 - J1(s)^2. Compute both Bessel
    # functions independently using their angular integral representation.
    u, w = sim.nodes(128)
    theta = np.pi * u
    angles = s[::40, None] * np.sin(theta)
    airy_power = 1 - (np.cos(angles) @ w)**2 - (np.cos(theta - angles) @ w)**2
    airy_error_pp = 100 * np.max(np.abs(airy_power - encircled[-1, 0, ::40]))

    # The same disks at 1, 5 and 10 km must reproduce the Step 7 core powers.
    selected = [0, 160, 360]
    sampled_radius = radius_cm(distance_km[selected, None], s)
    receiver_power = np.array([[100 * np.interp(RECEIVER_CM, radii, curve) for curve in pair]
                               for radii, pair in zip(sampled_radius, encircled[selected])])
    expected = np.array([[17.38375, 12.62673], [5.31265, 5.14094], [1.37832, 1.36003]])
    core_error_pp = np.max(np.abs(receiver_power - expected))
    if max(diameter_error_mm, power_error_pp, airy_error_pp, core_error_pp) > 0.001:
        raise RuntimeError(f"Numerical check failed: {diameter_error_mm=}, {power_error_pp=}, "
                           f"{airy_error_pp=}, {core_error_pp=}")
    return diameter_error_mm, power_error_pp, airy_error_pp, core_error_pp


def draw_figure(distance_km, s, encircled, diameter_cm):
    blue, orange, ink, muted = "#126b97", "#ba4c1c", "#172b38", "#455e6f"
    styles = ((blue, "-"), (orange, (0, (5, 2.4))))
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "text.color": ink,
        "axes.labelcolor": ink, "axes.edgecolor": "#8c9da7",
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.color": muted, "ytick.color": muted, "grid.color": "#e2e9ed",
        "grid.linewidth": 0.7, "axes.titlepad": 8,
    })
    fig = plt.figure(figsize=(13, 7.8), facecolor="white")
    grid = fig.add_gridspec(2, 6, left=.076, right=.973, bottom=.124, top=.761,
                           hspace=.58, wspace=1.02)
    fig.text(.076, .953, "The quartic mask increases the 50% power diameter",
             fontsize=24, fontweight="bold", va="top")
    fig.text(.077, .895, "4 µm top-hat  •  15 cm transmitter  •  equal launched power  •  scalar Fresnel simulation",
             fontsize=12, color=muted, va="top")
    handles = [
        Line2D([], [], color=blue, lw=2.2, label="10 km focus only"),
        Line2D([], [], color=orange, lw=2.2, ls=styles[1][1], label="Quartic mask"),
        Line2D([], [], color="#61747e", lw=1.4, ls=":", label="2 cm receiver radius"),
    ]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.075, .86),
               frameon=False, ncol=3, handlelength=2.7, columnspacing=2.4,
               borderaxespad=0, fontsize=10.5)

    for col, (j, end, ticks) in enumerate(((0, 14, np.arange(0, 15, 2)),
                                           (160, 35, np.arange(0, 36, 5)),
                                           (360, 70, np.arange(0, 71, 10)))):
        ax = fig.add_subplot(grid[0, col*2:col*2+2])
        radii = radius_cm(distance_km[j], s)
        for index, (color, line) in enumerate(styles):
            ax.plot(radii, 100 * encircled[j, index], color=color, ls=line, lw=2.25, zorder=3)
            ax.plot(diameter_cm[j, index]/2, 50, "o", color=color, ms=4.5, mec="white", mew=.6, zorder=4)
        ax.axvline(RECEIVER_CM, color="#61747e", linestyle=":", linewidth=1.35, zorder=2)
        ax.axhline(50, color="#9cacb5", linestyle=(0, (4, 3)), linewidth=1, zorder=2)
        ax.set(xlim=(0, end), ylim=(0, 100), xticks=ticks, yticks=(0, 25, 50, 75, 100),
               xlabel="Radius from beam axis (cm)")
        ax.set_title(f"({chr(97 + col)})  {distance_km[j]:g} km", loc="left", fontweight="bold")
        if col == 0:
            ax.set_ylabel("Encircled power (% of launch)")
        else:
            ax.tick_params(labelleft=False)
        ax.grid(axis="y")
        ax.set_axisbelow(True)

    ax = fig.add_subplot(grid[1, :3])
    for index, (color, line) in enumerate(styles):
        ax.plot(distance_km, diameter_cm[:, index], color=color, ls=line, lw=2.25)
    ax.set(xlim=(1, 10), ylim=(0, 32), xticks=(1, 2, 4, 6, 8, 10), yticks=(0, 10, 20, 30),
           xlabel="Propagation distance (km)", ylabel="Diameter (cm)")
    ax.set_title("(d)  Diameter containing 50% of power", loc="left", fontweight="bold")
    ax.grid()
    ax.set_axisbelow(True)

    delta_mm = 10 * (diameter_cm[:, 1] - diameter_cm[:, 0])
    largest_gap = np.argmax(delta_mm)
    ax = fig.add_subplot(grid[1, 3:])
    ax.plot(distance_km, delta_mm, color=orange, lw=2.25)
    ax.scatter(distance_km[[largest_gap, -1]], delta_mm[[largest_gap, -1]],
               s=29, color=orange, edgecolor="white", linewidth=.6, zorder=4, clip_on=False)
    ax.annotate(f"{delta_mm[largest_gap]:.1f} mm at {distance_km[largest_gap]:.2f} km",
                (distance_km[largest_gap], delta_mm[largest_gap]),
                xytext=(20, -1), textcoords="offset points", va="center", color=orange)
    ax.annotate(f"+{delta_mm[-1]:.2f} mm", (distance_km[-1], delta_mm[-1]),
                xytext=(-5, 10), textcoords="offset points", ha="right", color=orange, fontweight="bold")
    ax.set(xlim=(1, 10), ylim=(0, 20), xticks=(1, 2, 4, 6, 8, 10), yticks=(0, 5, 10, 15, 20),
           xlabel="Propagation distance (km)", ylabel="Mask minus focus only (mm)")
    ax.set_title("(e)  Extra diameter with the mask", loc="left", fontweight="bold")
    ax.grid()
    ax.set_axisbelow(True)
    fig.text(.076, .038, "The horizontal guides in (a–c) mark 50% of launched power. "
             "The distance sweep uses 25 m spacing.", fontsize=9.5, color=muted)
    fig.savefig(OUTPUT / "encircled-power-and-d50.png", dpi=240)
    plt.close(fig)


def write_report(distance_km, s, encircled, diameter_cm, checks):
    delta_mm = 10 * (diameter_cm[:, 1] - diameter_cm[:, 0])
    widest = np.argmax(diameter_cm, axis=0)
    greatest_gap = np.argmax(delta_mm)
    diameter_error, curve_error, airy_error, core_error = checks
    lines = [
        "# Step 9: Encircled power and the 50% power diameter",
        "",
        "The quartic mask reduced FWHM in Step 7. Its 50% power diameter "
        "is larger at every sampled distance in this comparison.",
        "",
        "Both beams are 4 µm uniform top-hat fields clipped by the same 15 cm diameter pupil. "
        "The reference uses a fixed 10 km focus. The mask uses reciprocal focus "
        "−0.225 km⁻¹ and a quartic coefficient of −1.175 rad at the rim. "
        "The simulation compares equal launched power after the transmitter pupil, with ideal alignment "
        "and diffraction only.",
        "",
        "Encircled power is the fraction of launched power inside a disk centered on the beam axis. "
        "D₅₀ is twice the disk radius at which that fraction first reaches 50%. "
        "The calculation normalizes to the full launch power and integrates the radial Fresnel irradiance "
        "with the annular area weight 2πr. Power outside the plotted radius remains part of the launch total.",
        "",
        "![Encircled power and D50 comparison](encircled-power-and-d50.png)",
        "",
        "| Distance (km) | Focus-only D₅₀ (cm) | Mask D₅₀ (cm) | Increase with mask (mm) |",
        "| ---: | ---: | ---: | ---: |",
    ]
    for j in range(0, len(distance_km), 40):
        lines.append(f"| {distance_km[j]:g} | {diameter_cm[j, 0]:.3f} | "
                     f"{diameter_cm[j, 1]:.3f} | {delta_mm[j]:+.2f} |")
    lines += [
        "",
        f"The largest sampled D₅₀ is **{diameter_cm[widest[0], 0]:.2f} cm** with ordinary focus "
        f"at {distance_km[widest[0]]:g} km and **{diameter_cm[widest[1], 1]:.2f} cm** with the mask "
        f"at {distance_km[widest[1]]:g} km. The biggest gap at the same distance is "
        f"**{delta_mm[greatest_gap]:.2f} mm** at {distance_km[greatest_gap]:.2f} km.",
        "",
        "The 2 cm receiver falls inside the region where the ordinary focus collects more power "
        "at all three plotted distances. The curves can cross at larger disk radii because "
        "the phase mask redistributes light among the rings.",
        "",
        "## Numerical checks",
        "",
        f"- Computed D₅₀ at all {len(distance_km)} points spaced by 25 m. On a 500 m subset "
        "plus the extrema of the diameter and its change, increasing pupil quadrature from 96 "
        f"to 160 nodes and halving the radius-grid spacing changed D₅₀ by at most "
        f"{diameter_error:.6f} mm and encircled power by at most {curve_error:.6f} percentage points.",
        f"- The focus-only 10 km curve matches the analytic Airy encircled-power result "
        f"within {airy_error:.6f} percentage points.",
        f"- Core power for the 2 cm receiver at 1, 5, and 10 km matches Step 7 within "
        f"{core_error:.6f} percentage points.",
        "",
        "Run `python encircled-power.py` alongside the existing simulator scripts with NumPy and "
        "Matplotlib to reproduce this report and figure.",
    ]
    (OUTPUT / "step-09-encircled-power.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    distance_km = np.linspace(1, 10, 361)
    s = np.linspace(0, 24, 9601)
    encircled = encircled_power(distance_km, s, 96)
    diameter_cm = half_power_diameters(distance_km, s, encircled)
    checks = verify(distance_km, s, encircled, diameter_cm)
    draw_figure(distance_km, s, encircled, diameter_cm)
    write_report(distance_km, s, encircled, diameter_cm, checks)
    delta_mm = 10 * (diameter_cm[:, 1] - diameter_cm[:, 0])
    print(f"D50 at 10 km (cm): {diameter_cm[-1]}. "
          f"Mask minus reference (mm): {delta_mm.min():.6f} to {delta_mm.max():.6f}.")
    print("Validation passed. Saved the figure and report.")


if __name__ == "__main__":
    main()
