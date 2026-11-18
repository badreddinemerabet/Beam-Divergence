"""Propagate the unchanged Step 7 phase mask to 400 km and check the result."""
from importlib import import_module
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
encircled = import_module("encircled-power")
phase_mask = encircled.phase_mask
sim = encircled.sim
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

OUTPUT = Path(__file__).resolve().parent
A, R, WAVELENGTH = sim.APERTURE, sim.CORE, sim.WAVELENGTH
BEAMS = (*encircled.BEAMS, phase_mask.beam(1 / 400, 0))
NAMES = ("Original 10 km focus", "Unchanged quartic mask", "400 km focus")
COLORS = ("#266d99", "#bd5320", "#247f6b")
STYLES = ("-", (0, (5, 2)), (0, (2, 2)))


def pupil(distances_km, n):
    """Return quadrature nodes and the weighted, radially symmetric pupil."""
    u, w = sim.nodes(n)
    q = np.pi / (1000 * WAVELENGTH * distances_km)
    focus = np.array([beam.focus for beam in BEAMS])
    quartic = np.array([beam.quartic for beam in BEAMS])
    phase = (q[:, None] * A**2 * (1 - distances_km[:, None] * focus))[..., None] * u**2 + quartic[:, None] * u**4
    return u, (w * u) * np.exp(1j * phase), q


def metrics(distances_km, n, radial_step):
    u, launch, q = pupil(distances_km, n)
    s = np.linspace(0, 12, round(12 / radial_step) + 1)
    field = launch @ sim.j0(s[:, None] * u).T
    intensity = abs(field)**2
    axis = intensity[..., 0]
    below = intensity <= 0.5 * axis[..., None]
    if not np.all(np.any(below, axis=-1)):
        raise RuntimeError("Radial grid did not capture the half-maximum width.")
    if np.any(np.max(intensity, axis=-1) > 1.0001 * axis):
        raise RuntimeError("A propagated field has an off-axis maximum.")
    index = np.argmax(below, axis=-1)
    lo, hi = s[index - 1], s[index]
    for _ in range(36):
        mid = (lo + hi) / 2
        mid_field = np.sum(launch * sim.j0(mid[..., None] * u), axis=-1)
        inside = abs(mid_field)**2 > 0.5 * axis
        lo = np.where(inside, mid, lo)
        hi = np.where(inside, hi, mid)
    fwhm_m = (lo + hi) / (2 * q[:, None] * A)

    disks = encircled.encircled_power(distances_km, s, n, BEAMS)
    d50_m = encircled.half_power_diameters(distances_km, s, disks) / 100

    # Integrate on the actual 2 cm disk with its own quadrature. The disk
    # subtends much less than one main lobe at 400 km.
    t, w = sim.nodes(40)
    edge = 2 * q * A * R
    core_kernel = sim.j0(edge[:, None, None] * t[:, None] * u)
    core_field = np.einsum("dtu,dbu->dbt", core_kernel, launch)
    core_fraction = 2 * edge[:, None]**2 * np.sum((t*w) * abs(core_field)**2, axis=-1)
    return fwhm_m, d50_m, core_fraction


def verify(ranges, fwhm, d50, power):
    subset = np.array([0, 4, 9, -1])
    w, d, p = metrics(ranges[subset], 160, .0005)
    width_error = np.max(abs(fwhm[subset] - w))
    diameter_error = np.max(abs(d50[subset] - d))
    power_error = np.max(abs(power[subset] - p))
    if width_error > 1e-8 or diameter_error > 2e-5 or power_error > 1e-10:
        raise RuntimeError(f"Grid refinement failed: {width_error=}, {diameter_error=}, {power_error=}")
    if np.max(abs(100*fwhm[9, :2]-[27.439839, 27.394233])) > 1e-5 or np.max(abs(100*power[9, :2]-[1.378319, 1.360031])) > 1e-6:
        raise RuntimeError("The 10 km comparison differs from Step 7.")

    # An exactly focused uniform disk gives the Airy pattern (FWHM factor
    # 1.02899397 relative to lambda*z/transmitter diameter).
    expected_airy = 1.02899397 * WAVELENGTH * 400_000 / (2*A)
    if abs(fwhm[-1, 2]-expected_airy) > 2e-7:
        raise RuntimeError("The 400 km focus does not match the Airy FWHM.")
    bound = (np.pi*A*R/(WAVELENGTH*400_000))**2
    if np.max(power[-1]) > bound or power[-1, 2] < .99999*bound:
        raise RuntimeError("Received power disagrees with the diffraction bound.")
    return diameter_error, power_error, bound


def draw_figure(ranges, fwhm, d50, power):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 11, "text.color": "#172b38",
        "axes.labelcolor": "#172b38", "axes.edgecolor": "#9aadb8",
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.color": "#455e6f", "ytick.color": "#455e6f", "grid.color": "#e2e9ed",
    })
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 5.4), facecolor="white")
    fig.subplots_adjust(left=.072, right=.974, bottom=.178, top=.655, wspace=.39)
    fig.text(.072, .94, "The quartic phase mask at 400 km", fontsize=26, fontweight="bold", va="top")
    fig.text(.073, .846, "4 µm top-hat beam  •  15 cm transmitter  •  2 cm receiver radius  •  diffraction only",
             color="#455e6f", fontsize=12, va="top")
    handles = [Line2D([], [], color=color, ls=style, lw=2.35, label=name)
               for name, color, style in zip(NAMES, COLORS, STYLES)]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.069, .786),
               frameon=False, ncol=3, handlelength=3, columnspacing=2.5, borderaxespad=0)
    for panel, values, label, unit, precision in zip(
        axes, (fwhm, d50, 1e6*power), ("FWHM", "50% power diameter", "Power in the receiver"),
        ("m", "m", "µW per watt launched"), (3, 3, 4)
    ):
        order = np.arange(3)
        panel.bar(order, values[-1], color=COLORS, width=.65, zorder=3)
        panel.set_xticks(order, ["10 km\nfocus", "Quartic\nmask", "400 km\nfocus"])
        panel.set_ylim(0, 1.18*max(values[-1]))
        panel.set_ylabel(unit)
        panel.set_title(label, loc="left", fontweight="bold", pad=12)
        panel.grid(axis="y", linewidth=.8, zorder=0)
        panel.set_axisbelow(True)
        for idx, value in enumerate(values[-1]):
            panel.annotate(f"{value:.{precision}f}", (idx, value), xytext=(0, 6),
                           textcoords="offset points", ha="center", fontweight="bold", fontsize=10)
    fig.text(.073, .045,
             f"With the mask, FWHM grows from {100*fwhm[9, 1]:.2f} cm at 10 km to {fwhm[-1, 1]:.2f} m at 400 km. "
             "All bars are evaluated at 400 km.", color="#455e6f", fontsize=10.5)
    fig.savefig(OUTPUT / "phase-mask-400km.png", dpi=220)
    plt.close(fig)


def write_report(ranges, fwhm, d50, power, checks):
    error, power_error, bound = checks
    lines = [
        "# Step 10: The unchanged quartic mask at 400 km",
        "",
        "Scalar Fresnel propagation at 4 µm for a full 15 cm circular top-hat pupil, equal launched power "
        "and a centered receiver disk of radius 2 cm. The original reference uses fixed 10 km focus. "
        "The mask keeps the Step 7 coefficients of −0.225 km⁻¹ reciprocal focus and −1.175 rad quartic edge phase. "
        "The 400 km focus is an ordinary quadratic phase set for the final distance. The modeled path is unobstructed "
        "and excludes atmospheric loss, turbulence, pointing errors and optical losses.",
        "",
        "![400 km comparison](phase-mask-400km.png)",
        "",
        "| Design at 400 km | FWHM (m) | D₅₀ (m) | 2 cm disk power per watt launched (µW) |",
        "| --- | ---: | ---: | ---: |",
    ]
    for i, name in enumerate(NAMES):
        lines.append(f"| {name} | {fwhm[-1, i]:.4f} | {d50[-1, i]:.4f} | {1e6*power[-1, i]:.5f} |")
    lines += [
        "",
        f"Relative to the original focus, the unchanged mask makes FWHM "
        f"{1000*(fwhm[-1, 1]-fwhm[-1, 0]):.2f} mm wider and the 50% power diameter "
        f"{100*(d50[-1, 0]-d50[-1, 1]):.2f} cm smaller at 400 km. "
        f"The 400 km focus has a smaller FWHM and D₅₀ and collects "
        f"{100*(power[-1, 2]/power[-1, 1]-1):.2f}% more power than the mask.",
        "",
        f"At 400 km, the finite-aperture power bound is (πaR/λz)² = {bound:.8g}, "
        f"or {1e6*bound:.5f} µW per watt launched ({10*np.log10(bound):.2f} dB relative to launch). "
        "Here a is the transmitter radius and R is the receiver radius. "
        "The quadratic focus is within 0.001% of the bound. The width of the mask also grows nearly in "
        "proportion to distance beyond 50 km, as expected for a beam in the far field.",
        "",
        "## Propagation samples",
        "",
        "| Distance (km) | Original FWHM (m) | Mask FWHM (m) | 400 km focus FWHM (m) | "
        "Original D₅₀ (m) | Mask D₅₀ (m) | 400 km focus D₅₀ (m) |",
        "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for km in (1, 5, 10, 20, 50, 100, 200, 300, 400):
        j = np.flatnonzero(ranges == km)[0]
        values = " | ".join(f"{v:.5f}" for v in np.r_[fwhm[j], d50[j]])
        lines.append(f"| {km} | {values} |")
    lines += [
        "",
        "## Numerical checks",
        "",
        f"The model reproduced the Step 7 10 km widths and powers and matched the analytic Airy FWHM "
        f"for the 400 km focus. Refining the pupil quadrature from 96 to 160 nodes and halving the radial step "
        f"changed D₅₀ by at most {1000*error:.4f} mm and the receiver power fraction by {power_error:.2e} "
        "on checks at 1, 5, 10 and 400 km. Run `python phase-mask-400km.py` in this folder to reproduce.",
    ]
    (OUTPUT / "step-10-phase-mask-400km.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    ranges = np.unique(np.r_[np.arange(1, 11), np.arange(20, 401, 10)]).astype(float)
    fwhm, d50, power = metrics(ranges, 96, .001)
    checks = verify(ranges, fwhm, d50, power)
    draw_figure(ranges, fwhm, d50, power)
    write_report(ranges, fwhm, d50, power, checks)
    print("400 km FWHM (m):", fwhm[-1])
    print("400 km D50 (m):", d50[-1])
    print("400 km core power (µW per W):", 1e6*power[-1])
    print("Verification passed. Saved the 400 km figure and report.")


if __name__ == "__main__":
    main()
