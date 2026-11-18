"""Plot the frozen 100 km Gaussian and retuned two-plate arrival fields."""
from importlib import import_module
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
import numpy as np


def main():
    project = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(project))
    model = import_module("improve-phase-shaper-100km")
    shaper = model.m
    panels = 144
    radius, weights = shaper.panel_nodes(1.0, panels)
    profiles = []
    for plate in ("first", "second"):
        radius_mm, phase = np.loadtxt(
            project / f"retuned-100km-{plate}-phase.dat", usecols=(0, 1), unpack=True
        )
        profiles.append((radius_mm / (1000 * shaper.A), phase))

    clear_radius = profiles[0][0][-1]
    after_gap = model.gap_field(clear_radius, 0.45, profiles[:1], radius, panels)[:, 0]
    shaped = after_gap * np.exp(1j * np.interp(radius, *profiles[1]))
    gaussian = np.exp(-model.BETA * radius**2)
    fields = np.column_stack((gaussian, shaped))
    metrics = np.stack([model.quantify(radius, weights, f[:, None]) for f in fields.T])
    receiver_power = 1000 * metrics[:, 1]
    d90 = metrics[:, 4]
    np.testing.assert_allclose(receiver_power, [25.12231, 30.30966], rtol=1e-6)
    np.testing.assert_allclose(d90, [2.62833, 4.10503], rtol=3e-6)

    limit = 2.65
    receiver_radius = shaper.RX / 2
    radial_m = np.unique(np.r_[np.linspace(0, np.sqrt(2) * limit, 1801), receiver_radius])
    scale = np.pi * shaper.TX / (shaper.WAVELENGTH * model.Z)
    pupil = (radius * weights)[:, None] * fields
    # The launch focus cancels Fresnel's pupil phase at the 100 km plane.
    kernel = model.sim.j0(np.outer(scale * radial_m, radius))
    irradiance = 1000 * (2 * model.BETA * scale**2 / np.pi) * abs(kernel @ pupil)**2
    inside = radial_m <= receiver_radius
    integrated = np.trapezoid(
        (2 * np.pi * radial_m[inside])[:, None] * irradiance[inside], radial_m[inside], axis=0
    )
    np.testing.assert_allclose(integrated, receiver_power, rtol=2e-5)
    print("Peak irradiance (mW/m² for 1 W input):", irradiance[0])
    print("Integrated receiver power (mW for 1 W input):", integrated)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
    fig = plt.figure(figsize=(11.2, 8.3), facecolor="white")
    axes = fig.add_gridspec(
        2, 3, width_ratios=(1, 1, 0.05), height_ratios=(1, 0.46),
        left=0.096, right=0.898, bottom=0.105, top=0.805, hspace=0.46, wspace=0.20,
    )
    ink = "#182d39"
    muted = "#435b68"
    fig.text(0.096, 0.964, "Beam profiles at 100 km", fontsize=23, weight="bold", color=ink)
    fig.text(
        0.096, 0.927, "4 µm  ·  1 W input to each transmitter  ·  30 cm transmitter and receiver apertures",
        fontsize=10.5, color=muted,
    )
    fig.legend(
        handles=[
            Line2D([], [], color="#067986", linestyle="--", lw=1.8, label="30 cm receiver"),
            Line2D([], [], color="#667085", linestyle=":", lw=1.8, label="90% of launched power"),
        ],
        loc="upper left", bbox_to_anchor=(0.086, 0.905), frameon=False, ncol=2,
    )

    labels = ("Tuned Gaussian", "Tuned Gaussian + new phase plates")
    line_colors = ("#156b92", "#b24a21")
    xy = np.linspace(-limit, limit, 700)
    image_radii = np.hypot(xy[:, None], xy[None, :])
    norm = LogNorm(vmin=0.1, vmax=500)
    for i, label in enumerate(labels):
        ax = fig.add_subplot(axes[0, i])
        image = ax.imshow(
            np.interp(image_radii, radial_m, irradiance[:, i]),
            origin="lower", extent=(-limit, limit, -limit, limit), cmap="magma", norm=norm,
            interpolation="bilinear",
        )
        ax.add_patch(Circle((0, 0), receiver_radius, color="#9cfcff", fill=False, lw=1.5, ls="--"))
        ax.add_patch(Circle((0, 0), d90[i] / 2, color="white", fill=False, lw=1.2, ls=":"))
        ax.set_title(f"{label}\n{receiver_power[i]:.2f} mW collected", fontsize=11.2, color=ink, pad=8)
        ax.set(xlabel="Horizontal position (m)", xticks=(-2, -1, 0, 1, 2), yticks=(-2, -1, 0, 1, 2))
        if i == 0:
            ax.set_ylabel("Vertical position (m)")
    colorbar = fig.colorbar(image, cax=fig.add_subplot(axes[0, 2]), ticks=[0.1, 1, 10, 100, 500])
    colorbar.ax.set_yticklabels(["0.1", "1", "10", "100", "500"])
    colorbar.set_label("Irradiance (mW/m²), log scale")

    profile_ax = fig.add_subplot(axes[1, :2])
    profile_ax.axvspan(0, receiver_radius, color="#dcedef", zorder=0)
    for i, (label, color) in enumerate(zip(labels, line_colors)):
        profile_ax.plot(radial_m, irradiance[:, i], color=color, label=label, lw=2.0)
    profile_ax.set(
        xlim=(0, limit), ylim=(0, 500), xlabel="Distance from beam center (m)",
        ylabel="Irradiance (mW/m²)", title="Irradiance from the center outward",
    )
    profile_ax.legend(loc="upper right", frameon=False, fontsize=9)
    profile_ax.grid(alpha=0.22)
    profile_ax.set_axisbelow(True)
    profile_ax.spines[["top", "right"]].set_visible(False)
    fig.text(0.096, 0.026, "Diffraction-only simulation with ideal optics.", fontsize=9, color=muted)

    fig.savefig(project / "arrival-beams-100km.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
