"""Compare 30 cm and 45 cm collimated Gaussian transmitters by scalar Fresnel propagation."""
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


sys.dont_write_bytecode = True
model = import_module("aperture-sweep-400km")
sim = model.sim
OUT = Path(__file__).resolve().parent
WAVELENGTH = sim.WAVELENGTH
RECEIVER_RADIUS = .15
DESIGNS = ((.30, model.BETA), (.45, 1.11270))
LABELS = ("30 cm baseline", "45 cm transmitter")
COLORS = ("#236f95", "#b04c29")


def propagation(tx, beta, distance_m, nodes, focus_m=np.inf, *, receiver_radius=RECEIVER_RADIUS):
    """Propagate a clipped Gaussian with a planar launch phase or finite launch focus."""
    u, w = sim.nodes(nodes)
    a = tx / 2
    scale = 2 * np.pi * a / (WAVELENGTH * distance_m)
    fresnel_phase = scale * a / 2 * (1 - distance_m / focus_m)
    pupil = w * u * np.exp((-beta + 1j * fresnel_phase) * u**2)
    launched = -np.expm1(-2 * beta)
    t, wt = sim.nodes(max(40, nodes // 2))

    def field_power(r):
        return abs(sim.j0(scale * np.outer(np.atleast_1d(r), u)) @ pupil)**2

    def disk(r):
        return 4 * beta * (scale * r)**2 * ((t * wt) @ field_power(r * t))

    def irradiance(r):
        return (2 * beta * scale**2 / np.pi) * field_power(r)

    low, high = 0., max(12, 2 * abs(fresnel_phase) + 6) / scale
    target = .90 * launched
    if disk(high) < target:
        raise RuntimeError("Integration range does not bracket 90% of launched power.")
    for _ in range(35):
        mid = (low + high) / 2
        if disk(mid) < target:
            low = mid
        else:
            high = mid
    return np.array([low + high, 1000 * disk(receiver_radius)]), irradiance


def figure(distances_km, results, arrival, *, labels=LABELS, colors=COLORS,
           title="Collimated Gaussian beams at 100 km", filename="collimated-gaussians-100km-arrival.png"):
    num_designs = len(labels)
    fig = plt.figure(figsize=(5.6 + 2.8 * num_designs, 8.1), facecolor="white")
    grid = fig.add_gridspec(
        2, num_designs + 1, width_ratios=[1] * num_designs + [.05], height_ratios=(1, .44),
        left=.094, right=.894, bottom=.10, top=.805, hspace=.46, wspace=.20,
    )
    ink = "#182d39"
    muted = "#435b68"
    fig.text(.094, .958, title, fontsize=22, color=ink, weight="bold")
    fig.text(.094, .922, "4 µm  ·  Equal power before launch clipping  ·  Diffraction only", fontsize=10.5, color=muted)
    fig.legend(handles=[
        Line2D([], [], color="#067986", linestyle="--", lw=1.8, label="30 cm receiver"),
        Line2D([], [], color="#667085", linestyle=":", lw=1.8, label="90% of launched power"),
    ], loc="upper left", bbox_to_anchor=(.084, .902), frameon=False, ncol=2)

    extent = 2.1
    xy = np.linspace(-extent, extent, 650)
    image_radii = np.hypot(xy[:, None], xy[None, :])
    radial_m = np.linspace(0, np.sqrt(2) * extent, 1801)
    upper = 1000 if max(profile(0)[0] for profile in arrival) <= 1 else 2500
    norm = LogNorm(vmin=.1, vmax=upper)
    for i, label in enumerate(labels):
        ax = fig.add_subplot(grid[0, i])
        d90, received = results[-1, i]
        profile = 1000 * arrival[i](radial_m)
        im = ax.imshow(np.interp(image_radii, radial_m, profile), origin="lower",
                       extent=(-extent, extent, -extent, extent), cmap="magma", norm=norm)
        ax.add_patch(Circle((0, 0), d90 / 2, fill=False, color="white", ls=":", lw=1.3))
        ax.add_patch(Circle((0, 0), RECEIVER_RADIUS, fill=False, color="#9cfcff", ls="--", lw=1.5))
        ax.set(title=f"{label}\nD₉₀ = {d90:.2f} m · {received:.2f} mW/W received",
               xlabel="Horizontal position (m)", xticks=(-2, -1, 0, 1, 2), yticks=(-2, -1, 0, 1, 2))
        ax.title.set_fontsize(10.5)
        ax.title.set_color(ink)
        if i == 0:
            ax.set_ylabel("Vertical position (m)")
    colorbar = fig.colorbar(im, cax=fig.add_subplot(grid[0, -1]), ticks=[.1, 1, 10, 100, 1000])
    colorbar.ax.set_yticklabels(["0.1", "1", "10", "100", "1,000"])
    colorbar.set_label("Irradiance per 1 W input (mW/m²), log scale", fontsize=9)

    curve = fig.add_subplot(grid[1, :-1])
    for i, (label, color) in enumerate(zip(labels, colors)):
        curve.plot(distances_km, results[:, i, 0], label=label, color=color, lw=2.2)
        curve.scatter(distances_km[-1], results[-1, i, 0], color=color, s=20, zorder=4)
    curve.set(xlabel="Propagation distance (km)", ylabel="D₉₀ (m)", xlim=(10, 102), ylim=(0, 2.85),
              title="Diameter containing 90% of launched power")
    curve.legend(loc="upper left", frameon=False, fontsize=9)
    curve.grid(alpha=.22)
    curve.spines[["top", "right"]].set_visible(False)
    fig.savefig(OUT / filename, dpi=210)
    plt.close(fig)


def main():
    distances_km = np.arange(10, 101, 5)
    results = np.array([
        [propagation(tx, beta, distance * 1000, 64)[0] for tx, beta in DESIGNS]
        for distance in distances_km
    ])
    refined = [propagation(tx, beta, 100_000., 96) for tx, beta in DESIGNS]
    np.testing.assert_allclose([item[0] for item in refined], results[-1], rtol=1e-8)
    np.testing.assert_allclose(results[-1, :, 0], [2.63772882, 1.78360797], rtol=1e-7)

    for i, (metrics, irradiance) in enumerate(refined):
        da = np.linspace(0., RECEIVER_RADIUS, 501)
        power_check = 1000 * np.trapezoid(2 * np.pi * da * irradiance(da), da)
        np.testing.assert_allclose(power_check, metrics[1], rtol=1e-6)
        print(f"{LABELS[i]}: 1/e² launch diameter {100 * DESIGNS[i][0] / np.sqrt(DESIGNS[i][1]):.5f} cm; "
              f"D90={metrics[0]:.8f} m; collected {metrics[1]:.8f} mW/W.")
    print("Distance km, baseline D90 m, baseline Rx mW/W, proposed D90 m, proposed Rx mW/W")
    for distance, metrics in zip(distances_km, results):
        print(distance, *[f"{value:.6f}" for value in metrics.ravel()])
    figure(distances_km, results, [item[1] for item in refined])


if __name__ == "__main__":
    main()
