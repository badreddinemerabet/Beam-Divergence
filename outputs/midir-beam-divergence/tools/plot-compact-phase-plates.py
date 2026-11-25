"""Plot the saved 4 µm compact phase-plate prescriptions."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle
import numpy as np


def main():
    project = Path(__file__).resolve().parents[1]
    wavelength_um = 4.0
    profiles = []
    for plate in (1, 2):
        source = project / f"compact-45cm-mask-{plate}.dat"
        radius, phase, opd = np.loadtxt(source, unpack=True)
        assert radius[0] == phase[0] == 0 and (np.diff(radius) > 0).all()
        np.testing.assert_allclose(opd, wavelength_um * phase / (2 * np.pi), rtol=0, atol=2e-9)
        profiles.append((radius, phase))
        print(f"Plate {plate}: {len(radius)} samples, clear diameter {2 * radius[-1]:.2f} mm, "
              f"phase range {phase.min():.2f} to {phase.max():.2f} rad")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.labelcolor": "#243b4a",
        "axes.edgecolor": "#a0aeb5",
        "xtick.color": "#334d5a",
        "ytick.color": "#334d5a",
        "text.color": "#19303e",
    })
    fig = plt.figure(figsize=(11.5, 9.2), facecolor="white")
    grid = fig.add_gridspec(2, 3, width_ratios=(1, 1, .052), height_ratios=(1.9, 1),
                           left=.092, right=.923, bottom=.118, top=.817,
                           wspace=.295, hspace=.43)
    fig.text(.092, .946, "Compact phase plates at 4 µm", fontsize=25, weight="bold")
    fig.text(.092, .904, "13.38 mm Gaussian input diameter  ·  112.5 mm plate spacing",
             fontsize=12, color="#435c6a")

    edges = np.linspace(-15, 15, 1401)
    centers = (edges[:-1] + edges[1:]) / 2
    screen_radius = np.hypot(centers[:, None], centers[None, :])
    screen_extent = (edges[0], edges[-1], edges[0], edges[-1])
    cyclic = plt.colormaps["twilight_shifted"].copy()
    cyclic.set_bad("#f5f8f9")
    for index, ((radius, phase), color) in enumerate(zip(profiles, ("#24678b", "#177361"))):
        plate = index + 1
        outer_radius = radius[-1]
        wrapped = np.mod(np.interp(screen_radius, radius, phase), 2 * np.pi)
        phase_screen = np.ma.masked_where(screen_radius > outer_radius, wrapped)

        screen = fig.add_subplot(grid[0, index])
        phase_image = screen.imshow(phase_screen, origin="lower", extent=screen_extent,
                                    cmap=cyclic, vmin=0, vmax=2 * np.pi,
                                    interpolation="hanning", interpolation_stage="rgba")
        screen.add_patch(Circle((0, 0), outer_radius, fill=False, lw=.75, ec="#4e626c"))
        screen.set(xlabel=r"$x$ (mm)", ylabel=r"$y$ (mm)",
                   xticks=[-10, 0, 10], yticks=[-10, 0, 10])
        screen.set_title(f"Plate {plate}   |   {2 * outer_radius:.2f} mm clear diameter",
                         fontsize=12, weight="bold", pad=11)

        profile = fig.add_subplot(grid[1, index])
        profile.axhline(0, lw=.8, color="#9aabb4", zorder=1)
        profile.plot(radius, phase, lw=2.1, color=color, zorder=3)
        profile.set(xlabel="Radius from center (mm)", ylabel="Unwrapped phase (rad)",
                    xlim=(0, outer_radius * 1.012))
        profile.grid(axis="y", color="#e1e9ed", lw=.8)
        profile.spines[["top", "right"]].set_visible(False)

    bar = fig.colorbar(phase_image, cax=fig.add_subplot(grid[0, 2]))
    bar.set_ticks(np.linspace(0, 2 * np.pi, 5),
                  labels=[r"$0$", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
    bar.set_label("Wrapped phase (rad)", labelpad=9)
    bar.outline.set_edgecolor("#a0aeb5")
    fig.text(.092, .041,
             "Each color cycle represents a full 2π of phase. The curves show the continuous phase relative to each plate’s center.",
             fontsize=10, color="#435c6a")
    output = project / "compact-phase-plate-profiles.png"
    fig.savefig(output, dpi=285, metadata={"Title": "Compact phase plates at 4 µm"})
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    main()
