"""Draw the compact transmitter optics and the simulated 100 km beam."""

from importlib import import_module
from pathlib import Path
import sys

import numpy as np
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle


sys.dont_write_bytecode = True
maps = import_module("plot-beam-propagation-maps")
plt = maps.plt
INK, MUTED, TEAL = "#153240", "#3f5c69", "#087e82"
RAY, RAY_FILL = "#b86228", "#f5c583"
PLATE_EDGE, PLATE_FILL = "#1c6c83", "#ddf2f4"
SKY = "#f0f6f7"


def compact_pupil():
    model = maps.long_link
    files = ["compact-45cm-mask-1.dat", "compact-45cm-mask-2.dat"]
    phases = model.phases(files, 500 * model.shaper.A)
    u, w = model.shaper.panel_nodes(1., 144)
    field = model.gaussian_pair(1.85, .45, phases, u)
    launch = 2 * np.dot(u * w, abs(field)**2)
    return phases, maps.RadialPupil("Compact phase plates + focus", .45, u, field,
                                   100e3, launched=launch)


def label(ax, x, y, heading, text, *, align="center"):
    ax.text(x, y, heading, ha=align, va="center", fontsize=12.2, weight="bold", color=INK)
    ax.text(x, y - .44, text, ha=align, va="center", fontsize=10.0, color=MUTED)


def dimension(ax, start, end, text, position, *, ha="center", color=MUTED):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="<->", mutation_scale=10,
                                lw=1.0, color=color, shrinkA=0, shrinkB=0))
    ax.text(*position, text, ha=ha, va="center", color=color, fontsize=10.5)


def top_optics(fig, phases):
    ax = fig.add_axes([.079, .472, .855, .318])
    ax.set(xlim=(0, 12.6), ylim=(-2.61, 2.77))
    ax.axis("off")
    p1, p2, launch = 4.02, 6.75, 11.83
    radius_mm = 7.5
    first_clear = phases[0][0][-1] * radius_mm
    second_clear = phases[1][0][-1] * radius_mm
    mm_to_drawn = .095
    assert np.isclose(first_clear * 2, 27.75) and np.isclose(second_clear * 2, 15.)

    ax.add_patch(FancyBboxPatch((7.85, -1.33), 3.48, 2.66,
                               boxstyle="round,pad=0,rounding_size=.13",
                               facecolor=SKY, edgecolor="#adc8cf", lw=1.2))
    ax.axhline(0, color="#aabaa9", lw=.8, zorder=1)

    # Show equal-power ray radii from the actual Gaussian-to-tapered-pupil map.
    fractions = np.array([.22, .53, .80, .985])
    beta = maps.long_link.solver.BETA
    taper, margin = 1.05, 1.002
    in_u = np.sqrt(-np.log1p(fractions * np.expm1(-2 * beta * 1.85**2)) / (2 * beta))
    out_u = margin * np.sqrt(-np.log1p(fractions * np.expm1(-2 * taper)) / (2 * taper))
    x = np.array([.42, p1, p2, 8.15, 10.98, launch])
    in_y = in_u * radius_mm * mm_to_drawn
    out_y = out_u * radius_mm * mm_to_drawn
    # The 30× relay is compressed on paper. The rays illustrate its function.
    end_y = out_y * 1.42
    rays = np.column_stack((in_y, in_y, out_y, out_y, end_y, end_y))
    for row, ray in enumerate(rays[::-1]):
        ax.fill_between(x, -ray, ray, color=RAY_FILL, alpha=.14 + row * .033, zorder=2)
        for sign in (-1, 1):
            ax.plot(x, sign * ray, color=RAY, alpha=.48 + row * .09, lw=1.2, zorder=3)
    ax.annotate("", xy=(1.75, 0), xytext=(.48, 0),
                arrowprops={"arrowstyle": "->", "color": RAY, "lw": 1.7}, zorder=5)

    for position, clear in ((p1, first_clear), (p2, second_clear)):
        height = 2 * clear * mm_to_drawn
        ax.add_patch(Ellipse((position, 0), .34, height, facecolor=PLATE_FILL,
                             edgecolor=PLATE_EDGE, lw=1.55, alpha=.91, zorder=4))
        for fraction in (.43, .68, .86):
            ax.add_patch(Ellipse((position, 0), .34 * fraction, height * fraction,
                                 fill=False, edgecolor=PLATE_EDGE, lw=.65, alpha=.6, zorder=5))
        ax.text(position, -1.54, f"{clear * 2:.2f} mm clear opening", ha="center",
                va="center", fontsize=9.2, color=MUTED)

    for xpos, height in ((8.24, 1.64), (10.90, 2.30)):
        ax.add_patch(Ellipse((xpos, 0), .22, height, facecolor=PLATE_FILL, edgecolor=PLATE_EDGE,
                             lw=1.15, alpha=.75, zorder=4))
    ax.plot([launch, launch], [-1.29, 1.29], color=INK, lw=1.7, zorder=4)
    ax.text(launch, -1.54, "45 cm launch\nopening", ha="center", va="top", fontsize=9.3, color=MUTED)
    label(ax, 1.70, 2.23, "Gaussian input", "13.38 mm beam diameter")
    label(ax, p1, 2.23, "Plate 1", "Steers the light")
    label(ax, p2, 2.23, "Plate 2", "Flattens the wavefront")
    label(ax, 9.54, 2.23, "Expansion and focus", "30× pupil expansion")
    ax.text(9.61, -1.53, "Launch curvature set for 100 km focus", ha="center",
            va="center", fontsize=9.3, color=MUTED)
    dimension(ax, (p1, -2.03), (p2, -2.03), "112.5 mm air gap", ((p1 + p2) / 2, -2.37))


def long_link(fig, pupil, receiver_diameter):
    ax = fig.add_axes([.079, .097, .855, .308])
    ax.set(xlim=(-1., 118.), ylim=(-1.40, 1.44))
    ax.axis("off")
    # Sample densely in inverse distance near the transmitter to resolve fringes.
    z = np.unique(np.r_[1 / np.linspace(1 / 100e3, 1 / 1000., 460),
                         np.linspace(1000., 100e3, 310)])
    r = np.linspace(0., 1.03, 460)
    irradiance = maps.radial_sweep([pupil], z, r)[0]
    x = maps.join_radii(r)
    radius = pupil.aperture / 2
    launch = abs(np.interp(abs(x) / radius, pupil.u, pupil.field, right=0.))**2 / (np.pi * radius**2)
    z_km = np.r_[0., z / 1000]
    irradiance = np.column_stack((launch, irradiance))
    arrival = irradiance[len(r) - 1:, -1]
    peak = arrival[0]
    edge = np.flatnonzero(arrival < .5 * peak)[0]
    fwhm_radius = np.interp(.5 * peak, arrival[edge-1:edge+1][::-1], r[edge-1:edge+1][::-1])
    np.testing.assert_allclose(2 * fwhm_radius, 1.011, atol=.0015)

    displayed_link = Rectangle((0., -r[-1]), 100., 2 * r[-1], color="#090714", lw=0)
    ax.add_patch(displayed_link)
    glow = ax.pcolormesh(z_km, x, np.maximum(irradiance, .0006), shading="nearest", cmap="magma",
                         norm=maps.LogNorm(.0006, 22.))
    glow.set_clip_path(displayed_link)
    ax.set(xlim=(-1., 118.), ylim=(-1.40, 1.44))
    # Show the clear launch and receiver stops on the same transverse scale here.
    ax.plot([0, 0], [-.225, .225], color="#91e7f2", lw=2.1, clip_on=False)
    receiver_radius = receiver_diameter / 2
    receiver_edges = [-receiver_radius, receiver_radius]
    ax.plot([100, 100], receiver_edges, color="#91e7f2", lw=2.9)
    ax.scatter([100, 100], receiver_edges, color="#b7f6ff", s=10, zorder=5)
    ax.annotate("45 cm transmitter opening", xy=(0, .225), xytext=(0, 1.23),
                va="center", ha="left", fontsize=10.5, color=INK,
                arrowprops={"arrowstyle": "-", "lw": .9, "color": "#6f929e",
                            "connectionstyle": "angle,angleA=0,angleB=90,rad=0"})
    ax.annotate(f"{100 * receiver_diameter:g} cm receiver opening",
                xy=(100, receiver_radius), xytext=(100., 1.23),
                va="center", ha="right", fontsize=10.5, color=INK,
                arrowprops={"arrowstyle": "-", "lw": .9, "color": "#6f929e",
                            "connectionstyle": "angle,angleA=0,angleB=90,rad=0"})
    for sign in (-1, 1):
        ax.plot([100., 105.], [sign*fwhm_radius]*2, lw=.9, color="#6f929e", ls="--")
    dimension(ax, (105., -fwhm_radius), (105., fwhm_radius), "1.01 m\nbeam FWHM",
              (107., 0.), ha="left", color=TEAL)
    dimension(ax, (0, -1.19), (100, -1.19), "100 km", (50., -1.35))


def main(receiver_diameter=.30):
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    phases, pupil = compact_pupil()
    fig = plt.figure(figsize=(14.25, 8.3), facecolor="white")
    fig.text(.079, .966, "Beam propagation with compact phase plates", va="top",
             fontsize=27, weight="bold", color=INK)
    fig.text(.079, .905, "4 µm Gaussian input  ·  45 cm transmitter  ·  100 km free-space link",
             va="top", fontsize=13, color=MUTED)
    fig.text(.079, .825, "Inside the transmitter", va="center", fontsize=15, weight="bold", color=TEAL)
    top_optics(fig, phases)
    fig.text(.079, .440, "Along the link to the receiver", va="center", fontsize=15, weight="bold", color=TEAL)
    long_link(fig, pupil, receiver_diameter)
    fig.text(.079, .039, "The transmitter drawing is schematic. The beam glow along the link shows simulated irradiance.",
             va="center", fontsize=10.5, color=MUTED)
    maps.OUTPUT.mkdir(parents=True, exist_ok=True)
    suffix = "" if receiver_diameter == .30 else f"-rx-{100 * receiver_diameter:g}cm"
    path = maps.OUTPUT / f"compact-phase-plate-link-illustration{suffix}.png"
    fig.savefig(path, dpi=200)
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receiver-diameter", type=float, default=.30,
                        help="Receiver opening diameter in meters.")
    args = parser.parse_args()
    if not np.isfinite(args.receiver_diameter) or args.receiver_diameter <= 0:
        parser.error("Receiver diameter must be finite and positive.")
    main(args.receiver_diameter)
