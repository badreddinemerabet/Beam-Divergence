"""Plot absolute arrival irradiance for the four 100 km optical designs."""
from importlib import import_module
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
import numpy as np


sys.dont_write_bytecode = True
model = import_module("rank-optical-elements-100km")


def irradiance(radius, u, w, field):
    """Irradiance in W/m² for one watt incident on the design."""
    reduced_radius = model.SCALE * np.atleast_1d(radius)
    transform = model.sim.j0(np.outer(reduced_radius, u)) @ (w * u * field)
    return (model.SCALE**2 / np.pi) * abs(transform)**2


def figure(pupils, names):
    fig = plt.figure(figsize=(9.5, 9.2), facecolor="white")
    grid = fig.add_gridspec(
        2, 3, width_ratios=(1, 1, .054), left=.115, right=.865, bottom=.082,
        top=.794, hspace=.42, wspace=.24,
    )
    fig.text(.115, .95, "Arrival intensity at 100 km", fontsize=22, weight="bold", color="#193543")
    fig.text(.115, .912, "4 µm  ·  1 W incident  ·  65 cm transmitter  ·  30 cm receiver",
             fontsize=10, color="#435b68")
    fig.legend(handles=[
        Line2D([], [], ls="--", color="#087b85", lw=1.6, label="Receiver opening"),
        Line2D([], [], ls=":", color="#687788", lw=1.6, label="90% of launched power"),
    ], loc="upper left", bbox_to_anchor=(.103, .891), frameon=False, ncol=2, fontsize=9)
    field_limit = 1.65
    points = np.linspace(-field_limit, field_limit, 601)
    image_radius = np.hypot(points[:, None], points[None, :])
    r = np.linspace(0., np.sqrt(2) * field_limit, 1701)
    receiver_r = np.linspace(0., model.RX / 2, 701)
    norm = LogNorm(vmin=.0001, vmax=2.5)
    for i, (name, pupil) in enumerate(zip(names, pupils)):
        d90, received, _ = model.metrics(*pupil)
        profile = irradiance(r, *pupil)
        check = np.trapezoid(2 * np.pi * receiver_r * irradiance(receiver_r, *pupil), receiver_r)
        np.testing.assert_allclose(check * 1000, received, rtol=2e-6)
        print(f"{name}: center {profile[0]:.8f} W/m², D90 {d90:.7f} m, receiver {received:.7f} mW",
              flush=True)

        row, column = divmod(i, 2)
        ax = fig.add_subplot(grid[row, column])
        image = ax.imshow(np.interp(image_radius, r, profile), origin="lower",
                          extent=(-field_limit, field_limit, -field_limit, field_limit), cmap="magma", norm=norm)
        ax.add_patch(Circle((0, 0), model.RX / 2, fill=False, color="#a3f9ff", ls="--", lw=1.35))
        ax.add_patch(Circle((0, 0), d90 / 2, fill=False, color="white", ls=":", lw=1.25))
        ax.set_title(f"{name}\nCenter {profile[0]:.2f} W/m²", color="#193543", fontsize=10.5, pad=8)
        ax.set(xticks=(-1.5, -.75, 0, .75, 1.5), yticks=(-1.5, -.75, 0, .75, 1.5))
        if row == 1:
            ax.set_xlabel("Horizontal position (m)")
        if column == 0:
            ax.set_ylabel("Vertical position (m)")
    bar = fig.colorbar(image, cax=fig.add_subplot(grid[:, -1]), ticks=[.0001, .001, .01, .1, 1])
    bar.ax.set_yticklabels(["0.0001", "0.001", "0.01", "0.1", "1"])
    bar.set_label("Irradiance at 1 W input (W/m²), log scale", fontsize=9)
    fig.text(.115, .027, "Diffraction-only simulation with ideal optical surfaces.", fontsize=9, color="#435b68")
    fig.savefig(model.OUT / "optical-elements-arrival-intensity-100km.png", dpi=210)
    plt.close(fig)


def main():
    u, w = model.sim.nodes(96)
    design = (.25, 1., 1.03)
    pair = model.pair_pupil(design, model.sample_pair(design), 160)
    pupils = (
        pair,
        (u, w, np.exp(-model.APODIZER_TAPER * u**2)),
        (u, w, np.ones_like(u)),
        (u, w, np.exp(1j * model.FREE_PHASE * u**2)),
    )
    names = ("Two-element shaper + focus", "Absorbing mask + focus", "Single focusing optic", "Clear opening")
    figure(pupils, names)


if __name__ == "__main__":
    main()
