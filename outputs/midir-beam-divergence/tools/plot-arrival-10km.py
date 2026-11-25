"""Reproduce the catalog's 10 km arrival irradiance for a common 1 W launched."""

from importlib import import_module
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Circle
import numpy as np


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
sys.path.insert(0, str(PROJECT))
model = import_module("tune-beams")
WAVELENGTH = model.WAVELENGTH
PUPIL_RADIUS = model.APERTURE
RECEIVER_RADIUS = model.CORE
DISTANCE = 10_000.0
WAIST = 0.05
VIEW_RADIUS = 0.75
Q = np.pi / (WAVELENGTH * DISTANCE)
coordinates = np.linspace(-VIEW_RADIUS, VIEW_RADIUS, 501)
image_radius = np.hypot(coordinates[:, None], coordinates[None, :])


def disk_coverage(coordinate, step, radius):
    x, y = np.meshgrid(coordinate, coordinate)
    r = np.hypot(x, y)
    margin = step / np.sqrt(2)
    coverage = np.asarray(r < radius - margin, dtype=float)
    near_edge = np.abs(r - radius) <= margin
    offsets = step * ((np.arange(8) + 0.5) / 8 - 0.5)
    subcell_x = x[near_edge, None, None] + offsets[None, :, None]
    subcell_y = y[near_edge, None, None] + offsets[None, None, :]
    coverage[near_edge] = np.mean(subcell_x**2 + subcell_y**2 <= radius**2, axis=(1, 2))
    return coverage


def cell_centers(radius, count):
    step = 2 * radius / count
    return (np.arange(count) + 0.5) * step - radius, step


def direct_pupils():
    """Return the sampled launch fields and circular-aperture coverage of Step 05."""
    pupil, dx = cell_centers(PUPIL_RADIUS, 224)
    x, y = np.meshgrid(pupil, pupil)
    coverage = disk_coverage(pupil, dx, PUPIL_RADIUS)

    airy_coefficients = np.zeros(75)
    airy_coefficients[:2] = 0.3550280538878172, -0.2588194037928068
    for k in range(3, airy_coefficients.size):
        airy_coefficients[k] = airy_coefficients[k - 3] / (k * (k - 1))
    s = pupil / 0.018 - 0.90
    airy_1d = np.polynomial.polynomial.polyval(s, airy_coefficients) * np.exp(0.12 * s)
    gaussian = np.exp(-(x**2 + y**2) / WAIST**2)
    raw_fields = (
        gaussian,
        gaussian * (x + 1j * y) / WAIST,
        gaussian * x / WAIST,
        np.outer(airy_1d, airy_1d),
        np.ones_like(gaussian),
    )
    return pupil, dx, coverage, raw_fields


def direct_fields():
    """Use the launch profiles, grid and disk integration of Step 05."""
    pupil, dx, coverage, raw_fields = direct_pupils()
    core, dc = cell_centers(RECEIVER_RADIUS, 80)
    core_coverage = disk_coverage(core, dc, RECEIVER_RADIUS)

    def kernel(outputs):
        return np.exp(1j * Q * (pupil**2 - 2 * outputs[:, None] * pupil))

    image_kernel = kernel(coordinates)
    core_kernel = kernel(core)
    best_samples = kernel(np.linspace(-PUPIL_RADIUS - 2.5 * WAVELENGTH * DISTANCE / (2 * PUPIL_RADIUS),
                                     PUPIL_RADIUS + 2.5 * WAVELENGTH * DISTANCE / (2 * PUPIL_RADIUS), 281))
    images, collected = [], []
    for field in raw_fields:
        norm = np.sqrt(np.sum(coverage * np.abs(field)**2) * dx**2)
        pupil_field = coverage * field * (dx**2 / (WAVELENGTH * DISTANCE * norm))
        intensity = np.abs(image_kernel @ pupil_field @ image_kernel.T)**2
        core_intensity = np.abs(core_kernel @ pupil_field @ core_kernel.T)**2
        images.append(intensity)
        collected.append(100 * np.sum(core_intensity * core_coverage) * dc**2)

    airy_norm = np.sqrt(np.sum(coverage * np.abs(raw_fields[3])**2) * dx**2)
    airy_image = np.abs(best_samples @ (coverage * raw_fields[3]) @ best_samples.T)**2 / airy_norm**2
    peak = np.unravel_index(np.argmax(airy_image), airy_image.shape)
    match_coordinate = np.linspace(-0.7416666666666667, 0.7416666666666667, 281)
    np.testing.assert_allclose(100 * np.linalg.norm(match_coordinate[list(peak)]), 42.70, atol=0.006)
    np.testing.assert_allclose(collected, [0.981, 0.003, 0.003, 0.109, 1.356], atol=0.0005)
    return images, collected


def radial_fields():
    """Use the signed Bessel–Gaussian and exact phase settings of Steps 06–08."""
    beam = model.Beam
    beams = (
        beam("Gaussian", waist=0.15, focus=0.1),
        beam("Top-hat", focus=0.1),
        beam("Bessel–Gaussian", waist=0.1175, focus=0.1, ring=2.5),
        beam("Top-hat", focus=-0.225, quartic=-1.175),
        beam("Gaussian", waist=WAIST, focus=0.1),
        beam("Gaussian", waist=WAIST, focus=-0.225),
        beam("Gaussian", waist=WAIST, focus=-0.225, quartic=-1.175),
    )
    x, weights = model.nodes(160)
    r = x * PUPIL_RADIUS
    measure = weights * x * PUPIL_RADIUS**2
    amplitude = np.stack([
        np.ones_like(x) if b.family == "Top-hat" else np.exp(-(r/b.waist)**2) * model.j0(b.ring*x)
        for b in beams
    ], axis=1)
    phase = np.stack([Q * r**2 * (1 - 10*b.focus) + b.quartic*x**4 for b in beams], axis=1)
    launched = 2 * np.pi * np.sum(amplitude**2 * measure[:, None], axis=0)
    pupils = amplitude * np.exp(1j * phase) * measure[:, None] / np.sqrt(launched)
    radius = np.linspace(0, image_radius.max(), 1601)
    intensity = np.abs(2 * Q * (model.j0(2 * Q * radius[:, None] * r) @ pupils))**2
    _, fractional_power, _ = model.evaluate(beams, [10], 160, 1501, 100)
    collected = 100 * fractional_power[0]
    np.testing.assert_allclose(collected, [1.3716, 1.3783, 0.8198, 1.3600, 0.9939, 0.8675, 0.9753], atol=0.00006)
    images = [np.interp(image_radius, radius, column) for column in intensity.T]
    return images, collected


def plot(filename, names, images, collected, columns, decimals):
    rows = 2
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13})
    fig = plt.figure(figsize=(14.6, 7.3), facecolor="white")
    grid = fig.add_gridspec(rows, columns, left=0.077, right=0.835, bottom=0.104, top=0.899,
                            wspace=0.21 if columns == 4 else 0.13, hspace=0.36)
    norm = LogNorm(vmin=0.001, vmax=12)
    ink, muted, receiver = "#14313f", "#425d69", "#71fcff"
    for index, (name, intensity, power) in enumerate(zip(names, images, collected)):
        row, col = divmod(index, columns)
        ax = fig.add_subplot(grid[row, col])
        image = ax.imshow(np.maximum(intensity, norm.vmin), origin="lower", extent=(-75, 75, -75, 75),
                          cmap="magma", norm=norm, interpolation="bilinear")
        ax.add_patch(Circle((0, 0), 100 * RECEIVER_RADIUS, fill=False, lw=1.45, edgecolor=receiver))
        ax.set_title(name, fontsize=13, weight="bold", color=ink, pad=7)
        ax.set_xticks([-50, 0, 50])
        ax.set_yticks([-50, 0, 50])
        ax.tick_params(axis="both", labelsize=10, colors=muted, length=2.5,
                       labelbottom=row == rows - 1 or index + columns >= len(images), labelleft=col == 0)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.text(0.96, 0.06, f"Rx {power:.{decimals[index]}f}%", color="white", ha="right", va="bottom",
                transform=ax.transAxes, fontsize=11, weight="bold")

    cax = fig.add_axes((0.850, 0.345, 0.016, 0.49))
    bar = fig.colorbar(image, cax=cax, ticks=[0.001, 0.01, 0.1, 1, 10])
    bar.ax.set_yticklabels(["0.001", "0.01", "0.1", "1", "10"])
    bar.ax.tick_params(labelsize=11, length=3, colors=muted)
    bar.set_label("Irradiance (W/m²), log scale", color=ink, size=12, labelpad=11)
    bar.outline.set_visible(False)
    fig.text(0.45, 0.045, "Horizontal position (cm)", color=muted, ha="center", fontsize=12)
    fig.text(0.043, 0.52, "Vertical position (cm)", color=muted, va="center", ha="center",
             rotation="vertical", fontsize=12)
    fig.text(0.85, 0.29, "Cyan ring", color=ink, weight="bold", fontsize=11)
    fig.text(0.85, 0.265, "4 cm receiver", color=muted, fontsize=11)
    fig.text(0.85, 0.19, "1 W launched", color=ink, weight="bold", fontsize=11)
    fig.text(0.85, 0.165, "in each panel", color=muted, fontsize=11)
    path = HERE / filename
    fig.savefig(path, dpi=200)
    plt.close(fig)
    print(path.name, " | Rx (%)", np.round(collected, 6), " | peaks (W/m²)",
          np.round([image.max() for image in images], 3))


if __name__ == "__main__":
    base_images, base_collected = direct_fields()
    waist_z = WAIST * np.sqrt(1 + (WAVELENGTH * DISTANCE / (np.pi * WAIST**2))**2)
    unclipped = 2 / (np.pi * waist_z**2) * np.exp(-2 * (image_radius / waist_z)**2)
    unclipped_power = -100 * np.expm1(-2 * (RECEIVER_RADIUS / waist_z)**2)
    np.testing.assert_allclose(unclipped_power, 1.18, atol=0.005)
    plot(
        "arrival-10km-classical.png",
        ("Unclipped Gaussian", "Clipped Gaussian", "Laguerre–Gaussian", "Hermite–Gaussian",
         "Finite-energy 2D Airy", "Uniform disk, collimated"),
        [unclipped, *base_images], [unclipped_power, *base_collected], 3, (2, 3, 3, 3, 3, 3),
    )
    tuned_images, tuned_collected = radial_fields()
    plot(
        "arrival-10km-tuned.png",
        ("Wide Gaussian, focused", "Uniform disk, focused", "Bessel–Gaussian, focused", "Uniform disk, quartic",
         "Gaussian, focused", "Gaussian, quadratic only", "Gaussian, transferred quartic"),
        tuned_images, tuned_collected, 4, (4, 4, 4, 4, 4, 4, 4),
    )
