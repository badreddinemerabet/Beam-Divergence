"""Plot axial irradiance slices from the saved 4 µm benchmark launch fields."""

import csv
from dataclasses import dataclass
from importlib import import_module
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath
import numpy as np
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen.canvas import Canvas


WORK = Path(__file__).resolve().parent
PROJECT = WORK.parent
BUILD = WORK / "propagation-atlas"
OUTPUT = PROJECT / "beam-propagation-maps"
sys.dont_write_bytecode = True
sys.path[:0] = [str(PROJECT), str(WORK)]
long_link = import_module("consolidate-100km-beam-metrics")
early = import_module("plot-arrival-10km")
far = import_module("arrival_400km")
model = long_link.sim
WAVELENGTH = long_link.shaper.WAVELENGTH
PAGE_SIZE = (13, 7.5)


@dataclass
class RadialPupil:
    name: str
    aperture: float
    u: np.ndarray
    field: np.ndarray
    reference_z: float = np.inf
    inner_radius: float = 0.0
    launched: float | None = None

    def weighted(self, u, w):
        """Power-normalized quadrature weights at dimensionless radii."""
        field = np.interp(u, self.u, self.field)
        field[u < self.inner_radius] = 0
        weighted = u * w * field
        if self.launched is not None:
            weighted *= np.sqrt(self.launched / (2 * np.dot(u * w, abs(field)**2)))
        return weighted


def radial_coordinates(pupil, z):
    a = pupil.aperture / 2
    scale = 2 * np.pi * a / (WAVELENGTH * z)
    chirp = np.pi * a**2 / WAVELENGTH * (1 / z - 1 / pupil.reference_z)
    return scale, chirp


def radial_sweep(pupils, z, radii, panels=160):
    """Evaluate the Fresnel Hankel integral in bands of shared output frequency."""
    u, w = long_link.shaper.panel_nodes(1., panels, order=8)
    weights = np.stack([p.weighted(u, w) for p in pupils])
    scale, chirp = np.array([radial_coordinates(p, z) for p in pupils]).transpose(1, 0, 2)
    result = np.empty((len(pupils), 2 * len(radii) - 1, len(z)))
    start = 0
    while start < len(z):
        end = np.searchsorted(z, z[start] * 2, side="right")
        argument_step = .10
        limit = scale[:, start].max() * radii[-1]
        arguments = argument_step * np.arange(2 + int(limit / argument_step))
        entrance = weights[:, None, :] * np.exp(1j * chirp[:, start:end, None] * u**2)
        entrance = entrance.reshape(-1, len(u)).T
        real, imag = np.ascontiguousarray(entrance.real), np.ascontiguousarray(entrance.imag)
        transforms = np.empty((len(arguments), entrance.shape[1]), dtype=complex)
        for low in range(0, len(arguments), 512):
            sample = slice(low, low + 512)
            kernel = model.j0(arguments[sample, None] * u)
            transforms[sample] = kernel @ real + 1j * (kernel @ imag)
        for index in range(len(pupils)):
            for j, column in enumerate(range(start, end)):
                profile = np.interp(scale[index, column] * radii, arguments,
                                    transforms[:, index * (end - start) + j])
                irradiance = abs(profile)**2 * scale[index, column]**2 / np.pi
                result[index, :, column] = np.r_[irradiance[:0:-1], irradiance]
        start = end
    return result


def received_power(pupil, z, radius):
    """Physical receiver power per reference watt integrated over a centered disk."""
    u, w = long_link.shaper.panel_nodes(1., 128, order=8)
    t, wt = model.nodes(64)
    scale, chirp = radial_coordinates(pupil, z)
    amplitude = model.j0(scale * radius * np.outer(t, u)) @ (
        pupil.weighted(u, w) * np.exp(1j * chirp * u**2))
    return 2 * (scale * radius)**2 * np.dot(t * wt, abs(amplitude)**2)


def join_radii(radii):
    return np.r_[-radii[:0:-1], radii]


def early_slices(z, x):
    """Use the saved Cartesian pupils for the non-axisymmetric 10 km cases."""
    u, pitch, coverage, inputs = early.direct_pupils()
    profiles = []
    for field in inputs[1:4]:
        norm = np.sqrt(np.sum(coverage * abs(field)**2) * pitch**2)
        profiles.append(coverage * field * pitch**2 / norm)
    maps = np.empty((len(profiles), len(x), len(z)))
    for i, distance in enumerate(z):
        chirp = np.pi / (WAVELENGTH * distance)
        axis = np.exp(1j * chirp * u**2)
        kernel = np.exp(1j * chirp * (u**2 - 2 * x[:, None] * u))
        for j in (0, 1):
            e = kernel @ (axis @ profiles[j])
            maps[j, :, i] = abs(e / (WAVELENGTH * distance))**2
        # Follow the Airy beam's diagonal lobe with signed distance along x = y.
        diagonal = np.exp(1j * chirp * (u**2 - np.sqrt(2) * x[:, None] * u))
        e = np.sum((diagonal @ profiles[2]) * diagonal, axis=1)
        maps[2, :, i] = abs(e / (WAVELENGTH * distance))**2
    return maps


def short_pupils():
    u, _ = model.nodes(160)
    size = early.PUPIL_RADIUS
    labels = [
        "Clipped Gaussian", "Collimated top-hat", "Wide Gaussian + focus",
        "Top-hat + focus", "Bessel-Gaussian + focus", "Top-hat + quartic mask",
        "Gaussian + 10 km focus", "Gaussian + transferred quadratic",
        "Gaussian + transferred quartic mask",
    ]
    settings = [
        ("Gaussian", .05, 0., 0., 0.), ("Top-hat", .05, 0., 0., 0.),
        ("Gaussian", .15, .1, 0., 0.), ("Top-hat", .05, .1, 0., 0.),
        ("Gaussian", .1175, .1, 2.5, 0.), ("Top-hat", .05, -.225, 0., -1.175),
        ("Gaussian", .05, .1, 0., 0.), ("Gaussian", .05, -.225, 0., 0.),
        ("Gaussian", .05, -.225, 0., -1.175),
    ]
    pupils = []
    for label, (family, waist, inverse_focus_km, ring, quartic) in zip(labels, settings):
        amplitude = np.ones_like(u) if family == "Top-hat" else np.exp(-(size * u / waist)**2) * model.j0(ring * u)
        phase = -np.pi * size**2 / WAVELENGTH * (inverse_focus_km / 1000) * u**2 + quartic * u**4
        pupils.append(RadialPupil(label, 2 * size, u, amplitude * np.exp(1j * phase), launched=1.))
    expected = np.array([.98124, 1.356, 1.3716, 1.3783, .8198, 1.3600, .9939, .8675, .9753])
    actual = [100 * received_power(p, 10_000, .02) for p in pupils]
    np.testing.assert_allclose(actual, expected, atol=.001, rtol=0)
    return pupils


def main_pupils():
    labels = [
        "Collimated Gaussian", "Focused Gaussian", "Collimated Gaussian",
        "Focused Gaussian", "60 cm focused Gaussian", "65 cm focused Gaussian",
        "70 cm collimated Gaussian", "90 cm focused Gaussian",
        "Original phase plates + focus", "Retuned phase plates + focus",
        "Compact phase plates + focus", "Clear opening", "Single focusing optic",
        "Absorbing mask + focus", "Two-element shaper + focus",
        "Receiver-matched pair + focus",
    ]
    saved = long_link.saved_designs()
    pupils = [
        RadialPupil(label, tx, u, field, long_link.dist,
                    launched=2 * np.dot(u * w, abs(field)**2))
        for label, (_, tx, u, w, field) in zip(labels, saved, strict=True)
    ]
    rows = (PROJECT / "beam-benchmark-catalog.md").read_text(encoding="utf-8").splitlines()
    table = [line.split("|")[1:-1] for line in rows if line.startswith("|")][2:18]
    for pupil, i in zip(pupils, [0, 1, 4, 5, 7, 8, 9, 10, 2, 3, 6, 11, 12, 13, 14, 15], strict=True):
        expected = float(table[i][-2])
        np.testing.assert_allclose(1000 * received_power(pupil, 100_000, .15), expected, atol=.015)
    return pupils


def far_pupils():
    fields = [f for group in far.get_fields() for f in group]
    labels = [
        "Top-hat + 10 km focus", "Top-hat + original quartic mask", "Top-hat + 400 km focus",
        "Gaussian amplitude taper", "Annular pupil", "Minimum-D₅₀ pupil",
        "Width and power optimized pupil", "10.00 cm Gaussian diameter",
        "13.38 cm Gaussian diameter", "15.00 cm Gaussian diameter",
        "16.00 cm Gaussian diameter", "18.00 cm Gaussian diameter",
        "Tuned Gaussian + focus", "Original phase plates + focus",
    ]
    pupils = []
    for i, (label, field) in enumerate(zip(labels, fields, strict=True)):
        if i == len(fields) - 1:
            source_u, w = long_link.shaper.panel_nodes(1., 112)
        else:
            source_u, w = model.nodes(len(field.u))
        np.testing.assert_allclose(field.u, source_u)
        profile = field.weighted_field / (field.u * w * np.sqrt(2 * field.pupil_norm))
        # Integrate the original sharp annular edge at exactly 0.4 of the outer radius.
        if i == 4:
            profile = np.ones_like(field.u)
        pupils.append(RadialPupil(label, field.tx, field.u, profile, far.Z,
                                  inner_radius=.4 if i == 4 else 0., launched=field.launch_fraction))
    with (WORK / "400km-arrival-values.csv").open(encoding="utf-8") as f:
        for i, (pupil, row) in enumerate(zip(pupils, csv.DictReader(f), strict=True)):
            actual = 1e6 * received_power(pupil, far.Z, float(row["rx_m"]) / 2)
            tolerance = .05 if i == 4 else .06
            np.testing.assert_allclose(actual, float(row["receiver_uW_W"]), atol=tolerance, rtol=4e-4)
    return pupils


def print_checks():
    z = np.array([1000., 2300., 10_000.])
    r = np.linspace(0, .72, 209)
    pupils = short_pupils()
    pair = [pupils[0], pupils[5]]
    low = radial_sweep(pair, z, r, panels=80)
    high = radial_sweep(pair, z, r, panels=160)
    np.testing.assert_allclose(high, low, atol=2e-7, rtol=6e-5)
    # The Cartesian central cuts and radial Fresnel solver agree on the clipped Gaussian.
    sample_x = np.linspace(-.60, .60, 101)
    arrays, _ = early.direct_fields()
    row = arrays[0][len(early.coordinates) // 2]
    expected = np.interp(sample_x, early.coordinates, row)
    actual = radial_sweep(pair[:1], z[-1:], sample_x[50:])[0, :, 0]
    np.testing.assert_allclose(actual, expected, atol=.007, rtol=.002)
    print("Verified irradiance quadrature and short-link benchmarks.", flush=True)


class Atlas:
    def __init__(self, page_offset=0):
        self.pages = []
        self.cases = 0
        self.page_offset = page_offset

    def add(self, key, title, subtitle, z, x, labels, maps, window, color, *,
            z_unit="km", x_unit="m", cuts="Axial slice through the beam center",
            scale_text="1 W at the input", markers=None):
        figures_dir = BUILD / "pages"
        figures_dir.mkdir(parents=True, exist_ok=True)
        assert len(labels) == len(maps)
        assert maps.shape[1:] == (len(x), len(z)) and np.isfinite(maps).all() and maps.min() >= 0
        count = len(labels)
        self.cases += count
        cols = 2 if count in (2, 4) else 3 if count <= 6 else 4
        rows = (count + cols - 1) // cols
        fig, axes = plt.subplots(rows, cols, squeeze=False, sharex=True, sharey=True,
                                 figsize=PAGE_SIZE, facecolor="white")
        fig.subplots_adjust(left=.085, right=.857, bottom=.153, top=.775,
                           wspace=.22, hspace=.34)
        fig.text(.085, .953, title, va="top", fontsize=25, weight="bold", color="#173442")
        fig.text(.085, .879, subtitle, va="top", fontsize=13, color="#49636f")
        norm = LogNorm(*color)
        font = FontProperties(family="DejaVu Sans", weight="bold", size=11.2 if cols < 4 else 9.9)
        inner_ticks = plt.MaxNLocator(4).tick_values(z[0], z[-1])
        inset = .09 * (z[-1] - z[0])
        ticks = np.r_[z[0], inner_ticks[(inner_ticks > z[0] + inset) & (inner_ticks < z[-1] - inset)], z[-1]]
        for i, ax in enumerate(axes.flat):
            if i >= count:
                ax.set_visible(False)
                continue
            image = ax.pcolormesh(z, x, np.maximum(maps[i], norm.vmin), shading="nearest", norm=norm, cmap="magma")
            ax.set(xlim=(z[0], z[-1]), ylim=(-window, window))
            title_width = ax.get_position().width * PAGE_SIZE[0] * 72
            lines, line = [], ""
            for word in labels[i].split():
                candidate = (line + " " + word).strip()
                if line and TextPath((0, 0), candidate, prop=font).get_extents().width > title_width:
                    lines.append(line)
                    line = word
                else:
                    line = candidate
            ax.set_title("\n".join([*lines, line]), fontproperties=font, color="#173442", pad=9)
            if markers and i in markers:
                ax.axvline(markers[i], linestyle=(0, (4, 3)), color="#81edf0", lw=1.0, alpha=.9)
            ax.tick_params(axis="both", labelsize=9, length=3, colors="#405963",
                           labelleft=i % cols == 0, labelbottom=i + cols >= count)
            ax.yaxis.set_major_locator(plt.MaxNLocator(5, symmetric=True))
            ax.set_xticks(ticks, [f"{tick:g}" for tick in ticks])
            for spine in ax.spines.values():
                spine.set_color("#a9b5bb")
        bar = fig.colorbar(image, cax=fig.add_axes((.885, .254, .014, .419)), extend="both")
        bar.set_label("Irradiance (W/m²), log scale", labelpad=9, fontsize=11, color="#405963")
        bar.ax.tick_params(labelsize=9, colors="#405963")
        bar.outline.set_edgecolor("#a9b5bb")
        fig.supxlabel(f"Propagation distance ({z_unit})", x=.47, y=.088, fontsize=11.5, color="#405963")
        fig.supylabel(f"Position across beam ({x_unit})", x=.031, y=.465, fontsize=11.5, color="#405963")
        fig.text(.085, .035, f"{cuts}  ·  {scale_text}  ·  4 µm, diffraction only",
                 va="bottom", fontsize=9.1, color="#49636f")
        fig.text(.935, .035, str(self.page_offset + len(self.pages) + 1),
                 ha="right", va="bottom", fontsize=9, color="#49636f")
        path = figures_dir / (key + ".png")
        fig.savefig(path, dpi=180)
        plt.close(fig)
        self.pages.append((key, title, path))
        print(f"Rendered {title} ({count} maps).", flush=True)

    def radial_page(self, key, title, subtitle, z, r, pupils, maps, window, color,
                    *, z_factor=.001, x_factor=1., **kwargs):
        self.add(key, title, subtitle, z * z_factor, join_radii(r) * x_factor,
                 [p.name for p in pupils], maps, window, color, **kwargs)

    def save(self, filename="beam-propagation-maps.pdf"):
        OUTPUT.mkdir(parents=True, exist_ok=True)
        stage = BUILD / filename
        width, height = (72 * size for size in PAGE_SIZE)
        pdf = Canvas(str(stage), pagesize=(width, height))
        pdf.setTitle("Mid-IR beam propagation maps")
        for key, title, path in self.pages:
            pdf.bookmarkPage(key)
            pdf.addOutlineEntry(title, key, level=0)
            pdf.drawImage(ImageReader(str(path)), 0, 0, width=width, height=height)
            pdf.showPage()
        pdf.save()
        print(f"Prepared {self.cases} panels across {len(self.pages)} pages at {stage}.", flush=True)


def grid(first, last):
    return np.unique(np.r_[np.geomspace(first, last, 55), np.linspace(first, last, 157)])


def early_pages(atlas):
    z = grid(1000, 10_000)
    r = np.linspace(0, .72, 281)
    x = join_radii(r)
    pupils = short_pupils()
    maps = radial_sweep(pupils, z, r)
    lg, hg, airy = early_slices(z, x)
    wz = .05 * np.sqrt(1 + (z * WAVELENGTH / (np.pi * .05**2))**2)
    ideal = 2 / (np.pi * wz**2) * np.exp(-2 * (x[:, None] / wz)**2)
    atlas.add("10km-families", "Beam families along the 10 km link",
              "Analytical Gaussian and five finite-aperture profiles with a 15 cm transmitter",
              z / 1000, x * 100, ["Unclipped Gaussian", "Clipped Gaussian",
                                  "Laguerre-Gaussian (charge 1)", "Hermite-Gaussian (two lobes)",
                                  "Finite-energy Airy", "Collimated top-hat"],
              np.array([ideal, maps[0], lg, hg, airy, maps[1]]), 69., (.003, 350.),
              x_unit="cm", cuts="Center slices, with the Airy slice on the x = y diagonal",
              scale_text="1 W launched")
    atlas.radial_page("10km-masks", "Focused beams and phase masks along 10 km",
                      "One fixed launch setting per panel, with a 15 cm transmitter",
                      z, r, pupils[2:], maps[2:], 52., (.003, 350.),
                      x_factor=100., x_unit="cm", scale_text="1 W launched")


def hundred_pages(atlas, pupils, legacy):
    z = grid(1000, 100_000)
    r = np.linspace(0, 3.25, 361)
    maps = radial_sweep(pupils, z, r)
    for key, title, subtitle, ids, window in (
        ("100km-30cm", "30 cm Gaussian and phase-plate designs",
         "100 km link with a 30 cm transmitter and a 30 cm receiver", [0, 1, 8, 9], 3.1),
        ("100km-45cm", "Compact phase plates and Gaussian controls",
         "100 km link with a 45 cm transmitter and a 30 cm receiver", [2, 3, 10], 1.7),
        ("100km-larger", "Larger Gaussian transmitters",
         "100 km link with a 30 cm receiver", [4, 5, 6, 7], 1.5),
        ("100km-uniform", "Uniform-input optical designs",
         "100 km link with a 65 cm transmitter and a 30 cm receiver", [11, 12, 13, 14, 15], 1.65),
    ):
        atlas.radial_page(key, title, subtitle, z, r, [pupils[i] for i in ids], maps[ids], window, (1e-4, 40.))
    old_r = np.linspace(0, 5, 361)
    old_maps = radial_sweep(legacy, z, old_r)
    atlas.radial_page("100km-15cm", "Earlier 15 cm transmitter along 100 km",
                      "Uniform pupil with three different fixed phases, observed out to 100 km",
                      z, old_r, legacy, old_maps, 5., (1e-4, 150.), scale_text="1 W launched")
    return z, r, maps


def four_hundred_pages(atlas, pupils):
    z = grid(4000, 400_000)
    r = np.linspace(0, 24, 481)
    maps = radial_sweep(pupils, z, r)
    for key, title, subtitle, ids, window, power in (
        ("400km-pupils", "Pupil and phase designs along 400 km",
         "15 cm transmitter and 4 cm receiver", list(range(7)), 24., "1 W launched"),
        ("400km-gaussian-fill", "Gaussian launch sizes along 400 km",
         "15 cm transmitter and 400 km focus", list(range(7, 12)), 24., "1 W at the input"),
        ("400km-plates", "30 cm Gaussian and phase plates along 400 km",
         "30 cm transmitter and receiver, with 400 km focus", [12, 13], 12., "1 W at the input"),
    ):
        atlas.radial_page(key, title, subtitle, z, r, [pupils[i] for i in ids], maps[ids], window,
                          (1e-5, 12.), scale_text=power)


def bench_page(atlas, z, r, maps):
    ids = (0, 2, 10, 5, 6)
    labels = [
        "3 mm stop, collimated Gaussian", "4.5 mm stop, collimated Gaussian",
        "4.5 mm stop, compact phase plates", "6.5 mm stop, focused Gaussian",
        "7 mm stop, collimated Gaussian",
    ]
    # Fresnel scaling by 1/100 in width and 1/10,000 in distance; 1 mW reference.
    atlas.add("10m-bench", "Scaled 10 m bench test",
              "Five equivalents of the 100 km cases with a 3 mm receiver opening",
              z * 1e-4, join_radii(r) * 10, labels, 10 * maps[list(ids)], 17., (1e-3, 400.),
              z_unit="m", x_unit="mm", scale_text="1 mW at the input")


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
    print_checks()
    main = main_pupils()
    far_cases = far_pupils()
    print("Checked receiver irradiance integrals against the 100 and 400 km benchmarks.", flush=True)
    atlas = Atlas()
    early_pages(atlas)
    z, r, maps = hundred_pages(atlas, main, far_cases[:3])
    four_hundred_pages(atlas, far_cases)
    bench_page(atlas, z, r, maps)
    assert atlas.cases == 51
    atlas.save()


if __name__ == "__main__":
    main()
