"""Reconstruct the catalog's 400 km fields from the original simulation modules."""
import csv
from dataclasses import dataclass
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
SOURCE = HERE.parent
sys.path.insert(0, str(SOURCE))
sys.dont_write_bytecode = True
phase = import_module("phase-mask-400km")
design = import_module("phase-design-400km")
pair = import_module("two-phase-shaper")
sim = design.sim
Z = 400_000
LZ = sim.WAVELENGTH * Z


@dataclass
class Field:
    name: str
    tx: float
    rx: float
    u: np.ndarray
    weighted_field: np.ndarray
    pupil_norm: float
    norm_label: str
    launch_fraction: float

    @property
    def scale(self):
        return np.pi * self.tx / LZ

    def intensity(self, radii):
        """Physical irradiance in W m⁻² per reference W."""
        c = self.scale * np.atleast_1d(radii)
        result = []
        for block in np.array_split(c, max(1, (len(c) + 799) // 800)):
            amplitude = sim.j0(np.outer(block, self.u)) @ self.weighted_field
            result.append(abs(amplitude)**2)
        return self.scale**2 / (2 * np.pi * self.pupil_norm) * np.concatenate(result)

    def disk(self, radius):
        t, w = sim.nodes(80)
        return 2 * np.pi * radius**2 * np.dot(t*w, self.intensity(radius*t))

    def diameter(self, target_fraction):
        lo, hi = 0., 12. / self.scale
        while self.disk(hi) < target_fraction * self.launch_fraction:
            hi *= 1.5
        for _ in range(36):
            mid = (lo + hi) / 2
            if self.disk(mid) < target_fraction * self.launch_fraction:
                lo = mid
            else:
                hi = mid
        return lo + hi

    def fwhm(self):
        maximum = self.intensity(0.)[0]
        lo, hi = 0., 3. / self.scale
        for _ in range(36):
            mid = (lo + hi) / 2
            if self.intensity(mid)[0] > maximum / 2:
                lo = mid
            else:
                hi = mid
        return lo + hi


def field_from_profile(name, tx, rx, u, w, profile, incident_beta=None):
    power_integral = np.dot(u*w, abs(profile)**2)
    norm = power_integral if incident_beta is None else 1 / (4 * incident_beta)
    label = "launched" if incident_beta is None else "incident"
    return Field(name, tx, rx, u, u*w*profile, norm, label, power_integral/norm)


def amplitude_eigenprofiles(u, w):
    """Recreate the two modes in the catalog's 80-node aperture model."""
    root = np.sqrt(u*w)
    uniform = np.sqrt(2) * root

    def aperture_operator(c):
        h = c * root[:, None] * sim.j0(c*np.outer(u, u)) * root
        return h.T @ h

    rx = aperture_operator(np.pi * .15 * .02 / LZ)
    rx /= uniform @ rx @ uniform
    profiles = []
    for weight in (0., .25):
        lo, hi = 1.6, 1.85
        for _ in range(35):
            c = (lo+hi)/2
            disk = aperture_operator(c)
            _, eigenvecs = np.linalg.eigh(disk + weight*rx)
            eigenvec = eigenvecs[:, -1]
            if eigenvec @ disk @ eigenvec < .5:
                lo = c
            else:
                hi = c
        profile = eigenvec * np.sign(eigenvec @ root) / root
        profiles.append(profile)
    return profiles


def get_fields():
    names = ("Uniform · 10 km focus", "Uniform · quartic mask", "Uniform · 400 km focus")
    p_u, p_f, _ = phase.pupil(np.array([400.]), 160)
    launch = [
        Field(name, .15, .04, p_u, weight, .5, "launched", 1.)
        for name, weight in zip(names, p_f[0])
    ]
    u, w = sim.nodes(80)
    mode, mode_balanced = amplitude_eigenprofiles(u, w)
    for name, profile in (
        ("Gaussian taper · g = 0.35", np.exp(-.35*u*u)),
        ("Annulus · inner radius 0.4a", u >= .4),
        ("Minimum D₅₀ amplitude", mode),
        ("Width–power amplitude", mode_balanced),
    ):
        launch.append(field_from_profile(name, .15, .04, u, w, profile))

    incident = []
    for radius in (5., 6.69, 7.5, 8., 9.):
        beta = 1.256 if radius == 6.69 else (7.5/radius)**2
        incident.append(field_from_profile(f"Gaussian · {radius:.2f} cm radius",
                                           .15, .04, u, w, np.exp(-beta*u*u), beta))

    pair_input = field_from_profile("Tuned Gaussian and focus", .30, .30, u, w,
                                    np.exp(-pair.BETA*u*u), pair.BETA)
    first, second = (np.loadtxt(SOURCE / f"remapper-{i}-phase.dat") for i in ("first", "second"))
    # Source tables store radius in mm. The output relay preserves integrated power.
    table = first[:, 0]/(1000*pair.A), first[:, 1]
    v, ww = pair.panel_nodes(1., 112)
    pair_output = pair.fresnel(.45, 0., 1., v, 112, table)
    correction = np.interp(v, second[:, 0]/(1000*pair.A), second[:, 1])
    pair_output *= np.exp(1j*correction)
    remapped = field_from_profile("Two phase plates and focus", .30, .30, v, ww,
                                  pair_output, pair.BETA)
    return launch, incident, [pair_input, remapped]


def map_fields(fields, radius):
    # Evaluate directly at the physical pixel centers, exploiting circular symmetry.
    # Integer squared grid distances avoid numerical duplication of the symmetric radii.
    npix = 321
    half = npix//2
    grid_index = np.arange(-half, half+1)
    squared, inverse = np.unique(grid_index[:, None]**2+grid_index**2, return_inverse=True)
    r = np.sqrt(squared)*radius/half
    images = [1000*f.intensity(r)[inverse].reshape(npix, npix) for f in fields]
    return images


def draw_maps(fields, rows, file, title, subtitle, radius, lo, hi, widths):
    cols = (len(fields)+rows-1)//rows
    figure = plt.figure(figsize=((12.8 if cols > 2 else 11.4), (6.10 if rows > 1 else 5.15)),
                        facecolor="white")
    axes = figure.subplots(rows, cols, squeeze=False, sharex=True, sharey=True)
    figure.subplots_adjust(left=.091, right=.85, bottom=(.152 if rows > 1 else .181),
                           top=.775, wspace=.18, hspace=.47)
    figure.text(.091, .957, title, fontsize=22, fontweight="bold", va="top", color="#16313e")
    figure.text(.091, .875, subtitle, fontsize=11.0, va="top", color="#415b69")
    norm = LogNorm(vmin=lo, vmax=hi)
    maps = map_fields(fields, radius)
    for ix, ax in enumerate(axes.flat):
        if ix >= len(fields):
            ax.set_visible(False)
            continue
        f = fields[ix]
        pix_half = radius*161/160
        im = ax.imshow(maps[ix], origin="lower", norm=norm, cmap="magma",
                       extent=(-pix_half, pix_half, -pix_half, pix_half), interpolation="none")
        ax.add_patch(Circle((0,0), widths[ix]/2, fill=False, edgecolor="#d0f4ff", lw=.9,
                            linestyle=(0,(4,2)), alpha=.9))
        ax.set(title=f.name, xlim=(-radius, radius), ylim=(-radius, radius))
        ax.title.set_fontsize(9.7 if cols > 2 else 11.3)
        ax.set_xticks((-radius, 0, radius))
        ax.set_yticks((-radius, 0, radius))
        ax.tick_params(length=2, labelsize=8, colors="#415b69")
        ax.label_outer()
        if rows == 2 and (ix+cols >= len(fields)):
            ax.tick_params(labelbottom=True)
    cb = figure.colorbar(im, cax=figure.add_axes([.884,.235,.020,.469]), extend="min")
    cb.set_label("Irradiance (mW/m² per "+fields[0].norm_label+" W)", fontsize=10.6)
    cb.ax.tick_params(labelsize=8.7)
    figure.supxlabel("Cross-range position (m)", x=.47, y=.090, fontsize=10.0, color="#415b69")
    figure.supylabel("Cross-range position (m)", x=.025, y=.46, fontsize=10.0, color="#415b69")
    figure.text(.091,.034,"Dashed circle marks D₅₀. Logarithmic color scale is shared within the figure.",
                fontsize=9.3, color="#415b69")
    figure.savefig(HERE / file, dpi=245)
    plt.close(figure)


def main():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.edgecolor":"#a7bac3",
                         "text.color":"#16313e","axes.titlecolor":"#16313e"})
    groups = get_fields()
    expected_d50 = [11.54241,11.48993,11.40975,11.32591,14.38443,11.32588,11.33491,
                    13.120,11.808,11.585,11.501,11.403,5.9044,5.7063]
    expected_rx = [8.54113,8.58745,8.67442,8.58694,7.26553,8.58906,8.63633,
                   6.171,7.066,6.932,6.750,6.262,1588.52,1936.84]
    all_beams = [f for group in groups for f in group]
    d50 = [f.diameter(.5) for f in all_beams]
    rx = [f.disk(f.rx/2)*1e6 for f in all_beams]
    np.testing.assert_allclose(d50, expected_d50, rtol=0, atol=.0006)
    np.testing.assert_allclose(rx, expected_rx, rtol=7e-6, atol=.0006)
    with (HERE/"400km-arrival-values.csv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(("design","tx_m","rx_m","power_denominator","I0_mW_m2_W",
                         "FWHM_m","D50_m","D80_m","D90_m","receiver_uW_W","launch_fraction"))
        for f, d, p in zip(all_beams, d50, rx):
            writer.writerow((f.name,f.tx,f.rx,f.norm_label,1000*f.intensity(0.)[0],f.fwhm(),
                             d,f.diameter(.8),f.diameter(.9),p,f.launch_fraction))
    draw_maps(groups[0], 2, "400km-15cm-launched-arrival.png",
              "Arrival patterns after 400 km",
              "4 µm  ·  15 cm transmitter  ·  4 cm receiver  ·  Equal launched power",
              24., .010, 7.0, d50[:7])
    draw_maps(groups[1], 2, "400km-15cm-gaussian-arrival.png",
              "Gaussian fill changes the arrival pattern",
              "400 km  ·  4 µm  ·  15 cm transmitter  ·  4 cm receiver  ·  Equal incident power",
              24., .010, 7.0, d50[7:12])
    draw_maps(groups[2], 1, "400km-30cm-remapper-arrival.png",
              "Phase plates brighten the core and rings",
              "400 km  ·  4 µm  ·  30 cm transmit and receive apertures  ·  Equal incident Gaussian power",
              12., .030, 28., d50[12:])
    print("All fourteen D50 and receiver power values reproduce the catalog.")


if __name__ == "__main__":
    main()
