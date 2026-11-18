"""Draw the axial irradiance maps for the two established mask comparisons."""
import importlib
from pathlib import Path
import sys

import numpy as np
from PIL import Image, ImageDraw, ImageFont

OUTPUT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(OUTPUT))
sim = importlib.import_module("tune-beams")
A, R, LAMBDA = sim.APERTURE, sim.CORE, sim.WAVELENGTH
BEAMS = [
    sim.Beam("Gaussian"),
    sim.Beam("Gaussian", focus=-.225, quartic=-1.175),
    sim.Beam("Top-hat", focus=.1),
    sim.Beam("Top-hat", focus=-.225, quartic=-1.175),
]
FLOOR_DB = -35


def irradiance(distances, observation_radii, n_pupil):
    """Return I/P_launch in m^-2 from the same radial Fresnel kernel as the sweep."""
    x, weight = sim.nodes(n_pupil)
    r = A*x
    measure = A*A*weight*x
    amplitude = np.array([
        np.exp(-(r/b.waist)**2) if b.family == "Gaussian" else np.ones_like(r)
        for b in BEAMS
    ]).T
    launch_power = 2*np.pi*np.sum(measure[:, None]*amplitude**2, axis=0)
    pupil = measure[:, None]*amplitude/np.sqrt(launch_power)
    focus = np.array([b.focus for b in BEAMS])
    quartic = np.array([b.quartic for b in BEAMS])
    maps = []
    for km in distances:
        q = np.pi/(LAMBDA*km*1000)
        phase = q*r[:, None]**2*(1-km*focus) + x[:, None]**4*quartic
        kernel = sim.j0(2*q*observation_radii[:, None]*r)
        real = kernel@(pupil*np.cos(phase))
        imag = kernel@(pupil*np.sin(phase))
        maps.append((2*q)**2*(real**2+imag**2))
    return np.array(maps)


def half_radii(maps, r):
    axis = maps[:, 0, :]
    below = maps <= .5*axis[:, None, :]
    if not np.all(np.any(below, axis=1)):
        raise RuntimeError("Observation window does not contain all half-maximum crossings.")
    hi = np.argmax(below, axis=1)[:, None, :]
    v1 = np.take_along_axis(maps, hi-1, axis=1)[:, 0, :]
    v2 = np.take_along_axis(maps, hi, axis=1)[:, 0, :]
    return r[hi[:, 0, :]-1] + (r[1]-r[0])*(v1-.5*axis)/(v1-v2)


def check(z, r, maps, half):
    indices = [0, 200, 450]  # 1, 5, 10 km on the 20 m grid.
    refined = irradiance(z[indices], r, 192)
    error = float(np.max(np.abs(maps[indices]-refined))/np.max(refined))
    if error > 2e-8:
        raise RuntimeError(f"Irradiance quadrature failed to converge: {error:g}")
    # Verify radiometric normalization and spot diameters against Steps 7 and 8.
    u, weight = sim.nodes(48)
    core = irradiance(z[indices], R*u, 192)
    core_percent = 100*np.einsum("j,zjb->zb", 2*np.pi*R**2*u*weight, core)
    expected_core = np.array([
        [23.57578, 21.25795, 17.38375, 12.62673],
        [3.72638, 3.70261, 5.31265, 5.14094],
        [.98124, .97527, 1.37832, 1.36003],
    ])
    expected_width = np.array([
        [6.4333, 6.9108, 3.06440, 2.78823],
        [17.3821, 17.2700, 13.72632, 13.66823],
        [34.4803, 34.3860, 27.43984, 27.39423],
    ])
    width_error = float(np.max(np.abs(200*half[indices]-expected_width)))
    core_error = float(np.max(np.abs(core_percent-expected_core)))
    if width_error > .025 or core_error > .0001:
        raise RuntimeError(f"Benchmark mismatch: {width_error:g} cm and {core_error:g} pp")
    print(f"Checks passed: map refinement {error:.2e}; benchmark width {width_error:.4f} cm; "
          f"benchmark power {core_error:.6f} percentage points.", flush=True)


def render(maps, half, radii):
    width, height = 1700, 1170
    bg, ink, muted, rule = "#ffffff", "#172932", "#425764", "#cfd8dd"
    image = Image.new("RGB", (width, height), bg)
    draw = ImageDraw.Draw(image)

    def font(size, bold=False):
        filename = "segoeuib.ttf" if bold else "segoeui.ttf"
        return ImageFont.truetype(str(Path("C:/Windows/Fonts") / filename), size)

    title, sub = font(46, True), font(25)
    column, panel, tick, note = font(26, True), font(23, True), font(19), font(20)
    palette = np.array([
        [0,0,4],[24,11,60],[66,10,104],[106,23,110],[147,38,103],
        [187,55,84],[221,81,58],[243,120,25],[252,166,9],[245,215,69],[252,255,164],
    ])
    t = np.linspace(0, 1, 256)
    lut = np.column_stack([np.interp(t, np.linspace(0,1,len(palette)), color)
                           for color in palette.T]).astype(np.uint8)
    reference = float(maps.max())

    def colors(data):
        db = 10*np.log10(np.maximum(data/reference, 10**(FLOOR_DB/10)))
        index = np.rint((db-FLOOR_DB)/(0-FLOOR_DB)*255).astype(np.uint8)
        return lut[index]

    draw.text((90, 43), "Beam irradiance before and after the phase mask", fill=ink, font=title)
    draw.text((92, 108), "4 µm  •  15 cm circular transmitter  •  equal launched power  •  diffraction only",
              fill=muted, font=sub)
    panel_w, panel_h = 653, 320
    px = [142, 875]
    py = [250, 671]
    draw.text((px[0], 168), "Before the quartic mask", fill=ink, font=column)
    draw.text((px[1], 168), "With the quartic mask", fill=ink, font=column)
    draw.line((px[0], 205, px[0]+panel_w, 205), fill=rule, width=2)
    draw.line((px[1], 205, px[1]+panel_w, 205), fill=rule, width=2)
    labels = [
        "Gaussian · flat wavefront",
        "Gaussian · transferred mask",
        "Top-hat · 10 km focus",
        "Top-hat · optimized mask",
    ]
    for index, label in enumerate(labels):
        row, col = divmod(index, 2)
        x0, y0 = px[col], py[row]
        panel_data = maps[:, :, index].T
        axial_slice = np.vstack([panel_data[:0:-1], panel_data])
        raster = Image.fromarray(colors(axial_slice)).resize((panel_w, panel_h), Image.Resampling.LANCZOS)
        image.paste(raster, (x0, y0))
        draw.text((x0, y0-12), label, anchor="ls", fill=ink, font=panel)
        draw.rectangle((x0, y0, x0+panel_w-1, y0+panel_h-1), outline="#353844")
        # Overlay the two half-maximum radii so the FWHM is readable at any range.
        x_plot = np.linspace(x0, x0+panel_w-1, len(half))
        scale = (panel_h-1)/(2*radii[-1])
        for sign in (-1, 1):
            y_plot = y0+(panel_h-1)/2 + sign*half[:, index]*scale
            points = list(zip(x_plot, y_plot))
            for start in range(0, len(points)-1, 10):
                segment = points[start:min(start+6,len(points))]
                if len(segment) > 1:
                    draw.line(segment, fill="#342b43", width=4)
                    draw.line(segment, fill="#fff7e1", width=2)
        for km in (1, 2, 4, 6, 8, 10):
            x_tick = x0+(km-1)*(panel_w-1)/9
            draw.line((x_tick,y0+panel_h,x_tick,y0+panel_h+6), fill=ink, width=2)
            draw.text((x_tick,y0+panel_h+11), str(km), anchor="mt", fill=muted, font=tick)
        if col == 0:
            for transverse_cm in (50, 25, 0, -25, -50):
                y_tick = y0+(50-transverse_cm)*(panel_h-1)/100
                draw.line((x0-6,y_tick,x0,y_tick), fill=ink, width=2)
                draw.text((x0-11,y_tick), str(transverse_cm).replace("-", "−"), anchor="rm",
                          fill=muted, font=tick)

    axis = Image.new("RGBA", (440, 44))
    ImageDraw.Draw(axis).text((220,22), "Transverse position, x (cm)", anchor="mm",
                              fill=ink, font=sub)
    axis = axis.rotate(90, expand=True)
    mid_y = (py[0]+py[-1]+panel_h)//2
    image.paste(axis, (34,mid_y-axis.height//2), axis)
    draw.text(((px[0]+px[-1]+panel_w)/2, 1035), "Propagation distance, z (km)",
              anchor="mt", fill=ink, font=sub)

    bar_x, bar_y, bar_w, bar_h = 1570, py[0], 30, py[-1]+panel_h-py[0]
    bar_index = np.rint(np.linspace(255,0,bar_h)).astype(np.uint8)
    image.paste(Image.fromarray(np.repeat(lut[bar_index, None, :], bar_w, axis=1)), (bar_x,bar_y))
    draw.rectangle((bar_x,bar_y,bar_x+bar_w-1,bar_y+bar_h-1), outline="#353844")
    draw.text((bar_x+bar_w/2, bar_y-12), "dB", anchor="ms", fill=ink, font=panel)
    for db in (0, -5, -10, -15, -20, -25, -30, FLOOR_DB):
        y = bar_y+(0-db)*(bar_h-1)/(0-FLOOR_DB)
        draw.line((bar_x+bar_w,y,bar_x+bar_w+6,y), fill=ink, width=2)
        draw.text((bar_x+bar_w+11,y), str(db).replace("-", "−"), anchor="lm", fill=muted, font=tick)

    draw.line((92,1093,1600,1093), fill=rule, width=2)
    draw.text((93,1111), f"Axial slice at y = 0  •  0 dB corresponds to {reference:.1f} W/m² for 1 W launched",
              fill=muted, font=note)
    # Use a high-contrast sample of the dashed contour for the legend.
    draw.rectangle((1100,1108,1151,1140), fill="#45314e")
    for x in (1105,1120,1135):
        draw.line((x,1124,x+9,1124), fill="#fff7e1", width=2)
    draw.text((1163,1124), "Half-maximum spot boundary", anchor="lm", fill=muted, font=note)
    path = OUTPUT / "phase-mask-irradiance-propagation.png"
    image.save(path, dpi=(300,300))
    print(f"Shared peak reference: {reference:.6f} m^-2. Saved {path}", flush=True)


if __name__ == "__main__":
    z = np.linspace(1,10,451)
    r = np.linspace(0,.50,481)
    maps = irradiance(z,r,128)
    half = half_radii(maps,r)
    check(z,r,maps,half)
    render(maps,half,r)
