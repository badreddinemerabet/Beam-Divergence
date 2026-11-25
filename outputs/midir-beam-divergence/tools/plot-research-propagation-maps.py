"""Add the later, fixed research pupils to the axial propagation atlas."""

from importlib import import_module
from pathlib import Path

import numpy as np
from pypdf import PdfReader, PdfWriter


maps = import_module("plot-beam-propagation-maps")
limits = import_module("design-minimum-d90-beam")
joint = import_module("design-joint-diffraction-beam")
jinc = import_module("design-two-jinc-beam")
relay = import_module("design-passive-relay-100km")
pointing = import_module("design-pointing-tolerant-beam")
coherence = import_module("design-direct-coherence-diversity")


def radial_page(atlas, key, title, subtitle, pupils, z, window, color=(1e-4, 30.)):
    r = np.linspace(0, window, 301)
    result = maps.radial_sweep(pupils, z, r)
    atlas.radial_page(key, title, subtitle, z, r, pupils, result, window, color,
                      scale_text="1 W launched")


def radial_designs(atlas):
    u, w = maps.model.nodes(112)
    coefficient, _ = jinc.design(u, w)
    beta = jinc.gaussian_at_limit(u, w)
    pupils = [
        maps.RadialPupil(label, .65, u, field, 100e3, launched=1.)
        for label, field in (
            ("Focused uniform pupil", np.ones_like(u)),
            ("Earlier focused Gaussian", np.exp(-limits.BETA * u**2)),
            ("Gaussian with matching D₉₀", np.exp(-beta * u**2)),
            ("Two-jinc beam", jinc.basis(u) @ [1., coefficient]),
        )
    ]
    actual = 1000 * maps.received_power(pupils[-1], 100e3, .15)
    np.testing.assert_allclose(actual, jinc.metrics(u, w, pupils[-1].field)[1], atol=.02)
    radial_page(atlas, "100km-two-jinc", "Two-jinc beam and focused controls",
                "100 km link with a 65 cm transmitter and 30 cm receiver",
                pupils, maps.grid(3000., 100e3), 1.5)

    _, prolate, _ = limits.minimum_pupil(u, w)
    gaussian = np.exp(-limits.BETA * u**2)
    pupils = [
        maps.RadialPupil(label, tx, u, field, focus, launched=1.)
        for label, tx, field, focus in (
            ("65 cm Gaussian, 100 km focus", .65, gaussian, 100e3),
            ("65 cm prolate, 100 km focus", .65, prolate, 100e3),
            ("1 m prolate, 100 km focus", 1., prolate, 100e3),
            ("1 m Gaussian, 160 km focus", 1., gaussian, 160e3),
            ("1 m collimated prolate", 1., prolate, np.inf),
            ("1 m Gaussian, 100 km focus", 1., gaussian, 100e3),
        )
    ]
    radial_page(atlas, "400km-prolate", "Prolate pupils and Gaussian focus",
                "The launch aperture and focus stay fixed within each panel",
                pupils, maps.grid(10e3, 400e3), 4.0, (1e-5, 25.))

    u, w = maps.model.nodes(56)
    profiles = [joint.optimum(2., u, w, *args)[1] for args in
                ((), ((.605, joint.ORIGINAL_ANGLE), 0), ((joint.ORIGINAL_DIAMETER, 3.33e-6), 1))]
    profiles.append(joint.gaussian_control(2., u, w)[2])
    labels = ["Balanced structured pupil", "100 km width priority",
              "Far-field angle priority", "Retuned Gaussian"]
    pupils = [maps.RadialPupil(label, 2., u, field, launched=1.)
              for label, field in zip(labels, profiles, strict=True)]
    radial_page(atlas, "400km-joint", "Joint optimization of spot size and angle",
                "Four fixed launch fields through the same 2 m aperture",
                pupils, maps.grid(10e3, 400e3), 4.0, (1e-5, 25.))


def relay_page(atlas):
    solver = relay.RadialPropagation(84)
    u, w = solver.nodes, solver.weights
    sites = np.array([53_778., 72_402.])
    z = np.unique(np.r_[maps.grid(2000., 100e3), sites])
    for site in sites:
        # Place a sample at the relay plane, then resume the Fresnel integral
        # 1 km beyond it so the very short propagation integral stays resolved.
        z = z[(z <= site) | (z >= site + 1000.)]
    r = np.linspace(0, 1.55, 401)
    a = 2 * relay.EQUAL_AREA_RADIUS
    equal_area = joint.optimum(a, u, w, relay.JOINT_REFERENCE)[1]
    gaussian = np.exp(-limits.BETA * u**2)
    direct = [
        maps.RadialPupil("65 cm direct tuned Gaussian", .65, u, gaussian, 100e3, launched=1.),
        maps.RadialPupil("1 m direct weak-focus Gaussian", 1., u, gaussian, 160e3, launched=1.),
        maps.RadialPupil("1.193 m direct joint optimum", a, u, equal_area, launched=1.),
    ]
    result = list(maps.radial_sweep(direct, z, r))
    labels = [case.name for case in direct]
    for title, site, beta, strength, expected in (
        ("Weak-focus relay at 53.78 km", sites[0], 2.325, .15069, .3597),
        ("Smallest-spot relay at 72.40 km", sites[1], 1.31460, 1., .9062),
    ):
        launch = maps.RadialPupil(title, .65, u, np.exp(-beta * u**2), site, launched=1.)
        transmitted = np.sqrt(relay.THROUGHPUT) * solver.relay_first(site / 100e3) @ solver.gaussian(beta)
        pupil = transmitted / (np.sqrt(2.) * solver.root_weight)
        second = maps.RadialPupil(title, 1., u, pupil, (100e3 - site) / strength,
                                 launched=np.linalg.norm(transmitted)**2)
        np.testing.assert_allclose(maps.received_power(second, 100e3 - site, .15), expected, atol=.0003)
        left = maps.radial_sweep([launch], z[z < site], r)[0]
        right = maps.radial_sweep([second], z[z > site] - site, r)[0]
        relay_plane = abs(np.interp(r / .50, u, pupil, right=0))**2 / (np.pi * .50**2)
        result.append(np.column_stack((left, np.r_[relay_plane[:0:-1], relay_plane], right)))
        labels.append(title)
    atlas.add("100km-relays", "Direct propagation and passive relays",
              "100 km link. The cyan line marks the 1 m relay aperture plane.",
              z / 1000, maps.join_radii(r), labels, np.array(result), 1.5, (1e-4, 110.),
              scale_text="1 W launched", markers={3: sites[0] / 1000, 4: sites[1] / 1000})


def disk_slices(z, x, aperture, sample_fields, reference_z):
    """Propagate x-axis cuts of fields normalized on the unit disk."""
    ux, wx = maps.model.nodes(240)
    uy, wy = maps.model.nodes(56)
    xp = 2 * ux - 1
    y_extent = np.sqrt(1 - xp**2)
    x_disk, y_disk = np.broadcast_arrays(xp[:, None], y_extent[:, None] * (2 * uy - 1))
    fields = sample_fields(x_disk.ravel(), y_disk.ravel()).reshape(*x_disk.shape, -1)
    disk_weights = 4 * wx[:, None] * wy * y_extent[:, None]
    norm = np.sum(disk_weights[:, :, None] * abs(fields)**2, axis=(0, 1))
    np.testing.assert_allclose(norm, 1., atol=1e-4)
    weighted = fields * disk_weights[:, :, None]
    r_squared = x_disk**2 + y_disk**2
    results = np.empty((fields.shape[-1], len(x), len(z)))
    for index, distance in enumerate(z):
        a = aperture / 2
        scale = 2 * np.pi * a / (maps.WAVELENGTH * distance)
        chirp = np.pi * a**2 / maps.WAVELENGTH * (1 / distance - 1 / np.asarray(reference_z))
        projection = np.sum(weighted * np.exp(1j * r_squared[:, :, None] * chirp), axis=1)
        field = np.exp(-1j * scale * np.outer(x, xp)) @ projection
        results[:, :, index] = abs(scale / (2 * np.pi) * field.T)**2
    return results


def pointing_profiles(basis, limit, cap):
    wave, bound, _, width, corner = pointing.construct(basis, limit, 1., 110e3, cap)
    active = [corner]
    if limit > 8:
        x = np.linspace(8.4, 8.9, 51)
        for _ in range(6):
            powers = pointing.offset_scan(basis, wave[None, :], 110e3, x, [1.]).ravel()
            i = np.argmin(powers)
            if abs(powers[i] - bound) < 2e-8:
                break
            interior = basis.receiver_matrix(110e3, x[i] * 1e-6, 1e-6) * basis.blocks
            active = [corner, interior]
            wave, bound, _, _ = pointing.add_interior_constraint(basis, corner, width, interior)
    projector = pointing.gaussian_projector(basis)
    circular = pointing.best_gaussian(projector, active, width, False)[2]
    elliptical = pointing.best_gaussian(projector, active, width, True)[2]
    return np.column_stack((projector(.8730276117, .8730276117), circular, elliptical, wave))


def pointing_pages(atlas):
    basis = pointing.PupilBasis(10)
    z = np.unique(np.r_[maps.grid(5000., 110e3), 100e3])
    x = np.linspace(-1.8, 1.8, 401)
    for key, title, limit, cap, expected in (
        ("pointing-8", "Pointing-tolerant designs for the ±8 µrad window", 8., 1.221, 121.54),
        ("pointing-10", "Pointing-tolerant designs for the ±10 µrad window", 10., 1.500, 109.19),
    ):
        coefficients = pointing_profiles(basis, limit, cap)
        center_receive = 1000 * pointing.energy(coefficients[:, -1], basis.receiver_matrix(100e3))
        np.testing.assert_allclose(center_receive, expected, atol=.07)
        result = disk_slices(z, x, .65, lambda px, py: basis.pupil(px, py) @ coefficients, 100e3)
        k = np.searchsorted(z, 100e3)
        scale = pointing.SCALE / 100e3
        reference = abs(scale * (basis.transfer(100e3, scale * x, 0. * x) @ coefficients).T)**2
        np.testing.assert_allclose(result[:, :, k], reference, atol=2e-5, rtol=2e-5)
        atlas.add(key, title, "Centered, clear-air slices through the horizontal pointing axis",
                  z / 1000, x, list(pointing.NAMES), result, 1.8, (1e-4, 30.), scale_text="1 W launched")


def coherence_page(atlas):
    z = maps.grid(15e3, 500e3)
    x = np.linspace(-5, 5, 501)
    with np.load(maps.PROJECT / "direct-coherence-diversity-benchmark.npz") as f:
        order = [(int(n), int(m), "cos" if trig == "c" else "sin") for n, m, trig in f["mode_order"]]
        basis = pointing.PupilBasis(max(n for n, _, _ in order))
        assert basis.modes == order
        design = coherence.pupils(26, 56, 5)
        u, w = maps.model.nodes(80)
        c90, _, _ = limits.minimum_pupil(u, w)
        _, eig = np.linalg.eigh(coherence.focus_matrix(design, c90))
        simplified, simplified_weights = coherence.components_of(coherence.symmetric_mixture(design, .155))
        modules = np.column_stack((eig[:, -1], f["modes"], simplified, f["compact_modes"]))
        focus = np.r_[np.full(7, 500e3), np.full(3, 1e6)]
        assert modules.shape[1] == len(focus)
        component_maps = disk_slices(z, x, 1., lambda px, py: basis.pupil(px, py) @ modules, focus)
        compact = component_maps[7:]
        dominant = int(np.argmax(f["compact_power_fractions"]))
        def reduced(side_power):
            weights = np.full(3, side_power / 2)
            weights[dominant] = 1 - side_power
            return np.einsum("j,jxz->xz", weights, compact)
        results = [
            component_maps[0],
            np.einsum("j,jxz->xz", f["power_fractions"], component_maps[1:4]),
            np.einsum("j,jxz->xz", simplified_weights, component_maps[4:7]),
            reduced(.145), reduced(.041), reduced(.133),
        ]
    atlas.add("500km-coherence", "Clear-air slices for the 500 km mode designs",
              "1 m transmitter. Each mixture sums the mode irradiances with their power weights.",
              z / 1000, x, ["Focused prolate control", "Optimized three-mode mixture",
                           "Simplified three-mode mixture", "Compact mix, 14.5% auxiliary power",
                           "Compact mix, 4.1% auxiliary power", "Compact mix, 13.3% auxiliary power"],
              np.array(results), 5., (1e-6, 12.), scale_text="1 W launched")


def main():
    maps.plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
    regular_pages = len(PdfReader(maps.BUILD / "beam-propagation-maps.pdf").pages)
    atlas = maps.Atlas(page_offset=regular_pages)
    radial_designs(atlas)
    relay_page(atlas)
    pointing_pages(atlas)
    coherence_page(atlas)
    assert atlas.cases == 33
    atlas.save("research-propagation-maps.pdf")
    writer = PdfWriter()
    for source in ("beam-propagation-maps.pdf", "research-propagation-maps.pdf"):
        writer.append(maps.BUILD / source)
    destination = maps.OUTPUT / "mid-ir-2d-propagation-maps.pdf"
    with destination.open("wb") as stream:
        writer.write(stream)
    print(destination)


if __name__ == "__main__":
    main()
