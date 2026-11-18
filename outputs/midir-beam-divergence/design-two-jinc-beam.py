"""Design a 4 µm radial launch field from the back-projections of two disks."""
from importlib import import_module
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Circle
import numpy as np
from numpy.polynomial import polynomial as poly


sys.dont_write_bytecode = True
model = import_module("rank-optical-elements-100km")
sim = model.sim
OUT = Path(__file__).resolve().parent
D90_LIMIT = 1.221
CORE = model.SCALE * model.RX / 2
OUTER = model.SCALE * D90_LIMIT / 2


def jinc(x):
    """Return 2 J1(x) / x, including the limit at zero."""
    x = np.asarray(x)
    term = np.ones_like(x, dtype=float)
    value = term.copy()
    for n in range(1, 30):
        term *= -(x**2 / 4) / (n * (n + 1))
        value += term
    return value


def basis(u):
    inner = jinc(CORE * u)
    return np.column_stack((inner, jinc(OUTER * u) - inner))


def hankel(s, u, w, fields):
    w_u = w * u
    weighted = w_u * fields if fields.ndim == 1 else w_u[:, None] * fields
    return sim.j0(np.outer(s, u)) @ weighted


def disk_matrix(s, u, w, fields):
    z, wz = sim.nodes(96)
    amplitudes = hankel(s * z, u, w, fields)
    return s**2 * ((amplitudes.T * (z * wz)) @ amplitudes)


def coefficients(matrix):
    return np.array([matrix[0, 0], 2 * matrix[0, 1], matrix[1, 1]])


def real_unit_roots(polynomial):
    return [float(root.real) for root in poly.polyroots(poly.polytrim(polynomial, tol=1e-13))
            if abs(root.imag) < 1e-8 and 0 <= root.real <= 1]


def design(u, w):
    fields = basis(u)
    power = (fields.T * (u * w)) @ fields
    receiver = disk_matrix(CORE, u, w, fields)
    outer = disk_matrix(OUTER, u, w, fields)
    bound = coefficients(outer - .9 * power)
    numerator, denominator = coefficients(receiver), coefficients(power)
    slope = poly.polysub(poly.polymul(poly.polyder(numerator), denominator),
                         poly.polymul(numerator, poly.polyder(denominator)))
    choices = [0., 1., *real_unit_roots(bound), *real_unit_roots(slope)]
    feasible = [t for t in choices if poly.polyval(t, bound) >= -1e-12]
    t = max(feasible, key=lambda t: poly.polyval(t, numerator) / poly.polyval(t, denominator))
    return t, bound


def metrics(u, w, field):
    d90, receive, transmitted = model.metrics(u, w, field)
    return d90, receive / transmitted, transmitted


def gaussian_at_limit(u, w):
    # Find the flattest matched-focus Gaussian that satisfies the same diameter limit.
    low, high = 0., model.APODIZER_TAPER
    for _ in range(37):
        beta = (low + high) / 2
        field = np.exp(-beta * u**2)
        pupil = u * w * field
        launched = 2 * ((u * w) @ field**2)
        if model.disk_power(OUTER, u, pupil) / launched < .90:
            low = beta
        else:
            high = beta
    return high


def figure(u, w, t, beta, d90):
    fig = plt.figure(figsize=(13.2, 4.8), facecolor="white")
    grid = fig.add_gridspec(1, 4, width_ratios=(1., 1., 1., .052), left=.068, right=.934,
                           top=.72, bottom=.168, wspace=.39)
    ink = "#1c3543"
    fig.text(.068, .94, "A structured beam derived from two receiver-plane circles",
             fontsize=21, weight="bold", color=ink)
    fig.text(.068, .855, "4 µm  ·  100 km  ·  65 cm transmitter  ·  30 cm receiver  ·  equal launched power",
             fontsize=10.5, color="#47616f")
    left, right, middle = [fig.add_subplot(grid[0, i]) for i in range(3)]
    pupil_r = np.linspace(0., 1., 401)
    distance = np.linspace(0., 2.55, 2801)
    s = model.SCALE * distance / 2
    for label, color, style, field, line in (
        ("Uniform", "#697e8d", ":", np.ones_like(u), np.ones_like(pupil_r)),
        ("Gaussian at same D₉₀", "#bb5828", "--", np.exp(-beta * u**2), np.exp(-beta * pupil_r**2)),
        ("Two-jinc profile", "#08777b", "-", basis(u) @ [1., t], basis(pupil_r) @ [1., t]),
    ):
        left.plot(pupil_r, line**2 / line[0]**2, style, lw=2., color=color, label=label)
        amplitude = hankel(s, u, w, field)
        norm = (u * w) @ field**2
        density = s * amplitude**2 / norm
        energy = np.r_[0., np.cumsum(.5 * np.diff(s) * (density[1:] + density[:-1]))]
        right.plot(distance, 100 * energy, style, lw=2, color=color)
    left.set(title="Intensity across the launch pupil", xlabel="Radius / aperture radius", ylabel="Intensity / center intensity",
             xlim=(0, 1), ylim=(0, 1.05))
    left.legend(frameon=False, fontsize=8, loc="lower left")
    right.axhline(90, color="#77828b", lw=1., ls=":")
    right.axvline(d90, color="#08777b", lw=1., ls=":")
    right.set(title="Power enclosed at arrival", xlabel="Centered circle diameter (m)", ylabel="Launched power (%)",
              xlim=(0, 2.55), ylim=(0, 100))
    for ax in (left, right):
        ax.grid(alpha=.20)
        ax.spines[["top", "right"]].set_visible(False)

    xy = np.linspace(-1.2, 1.2, 501)
    radius = np.linspace(0., np.sqrt(2) * 1.2, 1601)
    b = basis(u) @ [1., t]
    amplitude = hankel(model.SCALE * radius, u, w, b)
    irradiance = model.SCALE**2 * amplitude**2 / (2 * np.pi * ((u * w) @ b**2))
    image = middle.imshow(np.interp(np.hypot(xy[:, None], xy[None, :]), radius, irradiance),
                          origin="lower", extent=(-1.2, 1.2, -1.2, 1.2), cmap="magma", norm=LogNorm(.001, 3))
    middle.add_patch(Circle((0, 0), model.RX / 2, color="#97faff", fill=False, ls="--", lw=1.2))
    middle.add_patch(Circle((0, 0), d90 / 2, color="white", fill=False, ls=":", lw=1.2))
    middle.set(title="Two-jinc arrival irradiance", xlabel="Horizontal position (m)", ylabel="Vertical position (m)",
               xticks=(-1, 0, 1), yticks=(-1, 0, 1))
    fig.colorbar(image, cax=fig.add_subplot(grid[0, 3]), ticks=(.001, .01, .1, 1), label="W/m² for 1 W launched")
    fig.text(.068, .034, "The cyan circle marks the receiver. The white circle encloses 90% of launched power.",
             color="#47616f", fontsize=9)
    fig.savefig(OUT / "two-jinc-beam-benchmark.png", dpi=210)
    plt.close(fig)


def main():
    u, w = sim.nodes(112)
    t, constraint = design(u, w)
    other_u, other_w = sim.nodes(72)
    np.testing.assert_allclose(t, design(other_u, other_w)[0], atol=2e-9)
    beta = gaussian_at_limit(u, w)
    fields = (
        ("Uniform, focused", np.ones_like(u)),
        ("Earlier focused Gaussian", np.exp(-model.APODIZER_TAPER * u**2)),
        ("Gaussian at same D90", np.exp(-beta * u**2)),
        ("Two-jinc beam", basis(u) @ [1., t]),
    )
    print(f"Receiver and outer normalized radii: {CORE:.10f}, {OUTER:.10f}")
    print(f"t={t:.10f}; beta={beta:.10f}; outer constraint coefficients {constraint}")
    for label, field in fields:
        d90, receive, throughput = metrics(u, w, field)
        print(f"{label}: D90={d90:.8f} m, eta_R={receive:.7f} mW/W launched, "
              f"throughput from uniform amplitude mask={throughput:.8f}; mask receiver={receive*throughput:.7f} mW/W incident")
    d90 = metrics(u, w, fields[-1][1])[0]
    np.testing.assert_allclose(d90, D90_LIMIT, atol=2e-8)
    np.testing.assert_allclose(metrics(u, w, fields[0][1])[0], 2.33930828, atol=2e-8)
    print(f"Two-jinc rim amplitude: {basis(np.array([1.]))[0] @ [1., t]:.10f}")
    figure(u, w, t, beta, d90)


if __name__ == "__main__":
    main()
