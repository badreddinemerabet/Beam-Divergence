"""D50/receiver power trade-off for a 4 µm circular pupil at 400 km."""
from importlib import import_module
from pathlib import Path
import numpy as np

sim = import_module("tune-beams")
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

OUT = Path(__file__).resolve().parent
LAMBDA, Z, R = sim.WAVELENGTH, 400_000., sim.CORE
A = sim.APERTURE
J1_ZERO = 3.83170597


def solve(a, n):
    x, w = sim.nodes(n)
    measure = w*x
    root = np.sqrt(measure)
    flat = np.sqrt(2)*root
    scale = 2*np.pi*a/(LAMBDA*Z)
    sr = scale*R

    def operator(s):
        h = s*root[:,None]*sim.j0(s*x[:,None]*x)*root
        return h.T@h

    rx = operator(sr)
    reference = flat@rx@flat
    normalized_rx = rx/reference

    def diameter(profile):
        lo, hi = 0., 2.5
        for _ in range(35):
            mid = (lo+hi)/2
            if profile@operator(mid)@profile < .5:
                lo = mid
            else:
                hi = mid
        return (lo+hi)/scale

    def assess(profile):
        profile = profile/np.linalg.norm(profile)
        return diameter(profile), float(profile@rx@profile)

    def optimum(weight):
        lo, hi = 1.60, 1.85
        for _ in range(35):
            s = (lo+hi)/2
            disk = operator(s)
            _, vectors = np.linalg.eigh(disk+weight*normalized_rx)
            profile = vectors[:,-1]
            if profile@disk@profile < .5:
                lo = s
            else:
                hi = s
        if profile@root < 0:
            profile = -profile
        return assess(profile), profile/root

    # The first three families all use the same quadratic focusing phase.
    g = np.linspace(-.8, .8, 161)
    gaussian = np.array([assess(flat*np.exp(-v*x*x)) for v in g])
    annulus = assess(flat*(x >= .4))
    weights = np.r_[0., np.geomspace(.002, 40, 45), .25, 1.]
    solutions = [optimum(t) for t in weights]
    points = np.array([row[0] for row in solutions])
    result = dict(flat=assess(flat), gaussian=gaussian, g=g, annulus=annulus,
                  points=points, weights=weights, x=x, diameter=diameter, profiles=np.array([row[1] for row in solutions]))
    # Independent Airy D50, and trace bound on aperture-to-aperture transfer.
    if abs(result["flat"][0]-1.0696642953*LAMBDA*Z/(2*a)) > 3e-6:
        raise RuntimeError("The uniform pupil disagrees with the analytic Airy D50.")
    if not np.all(points[:,1] <= (sr/2)**2*(1+1e-12)):
        raise RuntimeError("A design exceeds the aperture transfer bound.")
    if 2*scale*max(result["flat"][0], points[0,0])/2 >= J1_ZERO:
        raise RuntimeError("The positive-kernel argument does not apply.")
    return result


def draw(result, sizes, aperture):
    flat_d, flat_p = result["flat"]
    gauss = result["gaussian"]
    points = result["points"]
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.labelcolor":"#1c303e"})
    fig, (left,right) = plt.subplots(1,2,figsize=(12.2,5.3),facecolor="white")
    fig.subplots_adjust(left=.08,right=.913,bottom=.16,top=.72,wspace=.46)
    fig.text(.08,.935,"Beam shaping and aperture size at 400 km",fontsize=22,fontweight="bold",color="#1c303e")
    fig.text(.08,.862,"4 µm  •  2 cm receiver radius  •  ideal alignment  •  equal launched power",
             fontsize=11,color="#405c6d")
    left.plot(100*gauss[:,1]/flat_p,100*(flat_d-gauss[:,0])/flat_d,
              color="#51809b",ls="--",label="Gaussian / edge-weighted")
    order = np.argsort(points[:,1])
    left.plot(100*points[order,1]/flat_p,100*(flat_d-points[order,0])/flat_d,
              color="#ae512b",lw=2.4,label="Optimized amplitude")
    left.scatter([100],[0],color="#247b64",s=43,label="Focused top-hat",zorder=5,clip_on=False)
    left.set(xlim=(97.5,100.07),ylim=(-.12,.82),xlabel="Received power (% of focused top-hat)",
             ylabel="Reduction in D₅₀ (%)",title="15 cm transmitter")
    left.legend(loc="lower left",fontsize=8,frameon=True,framealpha=.95)
    left.grid(alpha=.25)
    right.plot(sizes*100,aperture[:,0],marker="o",color="#247b64",label="D₅₀")
    r2=right.twinx()
    r2.plot(sizes*100,aperture[:,1]*1e6,marker="s",ls="--",color="#ae512b",label="Received power")
    right.set(xlabel="Transmitter diameter (cm)",ylabel="D₅₀ (m)",title="Ordinary focus at each aperture",
              xticks=sizes*100)
    r2.set_ylabel("Receiver power (µW per watt launched)",color="#ae512b")
    right.tick_params(axis="y",colors="#247b64")
    r2.tick_params(axis="y",colors="#ae512b")
    right.grid(alpha=.25)
    fig.text(.08,.043,"D₅₀ is the diameter containing half the launched power. Amplitude shaping losses are excluded.",
             fontsize=9,color="#405c6d")
    fig.savefig(OUT/"phase-design-tradeoff-400km.png",dpi=230)
    plt.close(fig)


def main():
    result = solve(A, 52)
    refined = solve(A, 80)
    difference = np.max(abs(result["points"]-refined["points"]),axis=0)
    if difference[0] > 1e-8 or difference[1] > 1e-12:
        raise RuntimeError(f"Optimized values did not converge: {difference}")
    flat_d, flat_p = refined["flat"]
    opt_d,opt_p = refined["points"][0]
    trade_d,trade_p = refined["points"][-2]
    g_idx = np.argmin(refined["gaussian"][:,0])
    g_d,g_p = refined["gaussian"][g_idx]
    sizes = np.array([.15,.20,.30,.40,.60])
    x,w = sim.nodes(80)
    flat = np.sqrt(2*w*x)
    aperture = []
    for size in sizes:
        s = np.pi*size*R/(LAMBDA*Z)
        h = s*np.sqrt(w*x)[:,None]*sim.j0(s*x[:,None]*x)*np.sqrt(w*x)
        aperture.append([flat_d*(2*A)/size,np.linalg.norm(h@flat)**2])
    aperture = np.array(aperture)
    draw(refined,sizes,aperture)
    lines = [
        "# Step 11: Beam design at 400 km", "",
        "4 µm, aligned scalar Fresnel propagation, 2 cm receiver radius, and equal launched power. "
        "The launch phase includes the quadratic phase for 400 km. This is a diffraction study.", "",
        "| Design at 15 cm | D₅₀ (m) | Received µW per W launched | Change in D₅₀ |",
        "| --- | ---: | ---: | ---: |",
    ]
    for name,d,p in [("Focused top-hat",flat_d,flat_p),(f"Best sampled Gaussian, g={refined['g'][g_idx]:.2f}",g_d,g_p),
                     ("Focused annulus, inner radius 0.4a",*refined["annulus"]),
                     ("Minimum D₅₀ amplitude",opt_d,opt_p),("Power-weighted amplitude",trade_d,trade_p)]:
        lines.append(f"| {name} | {d:.5f} | {p*1e6:.5f} | {100*(d/flat_d-1):+.3f}% |")
    lines += ["",
        "The Gaussian amplitude is exp[−g(r/a)²], where a is the pupil radius. "
        "The optimized amplitude comes from the leading eigenvector of the radial Fresnel disk operator. "
        "The power-weighted design adds 0.25 times the receiver operator divided by the focused top-hat receiver power. "
        "Its pupil amplitude at r/a = 0, 0.25, 0.5, 0.75, 1, relative to the center, is "
        + ", ".join(f"{v:.4f}" for v in np.interp(np.linspace(0,1,5), refined["x"],
                          refined["profiles"][-2]/refined["profiles"][-2,0])) + ".", "",
        "For a centered observation disk the pupil-plane power kernel is proportional to J₁(t)/t, "
        "with t bounded by twice the observation disk's normalized radius. The kernel is positive "
        "throughout the pupil at the reference D₅₀ and at the 2 cm receiver. Therefore, for a fixed launch "
        "amplitude, matching the quadratic phase maximizes the disk power at both radii. "
        "With uniform illumination, a further phase-only correction cannot decrease D₅₀ or increase receiver power. "
        "The positive kernel also makes the top mode real, positive, and rotationally symmetric, "
        "so radial quadrature suffices for the unconstrained D₅₀ benchmark.", "",
        "Changing amplitude can reduce D₅₀ at the cost of receiver power. The table compares equal power "
        "after shaping. An absorbing mask would incur additional loss from the original source.", "",
        "| Transmitter diameter (cm) | Focused top-hat D₅₀ (m) | Received µW per W launched |",
        "| ---: | ---: | ---: |"]
    for size,(d,p) in zip(sizes,aperture):
        lines.append(f"| {size*100:.0f} | {d:.4f} | {p*1e6:.4f} |")
    # A Gaussian exp(-g u²) is normalized to the entire input beam, including
    # power later clipped by the transmitter. Evaluate the physical receiver.
    g_feed = np.linspace(.3, 3, 2701)
    g_feed = np.r_[g_feed, (A/np.array([.075, .08, .09, .05]))**2]
    taper = np.exp(-g_feed[:, None]*x*x)
    normalized = taper*np.sqrt(w*x)
    normalized /= np.linalg.norm(normalized,axis=1)[:,None]
    s_rx = np.pi*(2*A)*R/(LAMBDA*Z)
    h_rx = s_rx*np.sqrt(w*x)[:,None]*sim.j0(s_rx*x[:,None]*x)*np.sqrt(w*x)
    upstream = np.sum((normalized@h_rx.T)**2, axis=1)*(-np.expm1(-2*g_feed))
    best = np.argmax(upstream)
    feed_radius = 100*A/np.sqrt(g_feed[best])
    ideal_gain = 10*np.log10(flat_p/upstream[best])
    d_before = refined["diameter"](normalized[-1])
    d_after = refined["diameter"](normalized[best])
    lines += ["", "## A first design to try with the Gaussian source", "",
              f"Use a beam expander with the 15 cm clear aperture and ordinary 400 km focus. "
              f"With the ideal 5 cm Gaussian radius at the pupil as a reference, the optimized Gaussian "
              f"radius at the transmitter pupil is **{feed_radius:.2f} cm** (1/e² intensity). "
              f"The simulated receiver gets **{upstream[best]*1e6:.3f} µW per watt before clipping**, "
              f"up from {upstream[-1]*1e6:.3f} µW for the 5 cm radius, a "
              f"{100*(upstream[best]/upstream[-1]-1):.1f}% gain before additional optical losses. "
              f"D₅₀ decreases from **{d_before:.3f} m to {d_after:.3f} m**. Both Gaussian runs use "
              "the same aperture, ordinary focusing, and equal source power before clipping.",
              "",
              f"A lossless Gaussian-to-uniform pupil remapper could add at most about {ideal_gain:.2f} dB "
              "over this tuned Gaussian for receiver power. It must transmit about "
              f"{100*upstream[best]/flat_p:.1f}% of source power to break even in the ideal model. "
              "This study assumes a clean Gaussian and equal power at the stated reference plane. "
              "The expander setting should be checked against the measured source field. "
              "For a much larger reduction in diameter, use the aperture sweep above. "
              "All results assume an unobstructed, perfectly aligned path and exclude atmospheric losses.",
              "",
              "Gaussian-to-uniform field mapping has been demonstrated with two aspheric surfaces. "
              "[Hoffnagle and Jefferson](https://pubmed.ncbi.nlm.nih.gov/18354545/)."]
    lines += ["", "| Gaussian pupil radius (cm) | D₅₀ (m) | Receiver µW per W before clipping |",
              "| ---: | ---: | ---: |"]
    for index in (-1, best, -4, -3, -2):
        radius = 100*A/np.sqrt(g_feed[index])
        diameter = refined["diameter"](normalized[index])
        lines.append(f"| {radius:.2f} | {diameter:.3f} | {upstream[index]*1e6:.3f} |")
    lines += ["", "For a diffraction-only bench test at 4 µm, scaling all transverse dimensions by "
              "0.005 and the range by its square maps 400 km to 10 m. The corresponding pupils are "
              "0.75 mm at the transmitter and 0.20 mm at the receiver, both diameters. The 5.00 cm "
              "and 6.69 cm Gaussian radii map to 0.250 mm and about 0.335 mm. Record incident power "
              "before clipping, camera encircled power, and power in the receiver disk.", ""]
    lines += ["","The results reproduced the analytic Airy D₅₀ and stayed below the receiver power bound. "
              f"The 52- and 80-node quadratures agreed within 1e-8 m in D₅₀ and 1e-12 in received fraction on the optimization curve. "
              "Run `python phase-design-400km.py` alongside the existing simulator with NumPy, Pillow and Matplotlib.", "",
              "Prior art: [Dhara et al., optimum transmission between circular apertures](https://doi.org/10.1364/JOSAA.604132)."]
    (OUT/"step-11-beam-design-400km.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines),flush=True)


if __name__ == "__main__":
    main()
