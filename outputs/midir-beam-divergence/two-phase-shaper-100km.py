"""Compare the exported phase plates with ordinary Gaussian focusing at 100 km."""
from importlib import import_module
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

sys.dont_write_bytecode = True
model = import_module("two-phase-shaper")
sim = model.sim
OUT = Path(__file__).resolve().parent
TARGET_KM = 100.
GAP = .45
A = model.TX / 2
R = model.RX / 2
K = 2*np.pi/model.WAVELENGTH
BETA = model.BETA
COLORS = ("#176b96", "#b44d20")
LABELS = ("Without masks", "With both masks")


def fields(panels):
    u, w = model.panel_nodes(1., panels)
    first, second = [np.loadtxt(OUT/f"remapper-{name}-phase.dat", usecols=(0,1)).T
                     for name in ("first","second")]
    first[0] /= 1000*model.A
    second[0] /= 1000*model.A
    after_gap = model.fresnel(GAP,0.,1.,u,panels,first)
    shaped = after_gap*np.exp(1j*np.interp(u,*second))
    amplitude = np.vstack((np.exp(-BETA*u*u), shaped))
    launched = 4*BETA*(abs(amplitude)**2 @ (w*u))
    return u, amplitude*(w*u), launched, w


def propagation(km, u, launch, launched, weights):
    z = 1000*km
    scale = K*A/z
    # One fixed ordinary focus at the end of the 100 km link.
    phase = K*A*A/2*(1/z-1/(1000*TARGET_KM))*u**2
    pupil = launch*np.exp(1j*phase)
    t, w = sim.nodes(36)

    def irradiance(s):
        return abs(pupil@sim.j0(np.atleast_1d(s)[:,None]*u).T)**2

    def disk(s):
        return 4*BETA*s*s*(irradiance(s*t)@(w*t))

    # Strong defocus near launch can produce a brighter off-axis ring.
    # Keep D50 and disk power for every plane; measure FWHM only at focus.
    fwhm, d50 = [], []
    limit = max(8., scale*A+8.)
    for i in range(2):
        if disk(limit)[i] < .5*launched[i]:
            raise RuntimeError("The radial grid does not resolve the beam diameters.")
        if km == TARGET_KM:
            grid = np.linspace(0,8,129)
            profile = irradiance(grid)[i]
            peak = profile[0]
            if profile.max() > peak*1.00001:
                raise RuntimeError("Expected a centered peak at 100 km.")
            j = np.flatnonzero(profile <= .5*peak)[0]
            low,high = grid[j-1],grid[j]
            for _ in range(26):
                mid = (low+high)/2
                if irradiance(mid)[i,0] > .5*peak:
                    low = mid
                else:
                    high = mid
            fwhm.append((low+high)/scale)
        else:
            fwhm.append(float("nan"))
        low,high = 0.,limit
        for _ in range(26):
            mid = (low+high)/2
            if disk(mid)[i] < .5*launched[i]:
                low = mid
            else:
                high = mid
        d50.append((low+high)/scale)
    power = disk(scale*R)
    if np.any(power > launched):
        raise RuntimeError("Receiver power exceeds launched power.")
    return np.array([fwhm,d50,power]), irradiance, scale


def draw(distances, results, arrival_radius, arrival_irradiance):
    fig, axes = plt.subplots(1,3,figsize=(13.8,4.8))
    fig.subplots_adjust(left=.077,right=.977,bottom=.197,top=.673,wspace=.39)
    fig.text(.077,.952,"A 100 km link with and without the two phase masks",
             fontsize=22,weight="bold",va="top",color="#182d39")
    fig.text(.078,.845,"4 µm  •  30 cm transmitter and receiver  •  equal incident laser power  •  ordinary focus at 100 km",
             fontsize=10.5,va="top",color="#405967")
    for i,(color,label) in enumerate(zip(COLORS,LABELS)):
        style = "-" if i==0 else "--"
        axes[0].plot(distances,results[:,1,i],style,color=color,lw=2,label=label)
        axes[1].semilogy(distances,1000*results[:,2,i],style,color=color,lw=2)
        axes[2].plot(arrival_radius,arrival_irradiance[i],style,color=color,lw=2)
    axes[0].set(title="Diameter containing half the power", xlabel="Distance (km)",ylabel="D₅₀ (m)",xlim=(1,100))
    axes[1].set(title="Power through a 30 cm receiver", xlabel="Distance (km)",ylabel="mW per incident W",xlim=(1,100))
    axes[2].set(title="Beam cross-section at 100 km", xlabel="Distance from axis (m)",ylabel="Irradiance per incident W (m⁻²)")
    axes[2].axvspan(-R,R,color="#dedfe2",alpha=.75,zorder=0,label="Receiver width")
    axes[2].legend(loc="upper right",frameon=False,fontsize=8)
    for ax in axes:
        ax.grid(alpha=.22)
        ax.spines[["top","right"]].set_visible(False)
        ax.set_axisbelow(True)
    fig.legend(*axes[0].get_legend_handles_labels(),loc="upper left",bbox_to_anchor=(.069,.795),
               ncol=2,frameon=False,fontsize=10)
    fig.text(.078,.044,"Diffraction only. Aperture clipping and spill are included. Additional optical losses are excluded.",
             fontsize=9,color="#405967")
    fig.savefig(OUT/"two-phase-shaper-100km.png",dpi=230)
    plt.close(fig)


def main():
    distances = np.arange(1.,101.)
    inputs = fields(112)
    results = np.array([propagation(km,*inputs)[0] for km in distances])
    finer = fields(144)
    endpoint, irradiance, scale = propagation(TARGET_KM,*finer)
    if not np.allclose(endpoint,results[-1],rtol=5e-5) or not np.allclose(inputs[2],finer[2],rtol=5e-5):
        raise RuntimeError("The 100 km results failed the radial refinement check.")
    u, weighted, _, w = finer
    check400 = model.metrics(u, w, weighted[1]/(w*u))
    if not np.allclose(check400,[.99438,5.7063,.00193684],rtol=1e-4):
        raise RuntimeError("The exported plates did not reproduce the 400 km result.")
    core_reference = model.apertures.gaussian(scale*R,80)
    if not np.isclose(endpoint[2,0],core_reference,rtol=1e-10):
        raise RuntimeError("The no-mask control disagrees with independent disk integration.")
    x = np.linspace(-1.8,1.8,721)
    arrival_irradiance = 2*BETA*scale**2/np.pi*irradiance(scale*x)
    results[-1] = endpoint
    draw(distances,results,x,arrival_irradiance)

    width_gain = 100*(1-endpoint[1,1]/endpoint[1,0])
    power_gain = 100*(endpoint[2,1]/endpoint[2,0]-1)
    loss = 10*np.log10(endpoint[2,1]/endpoint[2,0])
    lines = [
        "# Step 14: Two-plate propagation at 100 km", "",
        "4 µm, aligned scalar Fresnel propagation, 30 cm transmitter and receiver diameters, "
        "and equal Gaussian power before aperture clipping. Both cases have the same quadratic "
        "focus at 100 km, held fixed for every propagation distance.", "",
        "The no-mask case sends the tuned Gaussian directly to the launch pupil. "
        "The shaped case uses the original two phase tables, a 45 cm gap, and the ideal pupil relay. "
        "The model includes clipping and spill, with ideal plates and no additional transmission "
        "losses or atmosphere.", "",
        "| 100 km result | Without masks | With both masks |",
        "| --- | ---: | ---: |",
        f"| Power through launch aperture | {100*finer[2][0]:.3f}% | {100*finer[2][1]:.3f}% |",
        f"| FWHM diameter | {endpoint[0,0]:.4f} m | {endpoint[0,1]:.4f} m |",
        f"| D₅₀ | {endpoint[1,0]:.4f} m | {endpoint[1,1]:.4f} m |",
        f"| Power per incident watt | {1000*endpoint[2,0]:.4f} mW | {1000*endpoint[2,1]:.4f} mW |",
        "",
        f"The plates reduce D₅₀ by **{width_gain:.2f}%** and increase collected power by "
        f"**{power_gain:.2f}%**. The additional loss budget relative to the baseline is **{loss:.2f} dB**.", "",
        "![100 km propagation comparison](two-phase-shaper-100km.png)", "",
        "| Distance (km) | D₅₀ without (m) | D₅₀ with (m) | Power without (mW/W) | Power with (mW/W) |",
        "| ---: | ---: | ---: | ---: | ---: |",
    ]
    for km in (1,5,10,25,50,75,100):
        _,d,p = results[km-1]
        lines.append(f"| {km} | {d[0]:.4f} | {d[1]:.4f} | {1000*p[0]:.4f} | {1000*p[1]:.4f} |")
    lines += ["", "The endpoint passed a radial quadrature refinement check. The script also checks "
              "the Gaussian power against the aperture sweep and recovers the earlier 400 km prediction "
              "from the exported phase tables. Reproduce with `python two-phase-shaper-100km.py` "
              "in the project folder with NumPy, Pillow, and Matplotlib."]
    (OUT/"step-14-two-phase-shaper-100km.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[8:19]),flush=True)


if __name__=="__main__":
    main()
