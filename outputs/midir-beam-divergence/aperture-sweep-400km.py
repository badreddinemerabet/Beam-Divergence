"""Size circular transmit and receive apertures for aligned 400 km propagation."""
from importlib import import_module
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LogNorm

sys.dont_write_bytecode = True
model = import_module("phase-design-400km")
sim = model.sim
OUT = Path(__file__).resolve().parent
LZ = sim.WAVELENGTH * 400_000
AIRY_D50 = 1.0696642953
BETA = 1.256431208626
TX = np.array([.15, .20, .30, .40, .50, .60, .80, 1., 1.5, 2.])
RX = np.array([.04, .10, .20, .30, .40, .50, .60, .80, 1., 1.5, 2.])
PAIRS = [(.15,.04),(.15,.30),(.30,.04),(.30,.30),(.30,.50),(.50,.30),(.50,.50),(.60,.40),(1.,1.),(1.5,1.5)]


def airy(c):
    """Exact centered disk fraction for a focused, uniform circular pupil."""
    theta, weight = sim.nodes(100)
    theta = np.pi*theta
    c = np.asarray(c)
    angle = c[...,None]*np.sin(theta)
    fraction = 1-(np.cos(angle)@weight)**2-(np.cos(theta-angle)@weight)**2
    return fraction


def gaussian(c, n):
    """Disk fraction for a focused Gaussian, normalized before clipping."""
    u, w = sim.nodes(n)
    amplitude = w*u*np.exp(-BETA*u*u)
    c = np.asarray(c)
    field = sim.j0(c[...,None,None]*u[:,None]*u)@amplitude
    # The full incident pupil norm is integral u exp(-2*BETA*u**2) du = 1/(4*BETA).
    return 4*BETA*c*c*np.sum(w*u*field**2,axis=-1)


def c_for(target, collected=airy):
    lo,hi = 0., 4.
    for _ in range(40):
        mid=(lo+hi)/2
        if collected(mid)<target:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2


def pair(tx, rx):
    c = np.pi*tx*rx/(2*LZ)
    return AIRY_D50*LZ/tx, float(airy(c)), float(gaussian(c,80))


def figure():
    tx = np.geomspace(.15,2,130)
    rx = np.geomspace(.04,2,150)
    grid = airy(np.pi*rx[:,None]*tx/(2*LZ))*100
    fig, (ax,b) = plt.subplots(1,2,figsize=(12,5.7), gridspec_kw={"width_ratios":[1.25,1]})
    fig.subplots_adjust(left=.09,right=.965,bottom=.155,top=.74,wspace=.38)
    fig.text(.09,.947,"Sizing both apertures for a 400 km link",fontsize=24,weight="bold",va="top",color="#172b38")
    fig.text(.09,.853,"4 µm  •  aligned free space  •  filled circular transmitter with ordinary focusing",
             fontsize=11.5,color="#455e6f")
    levels = [.01,.1,1,10,50]
    colors = ax.pcolormesh(tx*100,rx*100,grid,norm=LogNorm(vmin=.0008,vmax=90),cmap="viridis",shading="auto")
    lines = ax.contour(tx*100,rx*100,grid,levels=levels,colors="white",linewidths=.9)
    ax.clabel(lines,fmt=lambda v:f"{v:g}%",fontsize=8)
    for i,(dt,dr) in enumerate([(.15,.04),(.30,.30),(.50,.50)]):
        ax.plot(dt*100,dr*100,"o",color="#ffb665",mec="white",ms=6,clip_on=False)
        ax.annotate(f"{dt*100:.0f}/{dr*100:.0f} cm",(dt*100,dr*100),xytext=(6,(-13 if i==1 else 7)),
                    textcoords="offset points",color="white",fontsize=8,weight="bold")
    ax.set(xscale="log",yscale="log",xlim=(15,200),ylim=(4,200),xlabel="Transmitter diameter (cm)",
           ylabel="Receiver diameter (cm)",title="Fraction of launched power collected")
    ax.set_xticks([15,30,50,100,200],labels=["15","30","50","100","200"])
    ax.set_yticks([4,10,30,50,100,200],labels=["4","10","30","50","100","200"])
    ax.tick_params(which="minor", labelbottom=False, labelleft=False)
    fig.colorbar(colors,ax=ax,label="Collected power (%)",fraction=.055,pad=.04,ticks=[.001,.01,.1,1,10,50])
    b.plot(tx*100,AIRY_D50*LZ/tx,color="#206e9a",lw=2.5)
    for d in [.15,.30,.50,1.,2.]:
        v=AIRY_D50*LZ/d
        b.scatter(100*d,v,color="#206e9a",s=26,zorder=3)
        b.annotate(f"{v:.2f} m",(100*d,v),xytext=(6,5),textcoords="offset points",fontsize=8.5)
    b.set(xlim=(12,221),ylim=(0,12.5),xlabel="Transmitter diameter (cm)",
          ylabel="Diameter containing 50% of power (m)",title="Arriving beam diameter")
    b.grid(alpha=.24)
    b.spines[["top","right"]].set_visible(False)
    fig.text(.09,.048,"Receiver size changes collected power. Transmitter size changes both collected power and beam diameter.",
             fontsize=9.5,color="#455e6f")
    fig.savefig(OUT/"aperture-sweep-400km.png",dpi=230)
    plt.close(fig)


def main():
    c = np.pi*TX[:,None]*RX/(2*LZ)
    uniform = airy(c)
    gauss = gaussian(c,100)
    if not np.allclose(gaussian(c,60),gauss,rtol=5e-10,atol=2e-11):
        raise RuntimeError("Gaussian quadrature failed to converge.")
    if np.any(gauss > -np.expm1(-2*BETA)) or abs(gauss[0,0]*1e6-7.06557)>1e-5:
        raise RuntimeError("Gaussian source-power normalization failed.")
    if abs(uniform[0,0]-8.67441937e-6)>1e-13 or np.any(uniform > c*c/4+1e-14):
        raise RuntimeError("Prior 15/4 cm result or diffraction bound failed.")
    if abs(airy(np.pi*AIRY_D50/2)-.5)>1e-9:
        raise RuntimeError("The half-power diameter failed validation.")
    gaussian_d50_factor = 2*c_for(-.5*np.expm1(-2*BETA), lambda s: gaussian(s,80))/np.pi
    if abs(gaussian_d50_factor*LZ/.30-5.904) > .003:
        raise RuntimeError("Gaussian half-power diameter disagrees with independent calculation.")
    print("Illustrative pairs:", [(t,r,pair(t,r)) for t,r in PAIRS])
    figure()
    lines = [
        "# Step 12: Transmitter and receiver aperture sweep",
        "",
        "Wavelength 4 µm, range 400 km, centered circular apertures, ordinary quadratic focus, "
        "and diffraction only. Both sizes below are diameters. The Gaussian uses "
        "a 1/e² intensity radius of 0.4461 times the transmitter diameter, a practical starting fill "
        "near the small-receiver power optimum. Gaussian power includes clipping and is referenced "
        "to the entire incident Gaussian. The uniform-pupil columns use power already launched. "
        "The same nominal upstream power is available to both if the uniform feed is lossless.",
        "",
        "![Aperture sizing at 400 km](aperture-sweep-400km.png)",
        "",
              "| Tx diameter (cm) | Rx diameter (cm) | Uniform D₅₀ (m) | Uniform received (% launched) | Gaussian D₅₀ (m) | Gaussian received (% incident, clipping included) |",
              "| ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for tx,rx in PAIRS:
        d,p,g = pair(tx,rx)
        lines.append(f"| {100*tx:.0f} | {100*rx:.0f} | {d:.3f} | {100*p:.6g} | "
                     f"{gaussian_d50_factor*LZ/tx:.3f} | {100*g:.6g} |")
    lines += ["", "For example, a 30 cm transmitter and 30 cm receiver give a D₅₀ of 5.705 m "
              "for uniform illumination. At 30 cm transmit diameter the Gaussian starting radius "
              "is about 13.38 cm. A 50 cm transmitter and 50 cm receiver give a uniform-pupil "
              "D₅₀ of 3.423 m and a Gaussian starting radius of about 22.30 cm. The Gaussian D₅₀ "
              "values are about 5.90 m and 3.54 m for the two pairs. "
              "Swapping 30/50 cm to 50/30 cm preserves centered collection at the same fill ratio "
              "and narrows the beam because the transmitting pupil is larger.", "",
              "| Desired uniform-pupil capture | Equal transmitter and receiver diameters (cm) |",
              "| ---: | ---: |"]
    for target in (.001,.01,.10,.50):
        size = np.sqrt(2*LZ*c_for(target)/np.pi)
        lines.append(f"| {100*target:g}% | {100*size:.2f} |")
    lines += ["", "## Full sweep, uniform-pupil capture as percent of launched power", "",
              "| Tx diameter (cm) / Rx diameter (cm) | "+" | ".join(f"{r*100:.0f}" for r in RX)+" |",
              "| ---: |"+" ---: |"*len(RX)]
    for tx,row in zip(TX,uniform):
        lines.append(f"| {100*tx:.0f} | "+" | ".join(f"{v*100:.5g}" for v in row)+" |")
    lines += ["", "## Model and validation", "",
              "The uniform-pupil calculation uses the full Airy encircled power "
              "1 − J₀(c)² − J₁(c)², where c = π Dₜ Dᵣ / (2λz). The Gaussian uses a radial Fresnel "
              "integral and finite receiver disk. The original 15 cm / 4 cm result and analytic half-power "
              "diameter were reproduced. Gaussian quadrature was refined from 60 to 100 nodes "
              "and checked against the independent 15/4 cm Gaussian result and transmitted-power limit.", "",
              "## First bench build", "",
              "Start with the 30/30 cm equivalent. At 4 µm, scaling transverse dimensions by 0.005 "
              "and distance by its square maps the 400 km geometry to a 10 m bench.", "",
              "| Equivalent Tx/Rx | Bench Tx and Rx stop diameters | Gaussian radius at Tx | Predicted bench Gaussian D₅₀ | Received per mW incident |",
              "| --- | ---: | ---: | ---: | ---: |",
              "| 30/30 cm | 1.50 mm each | 0.669 mm | 29.5 mm | 1.59 µW |",
              "| 50/50 cm | 2.50 mm each | 1.115 mm | 17.7 mm | 12.19 µW |", "",
              "1. Measure the pupil intensity and adjust the expander to the target 1/e² radius. Set the launch curvature "
              "for 10 m or measure the actual wavefront and use it in the Fresnel calculation.",
              "2. Measure power before the transmitter stop and just after it. At 10 m, center the receiver stop "
              "on the beam and record dark-subtracted power through it with a calibrated detector. "
              "Account for any collection optics between the stop and detector.",
              "3. Sweep a larger iris at the same plane or integrate calibrated beam profiles to find D₅₀. "
              "Use an independent total-power reference so the camera crop does not set the denominator.",
              "4. Repeat the 30/30 cm measurement before switching to 50/50 cm. Report both receiver power per "
              "incident watt and per launched watt.", "",
              "These are scaled bench parameters. Atmospheric extinction, turbulence, pointing, "
              "hardware losses, and field link feasibility are outside the simulation.", "",
              "Run `python aperture-sweep-400km.py` with the other project scripts and NumPy, Pillow and Matplotlib."]
    (OUT/"step-12-aperture-sweep-400km.md").write_text("\n".join(lines)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
