"""Design a Gaussian pupil remapper using two phase plates and scalar Fresnel propagation."""
from importlib import import_module
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

sys.dont_write_bytecode = True
apertures = import_module("aperture-sweep-400km")
sim = apertures.sim
OUT = Path(__file__).resolve().parent
WAVELENGTH = sim.WAVELENGTH
A = .015                    # Internal exit radius (m)
CLEAR = 1.55               # First plate clear radius, in units of A
TX, RX = .30, .30          # Field aperture diameters (m)
Z = 400_000.
BETA = apertures.BETA      # Gaussian intensity radius = A/sqrt(BETA)


def panel_nodes(end, panels, order=16):
    u, w = sim.nodes(order)
    return ((np.arange(panels)[:,None]+u)*end/panels).ravel(), np.tile(w*end/panels,panels)


def first_plate(u, gap, taper, margin):
    """Map cumulative input power to a target disk slightly beyond the exit stop."""
    grid = np.linspace(0,CLEAR,32769)
    cdf = -np.expm1(-2*BETA*grid**2)/-np.expm1(-2*BETA*CLEAR**2)
    if taper:
        mapped = np.sqrt(-np.log1p(cdf*np.expm1(-2*taper))/(2*taper))
    else:
        mapped = np.sqrt(cdf)
    slope = 2*np.pi*A*A/(WAVELENGTH*gap)*(margin*mapped-grid)
    phase = np.r_[0.,np.cumsum((slope[1:]+slope[:-1])*np.diff(grid)/2)]
    return np.interp(u,grid,phase)


def fresnel(gap, taper, margin, radius, panels, plate=None):
    u,w = panel_nodes(CLEAR,panels)
    q = np.pi*A*A/(WAVELENGTH*gap)
    phase = first_plate(u,gap,taper,margin) if plate is None else np.interp(u,*plate)
    input_field = np.exp(-BETA*u**2+1j*(q*u**2+phase))
    kernel = sim.j0(2*q*radius[:,None]*u)
    return -2j*q*np.exp(1j*q*radius**2)*(kernel@(w*u*input_field))


def metrics(v,w,amplitude):
    """Exit power, D50 of launched beam, and receiver power per incident watt."""
    weighted = w*v*amplitude
    launch = 4*BETA*np.sum(w*v*abs(amplitude)**2)
    c = np.pi*TX*RX/(2*WAVELENGTH*Z)
    t,g = sim.nodes(28)
    def disk(s):
        field = sim.j0(s*t[:,None]*v)@weighted
        return 4*BETA*s*s*np.dot(g*t,abs(field)**2)
    lo,hi = 0.,4.
    for _ in range(26):
        mid = (lo+hi)/2
        if disk(mid) < .5*launch:
            lo = mid
        else:
            hi = mid
    return launch, (lo+hi)*WAVELENGTH*Z/(np.pi*TX), disk(c)


def main():
    v,w = panel_nodes(1.,64)
    ref = metrics(v,w,np.exp(-BETA*v*v))
    if abs(ref[2]-apertures.gaussian(np.pi*TX*RX/(2*WAVELENGTH*Z),80)) > 1e-12:
        raise RuntimeError("Reference differs from the prior aperture sweep.")
    trials = []
    for gap in (.45,.65,.85,1.05):
        for taper in (0.,.15,.30,.45,.60):
            for margin in (1.,1.015,1.030,1.045):
                field = fresnel(gap,taper,margin,v,64)
                result = metrics(v,w,abs(field))
                trials.append((gap,taper,margin,*result))
    print("Best trials by received power:",sorted(trials,key=lambda t:t[-1],reverse=True)[:8],flush=True)
    feasible = [row for row in trials if row[4] <= .97*ref[1] and row[-1] > ref[-1]]
    if not feasible:
        raise RuntimeError("No profile satisfies the two improvement targets.")
    gap,taper,margin,launch,d50,power = max(feasible,key=lambda row:row[-1])
    vf,wf = panel_nodes(1.,112)
    field = fresnel(gap,taper,margin,vf,112)
    check = metrics(vf,wf,abs(field))
    if not np.allclose((launch,d50,power),check,rtol=6e-5):
        raise RuntimeError(f"Final candidate did not converge: {(launch,d50,power)}, {check}")
    launch,d50,power = check
    capture = -np.expm1(-2*BETA*CLEAR**2)
    if not launch <= capture or not d50 < ref[1] or not power > ref[2]:
        raise RuntimeError("Final candidate failed the power or width checks.")
    radius = np.linspace(0,1,2001)
    first_u = np.linspace(0,CLEAR,2001)
    first = first_plate(first_u,gap,taper,margin)
    output_field = fresnel(gap,taper,margin,radius,112,(first_u,first))
    second = -np.unwrap(np.angle(output_field))
    second -= second[0]
    # Validate the two sampled profiles jointly, including residual phase
    # between the tabulated samples. Round to the exported precision.
    first_table = np.round(np.c_[1000*A*first_u,first],9)
    second_table = np.round(np.c_[1000*A*radius,second],9)
    field = fresnel(gap,taper,margin,vf,112,(first_table[:,0]/(1000*A),first_table[:,1]))
    corrected = field*np.exp(1j*np.interp(vf,second_table[:,0]/(1000*A),second_table[:,1]))
    table_result = metrics(vf,wf,corrected)
    if not np.allclose(check,table_result,rtol=5e-5):
        raise RuntimeError(f"Phase tables do not reproduce the modeled result: {check}, {table_result}")
    launch,d50,power = table_result
    # Tabulate unwrapped phase and equivalent optical path difference (OPD).
    for name,r,phase in [("first",first_u,first),("second",radius,second)]:
        np.savetxt(OUT/f"remapper-{name}-phase.dat",
                   np.c_[1000*A*r,phase,1e6*WAVELENGTH*phase/(2*np.pi)],
                   header="radius_mm   unwrapped_phase_rad   equivalent_OPD_um",
                   fmt="%.9f")
    fig,axes = plt.subplots(1,3,figsize=(12.1,4.65))
    fig.subplots_adjust(left=.072,right=.98,bottom=.19,top=.70,wspace=.39)
    fig.text(.072,.94,"Two phase plates reshape the Gaussian pupil",fontsize=21,weight="bold",va="top")
    fig.text(.073,.84,"4 µm  •  30 cm transmit and receive apertures  •  modeled at 400 km",fontsize=11,va="top")
    ax=axes[0]
    ax.plot(radius,np.exp(-2*BETA*radius**2),label="Tuned Gaussian",color="#176a93")
    ax.plot(radius,abs(output_field)**2,label="Two-plate shaper",color="#ad4d28")
    ax.set(xlabel="Normalized exit radius",ylabel="Intensity / incident peak",title="Exit pupil")
    ax.legend(fontsize=8)
    for ax,vals,title,ylabel in zip(axes[1:],[(ref[1],d50),(1000*ref[2],1000*power)],
                                   ["Half-power beam diameter","Received power"],["D₅₀ (m)","mW per incident W"]):
        ax.bar(["Gaussian","Two plates"],vals,color=["#176a93","#ad4d28"],width=.56)
        ax.set(ylim=(0,max(vals)*1.22),title=title,ylabel=ylabel)
        for i,x in enumerate(vals):
            ax.text(i,x+.024*max(vals),f"{x:.3f}",ha="center")
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.22)
        ax.set_axisbelow(True)
    fig.text(.073,.045,"Equal incident Gaussian power. Modeled clipping is included. Plate and relay losses are excluded.",
             fontsize=9,color="#455e6f")
    fig.savefig(OUT/"two-phase-shaper-400km.png",dpi=220)
    plt.close(fig)
    margin_percent=100*(1-ref[2]/power)
    lines=[
        "# Step 13: Two-plate phase shaper at 400 km","",
        "The first plate uses a radial power-conserving ray map to move light outward. "
        "A Fresnel calculation gives the field at the second plate, whose phase cancels the computed "
        "wavefront error across the exit pupil. An ideal 10× pupil relay images this pupil onto the "
        "30 cm transmitter. Ordinary quadratic focusing is included in the 400 km propagation model.","",
        "The reference uses the same incident Gaussian, the same transmitter and receiver apertures, "
        "and ordinary focusing. Both cases use power measured upstream of any stops. The model accounts "
        "for entrance truncation and exit spill, and assumes ideal continuous thin phase plates and an ideal relay.","",
        "| Design | Launch fraction (%) | D₅₀ at 400 km (m) | Received per incident watt (mW) |",
        "| --- | ---: | ---: | ---: |",
        f"| Tuned Gaussian | {100*ref[0]:.3f} | {ref[1]:.4f} | {1000*ref[2]:.5f} |",
        f"| Two phase plates | {100*launch:.3f} | {d50:.4f} | {1000*power:.5f} |","",
        f"The candidate reduces D₅₀ by **{100*(1-d50/ref[1]):.2f}%** and raises receiver power by "
        f"**{100*(power/ref[2]-1):.2f}%** before extra optical losses. Its additional loss budget "
        f"relative to the baseline is **{margin_percent:.2f}%** or **{10*np.log10(power/ref[2]):.2f} dB**.","",
        "![Two-plate shaper](two-phase-shaper-400km.png)","",
        f"The incident Gaussian radius is {1000*A/np.sqrt(BETA):.3f} mm (1/e² intensity). "
        f"The first plate clear radius is {1000*A*CLEAR:.2f} mm and the second stop radius is {1000*A:.2f} mm. "
        f"The plate separation is {gap:.2f} m. The ray-map target field is proportional to exp[−{taper:.2f}u²] "
        f"with u measured in units of the mapped radius, {margin:.3f} times the exit stop radius. "
        "The exit field used to compute performance comes from wave propagation between the plates. "
        "The included radial tables give continuous phase and optical path difference. They are design prescriptions, "
        "with material, coatings, surface conversion, tolerances, and hardware validation still to be specified.","",
        f"The sweep used {len(trials)} combinations of plate separation, target taper and edge margin. "
        "Final selection maximized received power among trials with at least 3% narrower D₅₀ and improved reception. "
        "The final result was verified on finer quadratures, with the exported phase profiles interpolated "
        "between samples, and against the original Gaussian aperture sweep. "
        "Atmospheric loss, pointing, and turbulence are excluded.","",
        "Two-surface Gaussian pupil remapping is established optics. "
        "[Hoffnagle and Jefferson](https://doi.org/10.1364/AO.39.005488).","",
        "Run `python two-phase-shaper.py` alongside the other project scripts with NumPy, Pillow and Matplotlib.",
    ]
    (OUT/"step-13-two-phase-shaper.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[6:13]),flush=True)


if __name__=="__main__":
    main()

