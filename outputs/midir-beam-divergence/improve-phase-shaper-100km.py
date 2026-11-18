"""Retune the 4 µm two-plate shaper for power concentration at 100 km."""
from importlib import import_module
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

sys.dont_write_bytecode = True
m = import_module("two-phase-shaper")
sim = m.sim
OUT = Path(__file__).resolve().parent
Z = 100_000.
C = np.pi*m.TX*m.RX/(2*m.WAVELENGTH*Z)
DIAMETER_SCALE = 2*m.WAVELENGTH*Z/(np.pi*m.TX)
BETA = m.BETA
ENERGY = [.5,.8,.9]


def power(s, pupil, u, order=28):
    t, w = sim.nodes(order)
    fields = sim.j0(s*t[:,None]*u) @ pupil
    return 4*BETA*s*s*((w*t) @ (abs(fields)**2))


def quantify(u, w, field, diameter=True):
    pupil = (u*w)[:,None]*field
    launched = 4*BETA*((u*w) @ abs(field)**2)
    core = power(C,pupil,u)
    if not diameter:
        return core
    diameters = []
    for fraction in ENERGY:
        lo, hi = 0., 12.
        if power(hi,pupil,u)[0] <= fraction*launched[0]:
            raise RuntimeError("Radial integration does not bracket the energy target.")
        for _ in range(29):
            mid = (lo+hi)/2
            if power(mid,pupil,u)[0] >= fraction*launched[0]:
                hi = mid
            else:
                lo = mid
        diameters.append(DIAMETER_SCALE*(lo+hi)/2)
    return np.r_[launched, core, diameters]


def phase_law(clear, gap, taper, margin):
    u = np.linspace(0,clear,65537)
    cumulative = np.expm1(-2*BETA*u*u)/np.expm1(-2*BETA*clear**2)
    mapped = (np.sqrt(-np.log1p(cumulative*np.expm1(-2*taper))/(2*taper))
              if taper else np.sqrt(cumulative))
    q = np.pi*m.A*m.A/(m.WAVELENGTH*gap)
    slope = 2*q*(margin*mapped-u)
    phi = np.r_[0., np.cumsum((slope[1:]+slope[:-1])*np.diff(u)/2)]
    return u, phi


def gap_field(clear, gap, profiles, v, panels):
    u, w = m.panel_nodes(clear,panels)
    q = np.pi*m.A*m.A/(m.WAVELENGTH*gap)
    entrance = np.column_stack([np.interp(u,*profile) for profile in profiles])
    launch = (u*w*np.exp(-BETA*u*u+1j*q*u*u))[:,None]*np.exp(1j*entrance)
    kernel = sim.j0((2*q*v[:,None])*u)
    return (-2j*q*np.exp(1j*q*v*v))[:,None]*(kernel @ launch)


def original(v, panels):
    first, second = [np.loadtxt(OUT/f"remapper-{name}-phase.dat",usecols=(0,1)).T
                     for name in ("first","second")]
    first[0] /= 1000*m.A
    second[0] /= 1000*m.A
    field = gap_field(m.CLEAR,.45,[first],v,panels)
    return field*np.exp(1j*np.interp(v,*second))[:,None]


def make_tables(design, panels):
    clear,gap,taper,margin = design
    first_r = np.linspace(0,clear,4001)
    first = first_r, np.interp(first_r,*phase_law(*design))
    second_r = np.linspace(0,1,4001)
    before = gap_field(clear,gap,[first],second_r,panels)[:,0]
    second_phase = -np.unwrap(np.angle(before))
    return first,(second_r,second_phase-second_phase[0])


def test_tables(design, tables, panels):
    clear,gap,_,_ = design
    v,w = m.panel_nodes(1.,panels)
    first,second = tables
    field = gap_field(clear,gap,[first],v,panels)
    return quantify(v,w,field*np.exp(1j*np.interp(v,*second))[:,None])


def main():
    v,w = m.panel_nodes(1.,112)
    prior = quantify(v,w,original(v,112))
    gaussian = quantify(v,w,np.exp(-BETA*v*v)[:,None])
    if abs(prior[1]-.0305405)>1e-7 or abs(prior[2]-1.4266)>1e-4:
        raise RuntimeError(f"Original shaper benchmark mismatch: {prior}")
    grid = []
    for clear in (1.55,1.85):
        for gap in (.45,.60,.85):
            options = [(clear,gap,taper,margin) for taper in (0.,.035,.10,.18,.28,.38,.55,.8,1.05)
                       for margin in (.997,1.002,1.009)]
            field = abs(gap_field(clear,gap,[phase_law(*p) for p in options],v,112))
            values = quantify(v,w,field,False)
            grid.extend((p,float(y)) for p,y in zip(options,values))
    feasible = [p for p,y in grid if y >= .990*prior[1]]
    checked = []
    for clear,gap in sorted(set(p[:2] for p in feasible)):
        options = [p for p in feasible if p[:2]==(clear,gap)]
        field = abs(gap_field(clear,gap,[phase_law(*p) for p in options],v,112))
        checked.extend((p,quantify(v,w,f[:,None])) for p,f in zip(options,field.T))
    print(f"Sweep: {len(grid)} trials, {len(checked)} above the preliminary 99% power floor.",flush=True)
    print("Leading candidates",sorted(checked,key=lambda r:r[1][2])[:4],flush=True)
    # Recheck finalists because table sampling and pupil quadrature can move
    # a candidate across the power threshold.
    finalists = sorted(checked,key=lambda r:(r[1][2],-r[1][1]))[:6]
    verified = []
    for design,_ in finalists:
        tables = make_tables(design,144)
        metrics = test_tables(design,tables,144)
        if metrics[1] >= .99*prior[1] and metrics[2] < prior[2]:
            verified.append((design,tables,metrics))
    if not verified:
        raise RuntimeError("No candidate passed the final power and width requirements.")
    design,tables,result = min(verified,key=lambda row:row[2][2])
    refined = test_tables(design,tables,176)
    if not np.allclose(result,refined,rtol=7e-5):
        raise RuntimeError(f"Refinement failed: {result} vs {refined}")
    result = refined
    clear,gap,taper,margin = design
    assert result[0] <= -np.expm1(-2*BETA*clear**2) and result[1] >= .99*prior[1]
    for name,(u,phase) in zip(("first","second"),tables):
        np.savetxt(OUT/f"retuned-100km-{name}-phase.dat",
                   np.c_[1000*m.A*u,phase,1e6*m.WAVELENGTH*phase/(2*np.pi)],
                   header="radius_mm   unwrapped_phase_rad   equivalent_OPD_um",fmt="%.9f")
    rows = [gaussian,prior,result]
    labels = ["Tuned Gaussian","Original plates","New plates"]
    fig,axes = plt.subplots(1,2,figsize=(10.6,4.65))
    fig.subplots_adjust(left=.091,right=.966,bottom=.18,top=.72,wspace=.33)
    fig.text(.09,.925,"Retuning the two-plate shaper at 100 km",fontsize=21,weight="bold")
    fig.text(.091,.845,"4 µm  •  30 cm transmitter and receiver  •  equal incident power",fontsize=11,color="#435b68")
    values = np.array(rows)
    colors = ["#7999ac","#226d94","#ac4c24"]
    for i,row in enumerate(values):
        axes[0].plot([50,80,90],row[2:],marker="o",lw=2,color=colors[i],label=labels[i])
    axes[0].set(xticks=[50,80,90],xlabel="Fraction of launched power enclosed (%)",
                ylabel="Beam diameter (m)",title="Encircled-power diameters")
    axes[0].legend(frameon=False,fontsize=8.5)
    axes[1].bar(labels,1000*values[:,1],color=colors,width=.57,zorder=3)
    axes[1].set(ylabel="mW per incident W",title="Power through the receiver",ylim=(0,35))
    for i,val in enumerate(1000*values[:,1]):
        axes[1].text(i,val+.45,f"{val:.2f}",ha="center",fontsize=10)
    for ax in axes:
        ax.grid(axis="y",alpha=.25)
        ax.spines[["top","right"]].set_visible(False)
        ax.set_axisbelow(True)
    fig.text(.091,.046,"Fresnel simulation with clipping and spill. Additional optical losses are excluded.",
             fontsize=9,color="#435b68")
    fig.savefig(OUT/"retuned-phase-shaper-100km.png",dpi=225)
    plt.close(fig)
    lines = [
        "# Step 15: Retuned two-plate shaper for 100 km","",
        "The design minimizes D₅₀ among tested remappers while retaining at least 99% of the original "
        "two-plate receiver power. Wavelength is 4 µm, both field aperture diameters are 30 cm, "
        "and both designs use ordinary focus at 100 km and equal incident Gaussian power. "
        "D₅₀, D₈₀ and D₉₀ enclose 50%, 80% and 90% of the power launched after the exit stop.","",
        "| Design | D₅₀ (m) | D₈₀ (m) | D₉₀ (m) | Receiver power (mW/incident W) |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for name,row in zip(labels,rows):
        lines.append(f"| {name} | {row[2]:.5f} | {row[3]:.5f} | {row[4]:.5f} | {1000*row[1]:.5f} |")
    lines += ["",
        f"Relative to the original plates, D₅₀ changes by {100*(result[2]/prior[2]-1):+.3f}%, "
        f"D₈₀ by {100*(result[3]/prior[3]-1):+.3f}%, D₉₀ by {100*(result[4]/prior[4]-1):+.3f}% "
        f"and receiver power by {100*(result[1]/prior[1]-1):+.3f}%. "
        f"The new plates collect {100*(result[1]/gaussian[1]-1):.2f}% more power than the tuned Gaussian.",
        "",
        f"The first plate has a clear radius of {1000*m.A*clear:.2f} mm, followed by a {100*gap:.0f} cm gap "
        f"and a 15 mm radius exit stop. The target field is exp(−{taper:.3f} u²), with u normalized to "
        f"{margin:.3f} times the exit stop radius. The second plate corrects the propagated wavefront. "
        "A 10× pupil relay and ordinary focusing produce the final launch field. "
        "The phase tables are unwrapped optical prescriptions for 4 µm.",
        "",
        f"The discrete sweep tested {len(grid)} combinations of first plate radius, spacing, taper and target radius. "
        "Both phase tables were simulated with interpolation, and the final result was checked at two quadrature resolutions. "
        "The reference reproduced Step 14. This is a diffraction-only design calculation with clipping and spill, "
        "and excludes material loss, phase fabrication errors, relay aberrations, pointing and atmosphere.",
        "",
        "![Retuned phase shaper comparison](retuned-phase-shaper-100km.png)",
        "",
        "Reproduce with `python improve-phase-shaper-100km.py` alongside the earlier scripts and plate data."
    ]
    (OUT/"step-15-retuned-phase-shaper-100km.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[4:]),flush=True)


if __name__ == "__main__":
    main()
