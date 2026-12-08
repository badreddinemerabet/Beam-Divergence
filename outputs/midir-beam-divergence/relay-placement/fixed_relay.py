"""Original compact-mask pupil with direct, passive and regenerative optical links.

All communication powers refer to launch after the final transmitting stop.
"""
from importlib import import_module
import json
from pathlib import Path
import sys

import numpy as np

import compact_pupil as compact

ROOT = Path(__file__).resolve().parent
REFERENCES = ROOT / "references"
sys.path[:0] = [str(REFERENCES), str(ROOT.parent)]
pam = import_module("simulate-relay-pam")
ook = pam.ook
relay = import_module("design-passive-relay-100km")
OUT = ROOT / "results" / "fixed-20km"
DESIGNS = ("direct", "passive", "active")
RANGES = (100, 200, 300, 400, 500)


def optical_channels_at(refinement, points, relay_positions):
    u, weights_field, launch = compact.launch(refinement)
    weighted = weights_field / np.sqrt(launch)
    disk = relay.RadialPropagation(points)
    k = compact.K

    def focused(tx_radius, rx_radius, z):
        # The external launch curvature cancels the input Fresnel chirp.
        # Omit only the common phase and the output quadratic phase here.
        frequency = k * tx_radius * rx_radius / z
        transform = relay.optics.j0(frequency*np.outer(disk.nodes,u)) @ weighted
        physical = (k/z)*(tx_radius/compact.EXIT_RADIUS)*transform
        return np.sqrt(2*np.pi)*rx_radius*disk.root_weight*physical

    def power(field):
        return float(np.vdot(field,field).real)

    rows = []
    for km, relay_km in zip(RANGES, relay_positions, strict=True):
        if not 0 < relay_km < km:
            raise ValueError("Relay must lie inside the link")
        first = focused(.325, .5, relay_km*1000)
        second_z = (km-relay_km)*1000
        # Full passive refocus cancels first-hop output and second-hop input chirps.
        passive = disk.operator(k*.5*.15/second_z) @ first
        rows.append(dict(range_km=km, relay_km=relay_km, first_hop=power(first),
                         direct=power(focused(.325,.15,km*1000)),
                         passive=relay.THROUGHPUT*power(passive),
                         active=power(focused(.5,.15,second_z))))
    # Independent project benchmark refers to input before the plate pair.
    original_45cm = launch*power(focused(.225,.45,100_000))
    np.testing.assert_allclose(original_45cm,.44836267225,rtol=3e-4)
    assert all(0<r[d]<=1 for r in rows for d in (*DESIGNS, "first_hop"))
    assert all(r["passive"]<=r["first_hop"]*relay.THROUGHPUT for r in rows)
    return rows, float(launch)


def optical_channels(refinement, points):
    rows, launch = optical_channels_at(refinement, points, [20]*len(RANGES))
    return rows[0]["first_hop"], rows, launch


def read_json(name):
    return json.loads((REFERENCES/name).read_text(encoding="utf-8"))


def simulate(levels, eta1, rows):
    width = levels.bit_length()-1
    label = "OOK" if levels==2 else f"PAM{levels}"
    previous = read_json(f"{label.lower()}-relay-results.json")["measurements"]
    passives = {r["range_km"]:r for r in read_json("passive-relay-ook-pam-results.json")["measurements"] if r["format"]==label}
    rng = np.random.default_rng(ook.SEED)
    symbols = rng.integers(0,levels,(ook.GUARD+ook.BITS,ook.PACKETS),dtype=np.uint8)
    # Use the same noise streams and symbol realizations as the Gaussian benchmarks.
    passive_rng = np.random.default_rng(ook.SEED+100+levels)
    def hop(source,eta,noise):
        return ook.receive(source,eta,pam.PEAK_W,pam.RATE,noise,levels=levels)
    regenerated,_,_ = hop(symbols,eta1,rng)
    first = pam.metrics(symbols,regenerated,width)
    fig,axes = ook.plt.subplots(5,3,figsize=(13,12),sharex=True,sharey=True)
    fig.subplots_adjust(top=.88,bottom=.077,hspace=.4,wspace=.12,left=.075,right=.985)
    fig.suptitle(f"{label} with the original compact phase plates",fontsize=21,weight="bold",y=.982)
    fig.text(.53,.95,f"4 µm   •   1 Gbaud   •   {width} Gbps raw   •   0.505 mW mean power per transmitting aperture",ha="center")
    for i,title in enumerate(("Direct","Passive relay at 20 km","Active relay at 20 km")):
        fig.text(.224+.31*i,.907,title,ha="center",weight="bold",fontsize=15)
    result = []
    for i,(optical,baseline) in enumerate(zip(rows,previous)):
        km = optical["range_km"]
        assert baseline["range_km"] == km
        for j,design in enumerate(DESIGNS):
            source = regenerated if design=="active" else symbols
            noise = passive_rng if design=="passive" else rng
            output, eye, _ = hop(source,optical[design],noise)
            stats = pam.metrics(symbols,output,width)
            if design=="passive":
                gaussian = passives[km]["ber"]
            else:
                gaussian = baseline["second_hop" if design=="active" else "direct"][
                    "end_ber" if levels==2 else "ber"]
            result.append(dict(format=label,range_km=km,architecture=design,gaussian_ber=gaussian,**stats))
            ax = axes[i,j]
            ax.plot(np.arange(-ook.SAMPLES,ook.SAMPLES+1)/ook.SAMPLES,eye,
                    color=("#344e80","#59458b","#00796b")[j],alpha=.10,lw=.6)
            for cut in (np.arange(levels-1)+.5)/(levels-1):
                ax.axhline(cut,ls="--",lw=.6,color="#995026")
            ax.axvline(0,ls=":",lw=.8,color="#333333")
            ax.set(xlim=(-1,1),ylim=(-1,2),yticks=[0,.5,1],
                   title=f"{km} km    ·    {stats['bit_errors']:,} bit errors")
            ax.spines[["top","right"]].set_visible(False)
    fig.supylabel("Receiver current normalized to the modulation swing",x=.01)
    fig.supxlabel("Time from sampling instant (symbol periods)",y=.026)
    fig.text(.53,.007,"240 traces per panel. Dashed lines show decision thresholds. Noise excursions may exceed the displayed range.",ha="center",fontsize=9)
    fig.savefig(OUT/f"{label.lower()}-eyes.png",dpi=150)
    ook.plt.close(fig)
    return first,result


def main():
    OUT.mkdir(exist_ok=True, parents=True)
    eta1, rows, launch = optical_channels(1.25,96)
    check1, checks, _ = optical_channels(1,64)
    a = [eta1]+[r[d] for r in rows for d in DESIGNS]
    b = [check1]+[r[d] for r in checks for d in DESIGNS]
    difference = float(np.max(abs(10*np.log10(np.array(a)/b))))
    assert difference < .005
    channel = read_json("active-relay-results.json")
    for r,g in zip(rows,channel["links"]):
        r["gaussian_fraction"] = dict(direct=g["direct"]["captured_pct"]/100,
                                      active=g["second_hop"]["captured_pct"]/100,
                                      passive=10**(-g["passive_loss_dB"]/10))
    first, measurements = {}, []
    for levels in (2,4,8):
        stats, data = simulate(levels,eta1,rows)
        first[str(levels)] = stats
        measurements.extend(data)
        print(levels, [r["ber"] for r in data[-3:]],flush=True)
    result = dict(optical_channels=rows,ground_to_relay_fraction=eta1,
                  gaussian_ground_to_relay_fraction=channel["first_hop"]["captured_pct"]/100,
                  plate_pair_transmission=launch,max_grid_difference_dB=difference,
                  assumptions="Original compact-45cm mask profiles, 13.382 mm Gaussian input, 112.5 mm gap. Ideal pupil imaging to 65 cm ground and 1 m active Tx; external focus set for each hop. Passive relay 1 m and 98% throughput. Active fractions are for the second hop alone. Fractions relative to power after launch stop. Ideal pointing, no material absorption, atmosphere, jitter, coding or equalization. Receiver settings from simulate-relay-ook.py.",
                  symbols_per_case=ook.PACKETS*ook.BITS, rate_Gbaud=1,mean_launch_mW=.505,
                  relay_decisions=first, measurements=measurements)
    (OUT/"results.json").write_text(json.dumps(result,indent=2))
    lines=["Compact phase plates at 4 µm | 1 Gbaud | BER relative to original ground bits",
           "Distance (km) | Format | Link | Gaussian BER | Compact BER | Compact bit errors"]
    for r in measurements:
        lines.append(f"{r['range_km']:3} | {r['format']:4} | {r['architecture']:7} | {r['gaussian_ber']:.8g} | {r['ber']:.8g} | {r['bit_errors']}")
    (OUT/"comparison.txt").write_text("\n".join(lines),encoding="utf-8")


if __name__=="__main__":
    main()
