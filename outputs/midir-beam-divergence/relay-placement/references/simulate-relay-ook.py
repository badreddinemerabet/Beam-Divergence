"""NRZ-OOK with hard decisions and independent receiver noise on both relay hops.

Run beside active-relay-results.json with NumPy and Matplotlib installed.
The JSON supplies aperture collection fractions only. CLI powers are ON levels.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
SAMPLES = 16
GUARD = 16
BITS = 256
PACKETS = 4096
SEED = 4261
Q = 1.602176634e-19
TX_BW = 1e9
RX_BW = 750e6
EXTINCTION = 100.0
RESP = 1.0                 # A/W
COUPLING = 0.5             # aperture to photodiode
BACKGROUND = 10e-9         # W at detector
DARK = 10e-9               # A
THERMAL = 20e-12           # A/sqrt(Hz), one-sided input noise density
SAT = 1e-3                 # A, assumed upper linear mean photocurrent


def receive(bits, collection, on_w, rate, rng, noisy=True, levels=2):
    """Receive binary or equally spaced integer PAM symbols in parallel packets."""
    dt = 1/(SAMPLES*rate)
    at = np.exp(-2*np.pi*TX_BW*dt)
    ar = np.exp(-2*np.pi*RX_BW*dt)
    # White input noise through a single-pole receiver. The exact steady-state
    # variance is PSD * pi/2 * f3dB. Innovations use the local photocurrent.
    noise_factor = (1-ar**2)*np.pi*RX_BW/2
    i_on = RESP*COUPLING*collection*on_w
    i_off = i_on/EXTINCTION
    dc = BACKGROUND*RESP + DARK
    if i_on+dc >= SAT:
        raise ValueError("ON current exceeds the assumed detector linear range")
    currents = np.linspace(i_off, i_on, levels)
    thresholds = dc+(currents[1:]+currents[:-1])/2
    packets = bits.shape[1]
    tx = np.full(packets,i_off)
    rx = np.full(packets,i_off+dc)
    decided = np.empty_like(bits)
    # Retain short continuous records for independent two-bit eye traces.
    records = np.empty((6*SAMPLES, min(packets,240)))
    for n, word in enumerate(bits):
        target = currents[word.astype(np.intp)]
        for j in range(SAMPLES):
            tx = at*tx + (1-at)*target
            incoming = dc+tx
            rx = ar*rx + (1-ar)*incoming
            if noisy:
                variance = noise_factor*(THERMAL**2+2*Q*incoming)
                rx += rng.standard_normal(packets)*np.sqrt(variance)
            if j == 12:  # (12+1)/16 bit after the symbol starts
                decided[n] = np.searchsorted(thresholds, rx)
            if GUARD <= n < GUARD+6:
                records[(n-GUARD)*SAMPLES+j] = rx[:records.shape[1]]
    center = 2*SAMPLES+12
    eye = (records[center-SAMPLES:center+SAMPLES+1]-(dc+i_off))/(i_on-i_off)
    return decided, eye, i_on


def eye_plot(axis, trace, color):
    time = np.arange(-SAMPLES,SAMPLES+1)/SAMPLES
    axis.plot(time,trace,color=color,alpha=.082,lw=.60,rasterized=True)
    axis.axhline(.5,color="#8b430b",ls="--",lw=.85)
    axis.axvline(0,color="#555555",ls=":",lw=.85)
    axis.set(xlim=(-1,1), ylim=(-.85,1.85), yticks=[0,.5,1],
             xticks=[-1,-.5,0,.5,1])
    axis.spines[["top","right"]].set_visible(False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rate-gbps",type=float,default=1.0)
    parser.add_argument("--on-dbm",type=float,default=0.0,help="ON level for each laser")
    args = parser.parse_args()
    if not np.isfinite([args.rate_gbps,args.on_dbm]).all() or args.rate_gbps<=0:
        parser.error("Specify finite powers and a positive rate")
    rate = args.rate_gbps*1e9
    on_w = 10**((args.on_dbm-30)/10)
    channel = json.loads((ROOT/"active-relay-results.json").read_text())
    rng = np.random.default_rng(SEED)
    bits = rng.integers(0,2,(GUARD+BITS,PACKETS),dtype=np.uint8).astype(bool)
    first_eta = channel["first_hop"]["captured_pct"]/100
    relay_bits, first_eye, first_current = receive(bits,first_eta,on_w,rate,rng)
    clean = bits[GUARD:]
    first_errors = relay_bits[GUARD:] != clean
    count = clean.size
    rows = []
    fig, axes = plt.subplots(5,2,figsize=(10,12),sharex=True,sharey=True)
    fig.subplots_adjust(top=.88,bottom=.08,hspace=.46,wspace=.16,left=.12,right=.98)
    fig.suptitle("NRZ-OOK at the final receiver",y=.984,fontsize=20,fontweight="bold")
    fig.text(.54,.95,f"4 µm  ·  {args.rate_gbps:g} Gbaud  ·  {args.on_dbm:g} dBm ON per laser  ·  20 dB extinction",ha="center")
    fig.text(.32,.911,"Direct from ground",ha="center",weight="bold",fontsize=14)
    fig.text(.77,.911,"Via active relay at 20 km",ha="center",weight="bold",fontsize=14)
    for axes_row,link in zip(axes,channel["links"]):
        row = {"range_km":link["total_km"]}
        for axis,key,transmitted,color in zip(axes_row,("direct","second_hop"),(bits,relay_bits),("#344e80","#00796b")):
            eta = link[key]["captured_pct"]/100
            output, eye, peak = receive(transmitted,eta,on_w,rate,rng)
            final_wrong = output[GUARD:] != clean
            local_wrong = output[GUARD:] != transmitted[GUARD:]
            n_errors = int(final_wrong.sum())
            if key == "second_hop":
                assert np.array_equal(final_wrong,np.logical_xor(first_errors,local_wrong))
            row[key] = dict(end_errors=n_errors,end_ber=n_errors/count,
                            hop_errors=int(local_wrong.sum()), signal_on_uA=peak*1e6)
            eye_plot(axis,eye,color)
            axis.set_title(f"{link['total_km']} km   ·   {peak*1e6:.2f} µA ON   ·   {n_errors:,} errors",fontsize=10)
        rows.append(row)
    fig.supylabel("Receiver current relative to the OFF–ON swing",x=.025)
    fig.supxlabel("Time from sampling instant (bit periods)",y=.035)
    fig.text(.54,.009,"240 traces per panel. Dashed line: decision threshold. Error counts compare final bits to original ground bits.",ha="center",fontsize=9)
    fig.savefig(ROOT/"ook-direct-vs-relay-eyes.png",dpi=155)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(6,3.1),layout="constrained")
    eye_plot(ax,first_eye,"#00796b")
    ax.set(title="Ground to relay at 20 km",xlabel="Time from sampling instant (bit periods)",
           ylabel="Normalized current")
    fig.savefig(ROOT/"ook-first-hop-eye.png",dpi=150)
    plt.close(fig)
    result = dict(channel_settings=channel["settings"], model="Two single-pole filters, NRZ, hard-decision regeneration, perfect clock, equiprobable bits. DC midpoint threshold, sample at 13/16 UI. No FEC, atmosphere, pointing error or jitter.",
                  rate_bps=rate,on_dBm=args.on_dbm,off_dBm=args.on_dbm-20,
                  mean_launch_dBm=args.on_dbm+10*np.log10((1+1/EXTINCTION)/2),
                  tx_bandwidth_Hz=TX_BW,rx_bandwidth_Hz=RX_BW,responsivity_A_per_W=RESP,
                  optical_coupling=COUPLING,background_W=BACKGROUND,dark_current_A=DARK,
                  thermal_noise_A_per_sqrt_Hz=THERMAL,linear_limit_A=SAT,
                  samples_per_bit=SAMPLES,bits_per_case=count,seed=SEED,
                  relay_input_signal_on_uA=first_current*1e6,relay_decision_errors=int(first_errors.sum()),
                  measurements=rows)
    (ROOT/"ook-relay-results.json").write_text(json.dumps(result,indent=2))
    print(json.dumps({"first_errors":result["relay_decision_errors"],"rows":rows},indent=1))


if __name__ == "__main__":
    main()
