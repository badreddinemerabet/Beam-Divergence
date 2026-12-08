"""Direct and decode-and-forward optical PAM4/PAM8 at matched baud and mean power.

Run from the project with simulate-relay-ook.py and active-relay-results.json
beside this script. Each symbol index is mapped to a binary-reflected Gray word.
"""
import argparse
import json
from importlib import import_module

import numpy as np

ook = import_module("simulate-relay-ook")
ROOT = ook.ROOT
RATE = 1e9
PEAK_W = 1e-3


def metrics(original, received, bits_per_symbol):
    source = original[ook.GUARD:]
    output = received[ook.GUARD:]
    gray_difference = (source ^ (source >> 1)) ^ (output ^ (output >> 1))
    weights = np.array([i.bit_count() for i in range(2**bits_per_symbol)])
    errors = int(weights[gray_difference].sum())
    wrong_symbols = int(np.count_nonzero(source != output))
    return dict(bit_errors=errors, ber=errors/(source.size*bits_per_symbol),
                symbol_errors=wrong_symbols, ser=wrong_symbols/source.size)


def simulate(levels):
    bits_per_symbol = levels.bit_length()-1
    rng = np.random.default_rng(ook.SEED)
    symbols = rng.integers(0,levels,(ook.GUARD+ook.BITS,ook.PACKETS),dtype=np.uint8)
    channel = json.loads((ROOT/"active-relay-results.json").read_text())
    def hop(source, info):
        return ook.receive(source,info["captured_pct"]/100,PEAK_W,RATE,rng,levels=levels)

    regenerated, _, _ = hop(symbols,channel["first_hop"])
    first = metrics(symbols,regenerated,bits_per_symbol)
    rows = []
    fig,axes = ook.plt.subplots(5,2,figsize=(10,12),sharex=True,sharey=True)
    fig.subplots_adjust(top=.88,bottom=.085,hspace=.43,wspace=.12,left=.11,right=.98)
    fig.suptitle(f"PAM{levels} at the final receiver",fontsize=20,fontweight="bold",y=.985)
    fig.text(.54,.947,f"4 µm    •    1 Gbaud    •    {bits_per_symbol} Gbps raw    •    0.505 mW mean launch per laser",ha="center")
    fig.text(.31,.910,"Direct from ground",ha="center",weight="bold",fontsize=14)
    fig.text(.76,.910,"Via active relay at 20 km",ha="center",weight="bold",fontsize=14)
    for axes_row,link in zip(axes,channel["links"]):
        row = {"range_km":link["total_km"]}
        for ax,source,key,color in zip(axes_row,(symbols,regenerated),("direct","second_hop"),("#344e80","#00796b")):
            output,eye,current = hop(source,link[key])
            end = metrics(symbols,output,bits_per_symbol)
            row[key] = dict(**end, local_errors=metrics(source,output,bits_per_symbol),
                            top_level_signal_uA=current*1e6)
            ax.plot(np.arange(-ook.SAMPLES,ook.SAMPLES+1)/ook.SAMPLES,eye,
                    lw=.6,alpha=.11,color=color)
            for cut in (np.arange(levels-1)+.5)/(levels-1):
                ax.axhline(cut,ls="--",color="#995026",alpha=.8,lw=.65)
            ax.axvline(0,color="#444444",ls=":",lw=.85)
            ax.set(xlim=(-1,1),ylim=(-.8,1.8),yticks=[0,.5,1],
                   title=f"{link['total_km']} km    ·    {end['bit_errors']:,} bit errors")
            ax.spines[["right","top"]].set_visible(False)
        rows.append(row)
    fig.supylabel("Current normalized to the lowest and highest signal levels",x=.02)
    fig.supxlabel("Time from sampling instant (symbol periods)",y=.034)
    fig.text(.54,.008,"Vertical dotted line marks sampling. Horizontal dashed lines mark decision thresholds. Each panel overlays 240 traces.",fontsize=9,ha="center")
    fig.savefig(ROOT/f"pam{levels}-direct-vs-relay-eyes.png",dpi=145)
    ook.plt.close(fig)
    result = dict(modulation=f"Gray-coded NRZ-PAM{levels}",baud=RATE,raw_bps=RATE*bits_per_symbol,
                  levels_mW=np.linspace(.01,1,levels).tolist(),mean_launch_mW=.505,
                  labels=[format(n^(n>>1),f"0{bits_per_symbol}b") for n in range(levels)],
                  symbols_per_case=ook.BITS*ook.PACKETS,bits_per_case=ook.BITS*ook.PACKETS*bits_per_symbol,
                  seed=ook.SEED,settings=channel["settings"],first_hop=first,measurements=rows,
                  receiver=dict(tx_bandwidth_Hz=ook.TX_BW,rx_bandwidth_Hz=ook.RX_BW,
                      responsivity_A_W=ook.RESP,coupling=ook.COUPLING,background_W=ook.BACKGROUND,
                      dark_current_A=ook.DARK,thermal_noise_A_per_sqrt_Hz=ook.THERMAL,
                      current_limit_A=ook.SAT,sample_time_UI=13/16,thresholds="static midpoints"),
                  assumptions="Linear power modulation, equiprobable symbols, ideal timing and pointing, diffraction only, independent shot and electronic noise, no FEC or equalization. Active relay decodes and retransmits its decisions using a second laser.")
    (ROOT/f"pam{levels}-relay-results.json").write_text(json.dumps(result,indent=2))
    print(levels,first)
    for row in rows:
        print(row["range_km"],row["direct"]["ber"],row["second_hop"]["ber"])


def passive_sweep():
    """Refocus the original modulated field at 20 km with no regeneration."""
    channel = json.loads((ROOT/"active-relay-results.json").read_text())
    fig,axes = ook.plt.subplots(5,3,figsize=(13,12),sharex=True,sharey=True)
    fig.subplots_adjust(top=.88,bottom=.085,hspace=.42,wspace=.12,left=.08,right=.99)
    fig.suptitle("Eyes at the destination with a passive relay at 20 km",fontsize=19,weight="bold",y=.983)
    fig.text(.535,.95,"4 µm    •    1 Gbaud    •    0.505 mW mean launch power    •    30 cm receiver",ha="center")
    results = []
    for column,levels in enumerate((2,4,8)):
        width = levels.bit_length()-1
        name = "OOK" if levels==2 else f"PAM{levels}"
        fig.text(.23+.314*column,.906,f"{name}   |   {width} Gbps",ha="center",fontsize=14,weight="bold")
        bit_rng = np.random.default_rng(ook.SEED)
        symbols = bit_rng.integers(0,levels,(ook.GUARD+ook.BITS,ook.PACKETS),dtype=np.uint8)
        noise_rng = np.random.default_rng(ook.SEED+100+levels)
        for axis,link in zip(axes[:,column],channel["links"]):
            eta = 10**(-link["passive_loss_dB"]/10)
            output,eye,current = ook.receive(symbols,eta,PEAK_W,RATE,noise_rng,levels=levels)
            stats = metrics(symbols,output,width)
            results.append(dict(format=name,range_km=link["total_km"],**stats,
                                symbols=ook.BITS*ook.PACKETS,bits=ook.BITS*ook.PACKETS*width,
                                top_level_uA=current*1e6,passive_loss_dB=link["passive_loss_dB"]))
            axis.plot(np.arange(-ook.SAMPLES,ook.SAMPLES+1)/ook.SAMPLES,eye,color="#59458b",alpha=.095,lw=.55)
            for threshold in (np.arange(levels-1)+.5)/(levels-1):
                axis.axhline(threshold,ls="--",color="#995026",lw=.65)
            axis.axvline(0,ls=":",color="#444444",lw=.8)
            axis.set(xlim=(-1,1),ylim=(-1,2),yticks=[0,.5,1],
                     title=f"{link['total_km']} km    ·    BER {stats['ber']:.3g}")
            axis.spines[["right","top"]].set_visible(False)
    fig.supylabel("Current normalized to the lowest and highest signal levels",x=.014)
    fig.supxlabel("Time from sampling instant (symbol periods)",y=.035)
    fig.text(.54,.009,"Dashed lines mark the decisions. The same normalized current window is shown in all panels; large noise excursions extend beyond it.",ha="center",fontsize=9)
    fig.savefig(ROOT/"passive-relay-ook-pam-eyes.png",dpi=145)
    ook.plt.close(fig)
    data = dict(baud=RATE,peak_mW=1,lowest_mW=.01,average_mW=.505,
                notes="Each distance uses its own refocus, a 1 m passive aperture and 98% relay throughput; only the ground laser supplies optical power. Receiver and noise settings match simulate-relay-ook.py. No atmosphere, pointing error, jitter, or coding.",
                measurements=results)
    (ROOT/"passive-relay-ook-pam-results.json").write_text(json.dumps(data,indent=2))
    for r in results:
        print(r["format"],r["range_km"],r["ber"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels",type=int,choices=(4,8),nargs="+",default=[4,8])
    parser.add_argument("--passive-only",action="store_true",help="Compare all three formats on the passive link")
    args = parser.parse_args()
    if args.passive_only:
        passive_sweep()
    else:
        for size in args.levels:
            simulate(size)
