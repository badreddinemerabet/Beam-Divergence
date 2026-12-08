"""Simulate compact-plate relays at a selectable percentage of each link."""
import argparse
import json

import numpy as np

import fixed_relay as sim
ook, pam = sim.ook, sim.pam


def simulate(levels, rows, baseline, percent, out):
    width = levels.bit_length() - 1
    label = "OOK" if levels == 2 else f"PAM{levels}"
    rng = np.random.default_rng(ook.SEED)
    symbols = rng.integers(0, levels, (ook.GUARD + ook.BITS, ook.PACKETS), dtype=np.uint8)
    first_noise_state = rng.bit_generator.state
    passive_rng = np.random.default_rng(ook.SEED + 100 + levels)

    def receive(source, fraction, noise):
        return ook.receive(source, fraction, pam.PEAK_W, pam.RATE, noise, levels=levels)

    fig, axes = ook.plt.subplots(len(rows), 3, figsize=(12, 12), sharex=True, sharey=True)
    fig.subplots_adjust(top=.89, bottom=.075, left=.09, right=.98, hspace=.45, wspace=.13)
    fig.suptitle(f"{label} at the destination  |  compact phase plates", fontsize=19, y=.982)
    fig.text(.53, .94, f"4 µm   ·   1 Gbaud   ·   0.505 mW mean launch per transmitter   ·   relay at {percent}% of link length", ha="center")
    records = []
    for i, row in enumerate(rows):
        # Reuse the original first-hop noise realization at each position. Keep
        # destination noise streams aligned with the fixed-position reference.
        first_rng = np.random.default_rng()
        first_rng.bit_generator.state = first_noise_state
        regenerated, _, _ = receive(symbols, row["first_hop"], first_rng)
        if i == 0:
            rng.bit_generator.state = first_rng.bit_generator.state
        first_stats = pam.metrics(symbols, regenerated, width)
        for j, design in enumerate(sim.DESIGNS):
            source = regenerated if design == "active" else symbols
            noise = passive_rng if design == "passive" else rng
            output, eye, _ = receive(source, row[design], noise)
            metrics = pam.metrics(symbols, output, width)
            old = baseline[label, row["range_km"], design]
            if design == "direct" or row["relay_km"] == 20:
                assert metrics["bit_errors"] == old["bit_errors"]
            record = dict(format=label, range_km=row["range_km"], architecture=design,
                          fixed_20km_ber=old["ber"], **metrics)
            if design == "active":
                record["first_hop"] = first_stats
            records.append(record)
            ax = axes[i, j]
            ax.plot(np.arange(-ook.SAMPLES, ook.SAMPLES+1)/ook.SAMPLES, eye,
                    color=("#344e80", "#59458b", "#00796b")[j], alpha=.1, lw=.6)
            for threshold in (np.arange(levels-1)+.5)/(levels-1):
                ax.axhline(threshold, color="#995026", ls="--", lw=.6)
            ax.axvline(0, color="#444444", ls=":", lw=.7)
            ax.set(xlim=(-1, 1), ylim=(-1, 2), yticks=[0, .5, 1],
                   title=f"{design.capitalize()}   ·   BER {metrics['ber']:.3g}")
            ax.spines[["top", "right"]].set_visible(False)
        axes[i, 0].set_ylabel(f"{row['range_km']} km link\n{row['relay_km']} km relay")
    fig.supxlabel("Time from sampling instant (symbol periods)", y=.03)
    fig.text(.53, .008, "Current normalized to the modulation swing. Each panel overlays 240 traces. BER compares final and original bits.", ha="center", fontsize=9)
    fig.savefig(out/f"{label.lower()}-eyes.png", dpi=150)
    ook.plt.close(fig)
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--percent", type=int, default=20, help="Relay position measured from the transmitter.")
    percent = parser.parse_args().percent
    if not 0 < percent < 100:
        parser.error("Relay position must be between 0 and 100 percent, exclusive.")
    out = sim.ROOT / "results" / f"{percent}pct"
    out.mkdir(exist_ok=True, parents=True)
    previous = json.loads((sim.OUT/"results.json").read_text(encoding="utf-8"))
    reference = {(r["format"], r["range_km"], r["architecture"]): r for r in previous["measurements"]}
    positions = [km*percent/100 for km in sim.RANGES]
    rows, launch = sim.optical_channels_at(1.25, 96, positions)
    coarse, _ = sim.optical_channels_at(1, 64, positions)
    differences = [abs(10*np.log10(r[d]/c[d])) for r,c in zip(rows,coarse)
                   for d in (*sim.DESIGNS, "first_hop")]
    assert max(differences) < .005
    mean_mW = previous["mean_launch_mW"]
    for row, old in zip(rows, previous["optical_channels"], strict=True):
        assert row["range_km"] == old["range_km"]
        row["received_dBm"] = {d: 10*np.log10(mean_mW*row[d]) for d in sim.DESIGNS}
        row["change_from_fixed_20km_dB"] = {d: 10*np.log10(row[d]/old[d]) for d in sim.DESIGNS}
        np.testing.assert_allclose(row["direct"], old["direct"], rtol=1e-10)
        if row["relay_km"] == 20:
            np.testing.assert_allclose(list(row["change_from_fixed_20km_dB"].values()), 0, atol=1e-8)
    records = []
    for levels in (2, 4, 8):
        records.extend(simulate(levels, rows, reference, percent, out))
        print(f"Finished {levels} levels", flush=True)
    result = dict(relay_fraction=percent/100, wavelength_um=4, relay_diameter_m=1,
                  ground_tx_diameter_m=.65, destination_diameter_m=.30,
                  assumptions=previous["assumptions"], rate_Gbaud=1, mean_launch_mW=mean_mW,
                  symbols_per_case=ook.BITS*ook.PACKETS, plate_pair_transmission=launch,
                  max_grid_difference_dB=max(differences), optical_channels=rows, measurements=records)
    (out/"results.json").write_text(json.dumps(result, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
