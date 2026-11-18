import csv
import sys
from collections import Counter
from pathlib import Path
import numpy as np

sys.dont_write_bytecode = True
folder = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(folder))
from importlib import import_module
sim = import_module("tune-beams")

rows = []
for batch in sim.candidates():
    for offset in range(0, len(batch), 160):
        beams = batch[offset:offset+160]
        widths, powers, centered = sim.evaluate(beams, sim.COARSE, 48, 241, 12)
        for i, beam in enumerate(beams):
            w, p = widths[:, i], powers[:, i]
            wi, pi = np.argmax(w), np.argmin(p)
            failures = np.flatnonzero(~centered[:, i])
            rows.append([
                len(rows)+1, beam.family, round(200*beam.radius, 10),
                "" if beam.family == "Top-hat" else round(100*beam.waist, 10),
                format(beam.focus, ".17g"), format(1/beam.focus, ".17g") if beam.focus else "",
                beam.ring if beam.ring else "",
                round(beam.ring/sim.APERTURE, 10) if beam.ring else "",
                "Yes" if not len(failures) else "No",
                sim.COARSE[failures[0]] if len(failures) else "",
                round(100*w[wi], 8) if np.isfinite(w[wi]) else "",
                sim.COARSE[wi] if np.isfinite(w[wi]) else "",
                round(100*p[pi], 8), sim.COARSE[pi]
            ])
headers = [
    "Setting ID","Beam family","Illuminated diameter (cm)","Launch envelope radius (cm)",
    "Reciprocal focal distance (1/km)","Signed focal distance (km)",
    "Bessel parameter (dimensionless)","Bessel transverse wavenumber (1/m)",
    "Centered peak at every sampled distance","First failed centering distance (km)",
    "Maximum on-axis half-maximum width (cm)","Distance of maximum width (km)",
    "Minimum core power (% of launched)","Distance of minimum core power (km)"
]
assert len(rows) == len({tuple(r[1:8]) for r in rows}) == 2760
assert sum(r[8] == "Yes" for r in rows) == 940
target = folder / "fixed-launch-settings.csv"
with target.open("w", encoding="utf-8-sig", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(headers)
    writer.writerows(rows)
with target.open(encoding="utf-8-sig", newline="") as file:
    readback = list(csv.DictReader(file))
assert len(readback) == 2760 and readback[-1]["Setting ID"] == "2760"
print(Counter(r[1] for r in rows), "centered:", sum(r[8] == "Yes" for r in rows))
print(target)

