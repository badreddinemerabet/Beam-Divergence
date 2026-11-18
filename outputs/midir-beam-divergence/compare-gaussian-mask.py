"""Apply the Step 7 top-hat phase mask to the original Gaussian pupil."""
from importlib import import_module
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
sim = import_module("tune-beams")
profiles = [
    ("Flat wavefront", sim.Beam("Gaussian")),
    ("10 km focus", sim.Beam("Gaussian", focus=.1)),
    ("Quadratic term alone", sim.Beam("Gaussian", focus=-.225)),
    ("Transferred quartic mask", sim.Beam("Gaussian", focus=-.225, quartic=-1.175)),
]
beams = [b for _, b in profiles]
z = np.linspace(1, 10, 181)
width, power, centered = sim.evaluate(beams, z, 96, 701, 28)
check_w, check_p, _ = sim.evaluate(beams, z[::10], 144, 1201, 36)
dw = np.max(abs(check_w-width[::10]))*100
dp = np.max(abs(check_p-power[::10]))*100
if dw > .02 or dp > .001 or abs(100*power[-1,0]-.981)>.005:
    raise RuntimeError(f"Numerical check failed: {dw}, {dp}")

lines = [
    "# Step 8: The same phase mask on a Gaussian beam", "",
    "The input is a 4 µm Gaussian with a 5 cm launch envelope radius clipped by a 15 cm diameter transmitter. The receiver is a fixed 2 cm radius disk. All four cases use the same launch amplitude and power. The simulation assumes perfect alignment and diffraction-only propagation.", "",
    "The transferred mask uses the original Step 7 coefficients without retuning: reciprocal focus −0.225 km⁻¹ and quartic phase −1.175 rad at the edge. The quadratic term alone is included to distinguish the quartic correction from changing focus.", "",
    "| Gaussian launch phase | Largest FWHM (cm) | Lowest core power (%) | Peak centered at all samples? |",
    "| --- | ---: | ---: | --- |",
]
for i,(name,_) in enumerate(profiles):
    lines.append(f"| {name} | {100*width[:,i].max():.4f} | {100*power[:,i].min():.5f} | {'Yes' if centered[:,i].all() else 'No'} |")
lines += ["", "| Distance (km) | Flat FWHM (cm) | Flat core (%) | 10 km focus FWHM (cm) | 10 km focus core (%) | Quadratic only FWHM (cm) | Quadratic only core (%) | Mask FWHM (cm) | Mask core (%) |",
          "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
for j in range(0, len(z), 20):
    values = [f"{z[j]:g}"]
    for i in range(len(beams)):
        values += [f"{100*width[j,i]:.4f}", f"{100*power[j,i]:.5f}"]
    lines.append("| " + " | ".join(values) + " |")
lines += ["", f"Metrics use a 50 m distance grid. Refining the pupil, radial, and core quadrature on a 500 m subset changed FWHM by at most {dw:.5f} cm and core power by at most {dp:.6f} percentage points. The flat Gaussian result also reproduced the previous 10 km benchmark.",
          "", "For a profile with an off-axis maximum, the reported FWHM is the first crossing relative to the on-axis intensity."]
Path(__file__).with_name("step-08-gaussian-phase-mask.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
print("\n".join(lines))
