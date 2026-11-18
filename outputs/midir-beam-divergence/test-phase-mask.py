"""Design and check a fixed quartic phase mask at 4 micrometres."""
from importlib import import_module
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
sim = import_module("tune-beams")
A, R, LAMBDA = sim.APERTURE, sim.CORE, sim.WAVELENGTH
FLOOR = .0136
REFERENCE = sim.Beam("Top-hat", focus=.1)


def beam(focus, quartic):
    return sim.Beam("Top-hat", focus=float(focus), quartic=float(quartic))


def far_core(beams):
    """Apply the necessary 10 km power constraint before the full scan."""
    x, weights = sim.nodes(64)
    y, core_weights = sim.nodes(24)
    q = np.pi/(LAMBDA*10000)
    phase = q*A*A*x[:, None]**2*(1-10*np.array([b.focus for b in beams]))
    phase += x[:, None]**4*np.array([b.quartic for b in beams])
    amplitude = A*weights*x/np.sqrt(np.pi)
    kernel = sim.j0(2*q*R*A*y[:, None]*x[None, :])
    field = kernel@(amplitude[:, None]*np.exp(1j*phase))
    return (2*np.pi*R**2*core_weights*y)@((2*q)**2*abs(field)**2)


def test_grid(profiles, distances, settings):
    accepted = []
    for offset in range(0, len(profiles), 96):
        batch = profiles[offset:offset+96]
        widths, powers, centered = sim.evaluate(batch, distances, *settings)
        accepted.extend((b, max(widths[:, i]), min(powers[:, i]))
                        for i, b in enumerate(batch)
                        if centered[:, i].all() and min(powers[:, i]) >= FLOOR)
    return sorted(accepted, key=lambda row: (row[1], -row[2]))


def profile_metrics(b, km, n=160):
    """Resolve the first half-maximum crossing and the outer peak."""
    x, weight = sim.nodes(n)
    q = np.pi/(LAMBDA*km*1000)
    launch = A*weight*x/np.sqrt(np.pi)
    phase = q*A*A*x*x*(1-km*b.focus) + b.quartic*x**4
    field = launch*np.exp(1j*phase)

    def intensity(r):
        r = np.atleast_1d(r)
        return (2*q)**2*abs(sim.j0(2*q*A*r[:, None]*x)@field)**2

    r = np.linspace(0, A + 6*LAMBDA*km*1000/(2*A), 1001)
    values = intensity(r)
    axis = values[0]
    # Report the strongest outer ring after the first local minimum.
    half_crossing = np.flatnonzero(values <= axis/2)[0]
    minima = np.flatnonzero((values[1:-1] <= values[:-2]) & (values[1:-1] < values[2:]))+1
    outer = minima[minima >= half_crossing]
    ring = max(values[outer[0]:])/axis if len(outer) else float("nan")
    low, high = r[half_crossing-1], r[half_crossing]
    for _ in range(34):
        mid = (low+high)/2
        if intensity(mid)[0] > axis/2:
            low = mid
        else:
            high = mid
    y, w = sim.nodes(36)
    core = (2*np.pi*R**2*w*y)@intensity(R*y)
    return 100*(low+high), 100*core, 100*ring


def main():
    # Use integer grids so each setting is unique.
    trial = [beam(f/40, c/8) for f in range(-32,49) for c in range(-40,41)]
    candidates = [b for b, p in zip(trial, far_core(trial)) if p >= FLOOR-1e-9]
    coarse = np.linspace(1,10,37)
    winners = test_grid(candidates, coarse, (64,361,16))
    print(f"Screened {len(trial)} settings; {len(winners)} met all coarse constraints.", flush=True)
    focus_only = [beam(f/1000, 0) for f in range(25,176)]
    seeds = [b for b,_,_ in winners[:16]]
    local = set(focus_only + [REFERENCE])
    for b in seeds:
        local.update(beam(round(b.focus+df*.002, 9), round(b.quartic+dc*.0125, 9))
                     for df in range(-7,8) for dc in range(-6,7))
    local = sorted(local, key=lambda b:(b.focus,b.quartic))
    local = [b for b,p in zip(local,far_core(local)) if p >= FLOOR-1e-9]
    medium = test_grid(local, coarse, (72,481,18))
    print(f"Local search: {len(medium)} settings met all coarse constraints.", flush=True)
    focus_best = [row for row in medium if row[0].quartic == 0][:10]
    mask_best = [row for row in medium if row[0].quartic != 0][:16]
    fine = np.linspace(1,10,361)
    shortlist = list(dict.fromkeys([REFERENCE]+[b for b,_,_ in focus_best+mask_best]))
    # Batch all final fields against the same Fresnel kernels.
    widths, powers, centered = sim.evaluate(shortlist, fine, 144, 1201, 36)
    exact = {}
    for i, b in enumerate(shortlist):
        w, p = widths[:, i], powers[:, i]
        if not centered[:, i].all() or p.min() < FLOOR:
            continue
        iw, ip = int(np.argmax(w)), int(np.argmin(p))
        width, _, _ = profile_metrics(b, fine[iw])
        exact[b] = (width, 100*float(p[ip]), fine[iw], fine[ip])
    if REFERENCE not in exact:
        raise RuntimeError("Reference failed the final check.")
    focus_control = min((b for b in exact if b.quartic == 0), key=lambda b: exact[b][0])
    masks = [b for b in exact if b.quartic != 0]
    candidate = min(masks, key=lambda b:exact[b][0]) if masks else None
    ref_width = exact[REFERENCE][0]
    if abs(ref_width-27.440) > .015 or abs(exact[REFERENCE][1]-1.3783) > .001:
        raise RuntimeError("Reference does not match the prior experiment.")
    chosen = [("10 km reference",REFERENCE),("Focus-only control",focus_control)]
    if candidate:
        chosen.append(("Quartic candidate",candidate))
    lines = [
        "# Step 7: First phase mask",
        "",
        "Phase-only simulation at 4 µm with uniform amplitude across the full 15 cm transmitter. The receiver is a fixed on-axis disk of radius 2 cm. No pointing error, turbulence, or shaping losses are modeled.",
        "",
        "Launch phase is −π r²/(λ f) + c(r/a)⁴, where a = 7.5 cm, f is signed focal distance, and c is the quartic phase in radians at the aperture edge. Each phase is held fixed from 1 to 10 km.",
        "",
        "Goal: minimize the largest FWHM while retaining at least 1.36% of launched power in the receiver at each sampled distance. The axis must be a local maximum and no sampled off-axis point may exceed its intensity by more than 0.01%.",
        "",
        f"Screened {len(trial)} unique settings over reciprocal focus −0.8 to 1.2 km⁻¹ and quartic phase −5 to +5 rad. {len(candidates)} passed the far-end power screen and {len(winners)} passed the full 250 m scan. Then searched around the strongest settings and checked the final shortlist at 25 m intervals, using finer pupil and receiver quadrature. These are sampled results, not a global optimum certificate.",
        "",
        "| Design | Focus distance (km) | Quartic phase at edge (rad) | Largest FWHM (cm) | Lowest core power (%) | Distance of largest width (km) | Distance of lowest power (km) |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for name,b in chosen:
        w,p,zw,zp = exact[b]
        lines.append(f"| {name} | {1/b.focus:.4f} | {b.quartic:+.4f} | {w:.6f} | {p:.6f} | {zw:.3f} | {zp:.3f} |")
    if candidate:
        gain = exact[focus_control][0]-exact[candidate][0]
        lines.extend(["",f"Width improvement over the focus-only control: {gain:.6f} cm ({100*gain/exact[focus_control][0]:.4f}%)."])
    else:
        lines.extend(["","No nonzero quartic candidate survived all final checks."])
    lines.extend(["", "## Radial checks at 1, 5, and 10 km", "",
                  "Outer peak is the largest sampled intensity beyond the first radial minimum, relative to the on-axis intensity.",
                  "", "| Design | Distance (km) | FWHM (cm) | Core power (%) | Outer peak (% of on-axis intensity) |",
                  "| --- | ---: | ---: | ---: | ---: |"])
    for name,b in chosen:
        for km in (1,5,10):
            w,p,s = profile_metrics(b,km)
            lines.append(f"| {name} | {km} | {w:.5f} | {p:.5f} | {s:.3f} |")
    lines.extend(["","Reproduce with `python test-phase-mask.py` alongside `tune-beams.py` using NumPy and Pillow."])
    path = Path(__file__).with_name("step-07-phase-mask-results.md")
    path.write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("\n".join(lines[10:]), flush=True)


if __name__ == "__main__":
    main()
