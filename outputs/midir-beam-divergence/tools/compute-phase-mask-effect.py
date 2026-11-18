"""Recover the Step 7 metrics and visualize the numerical optimization."""
import importlib
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OUTPUT = HERE.parent
sys.path.insert(0, str(OUTPUT))
test = importlib.import_module("test-phase-mask")
sim = test.sim
A, WAVELENGTH = test.A, test.LAMBDA
REF = test.REFERENCE
MASK = test.beam(-.225, -1.175)
FLOOR = 100*test.FLOOR


def prepare(beams, z, n=144):
    """One (beam, distance) case per row with unit launched power."""
    x, weight = sim.nodes(n)
    q = np.pi / (WAVELENGTH * 1000 * np.asarray(z))
    focus = np.array([b.focus for b in beams])
    quartic = np.array([b.quartic for b in beams])
    phase = (q * A*A * (1 - z*focus))[:, None]*x**2 + quartic[:, None]*x**4
    pupil = A*weight*x*np.exp(1j*phase)/np.sqrt(np.pi)
    axis_power = abs(pupil.sum(axis=1))**2
    return x, 2*q*A, pupil, axis_power


def first_crossings(beams, z, estimated_diameter, n_image):
    """Refine the existing simulator's half-maximum bracket by bisection."""
    x, alpha, pupil, axis_power = prepare(beams, z)
    radius = np.asarray(estimated_diameter)/2
    step = (A+6*WAVELENGTH*1000*z/(2*A))/(n_image-1)
    lo, hi = np.maximum(0,radius-step), radius+step

    def ratio(r):
        field = np.sum(sim.j0((alpha*r)[:, None]*x)*pupil, axis=1)
        return abs(field)**2/axis_power

    if np.any(ratio(lo) < .5) or np.any(ratio(hi) > .5):
        raise RuntimeError("A half-maximum crossing fell outside its bracket.")
    for _ in range(30):
        mid = (lo+hi)/2
        left_of_edge = ratio(mid) >= .5
        lo = np.where(left_of_edge, mid, lo)
        hi = np.where(left_of_edge, hi, mid)
    return (lo+hi)*1000   # full diameter in millimetres


def run():
    z = np.linspace(1,10,361)
    distances = np.repeat(z,2)
    two = [REF,MASK]
    rough, power, centered = sim.evaluate(two, z, 96, 501, 24)
    width = first_crossings(two*len(z), distances, rough.ravel(), 501).reshape(-1,2)
    power *= 100
    if not centered.all() or not np.all(np.argmax(width, axis=0)==360) or not np.all(np.argmin(power, axis=0)==360):
        raise RuntimeError("Expected both designs to be centered and limited by 10 km.")
    if np.max(abs(width[-1]-[274.39839,273.94233])) > .0005 or np.max(abs(power[-1]-[1.378319,1.360031])) > .000003:
        raise RuntimeError("Mismatch with the prior phase-mask report.")
    width_gain = width[:,0]-width[:,1]
    print(f"Full link checked: delta FWHM {width_gain.min():.6f} to {width_gain.max():.6f} mm; "
          f"10 km gain {width_gain[-1]:.6f} mm; powers at 10 km {power[-1].tolist()}", flush=True)

    trial = [test.beam(f/40, c/8) for f in range(-32,49) for c in range(-40,41)]
    relevant = [b for b,p in zip(trial,test.far_core(trial)) if p >= .01345]
    sweep_points = []
    coarse_z = np.linspace(1,10,37)
    for start in range(0,len(relevant),96):
        group = relevant[start:start+96]
        diameters, powers, centered = sim.evaluate(group,coarse_z,72,481,18)
        ok = centered.all(axis=0)
        selected = np.flatnonzero(ok)
        worst_idx = np.argmax(diameters[:,ok], axis=0)
        worst = first_crossings([group[i] for i in selected],coarse_z[worst_idx],
                                diameters[worst_idx,selected],481)
        sweep_points.extend(zip(100*powers[:,ok].min(axis=0), width[-1,0]-worst))
    scatter = np.array(sweep_points)
    r_mm = np.linspace(136.5,137.7,241)
    x, alpha, pupil, axis_power = prepare(two, np.full(2,10.0),192)
    curves = np.array([100*abs(sim.j0(a*r_mm[:,None]/1000*x)@p)**2/p0
                       for a,p,p0 in zip(alpha,pupil,axis_power)]).T
    print(f"Centered sweep points {len(scatter)}; power range {scatter[:,0].min():.5f} to {scatter[:,0].max():.5f}%; "
          f"width gain range {scatter[:,1].min():.5f} to {scatter[:,1].max():.5f} mm", flush=True)
    print(f"Power at 9.5 km {power[z.searchsorted(9.5)].tolist()}; zoom curves {curves.min():.4f} to {curves.max():.4f}%",
          flush=True)
    np.savez(HERE / "phase-mask-effect-data.npz", z=z,width=width,power=power,scatter=scatter,
             r_mm=r_mm, curves=curves)


if __name__ == "__main__":
    run()
