# Step 9: Encircled power and the 50% power diameter

The quartic mask reduced FWHM in Step 7. Its 50% power diameter is larger at every sampled distance in this comparison.

Both beams are 4 µm uniform top-hat fields clipped by the same 15 cm diameter pupil. The reference uses a fixed 10 km focus. The mask uses reciprocal focus −0.225 km⁻¹ and a quartic coefficient of −1.175 rad at the rim. The simulation compares equal launched power after the transmitter pupil, with ideal alignment and diffraction only.

Encircled power is the fraction of launched power inside a disk centered on the beam axis. D₅₀ is twice the disk radius at which that fraction first reaches 50%. The calculation normalizes to the full launch power and integrates the radial Fresnel irradiance with the annular area weight 2πr. Power outside the plotted radius remains part of the launch total.

![Encircled power and D50 comparison](encircled-power-and-d50.png)

| Distance (km) | Focus-only D₅₀ (cm) | Mask D₅₀ (cm) | Increase with mask (mm) |
| ---: | ---: | ---: | ---: |
| 1 | 7.946 | 8.446 | +5.00 |
| 2 | 7.109 | 7.989 | +8.80 |
| 3 | 9.163 | 9.677 | +5.14 |
| 4 | 11.729 | 12.168 | +4.39 |
| 5 | 14.437 | 14.840 | +4.04 |
| 6 | 17.207 | 17.587 | +3.80 |
| 7 | 20.011 | 20.373 | +3.61 |
| 8 | 22.837 | 23.181 | +3.45 |
| 9 | 25.676 | 26.005 | +3.29 |
| 10 | 28.524 | 28.839 | +3.14 |

The largest sampled D₅₀ is **28.52 cm** with ordinary focus at 10 km and **28.84 cm** with the mask at 10 km. The biggest gap at the same distance is **17.81 mm** at 1.55 km.

The 2 cm receiver falls inside the region where the ordinary focus collects more power at all three plotted distances. The curves can cross at larger disk radii because the phase mask redistributes light among the rings.

## Numerical checks

- Computed D₅₀ at all 361 points spaced by 25 m. On a 500 m subset plus the extrema of the diameter and its change, increasing pupil quadrature from 96 to 160 nodes and halving the radius-grid spacing changed D₅₀ by at most 0.000161 mm and encircled power by at most 0.000030 percentage points.
- The focus-only 10 km curve matches the analytic Airy encircled-power result within 0.000041 percentage points.
- Core power for the 2 cm receiver at 1, 5, and 10 km matches Step 7 within 0.000028 percentage points.

Run `python encircled-power.py` alongside the existing simulator scripts with NumPy and Matplotlib to reproduce this report and figure.
