# Step 15: Retuned two-plate shaper for 100 km

The design minimizes D₅₀ among tested remappers while retaining at least 99% of the original two-plate receiver power. Wavelength is 4 µm, both field aperture diameters are 30 cm, and both designs use ordinary focus at 100 km and equal incident Gaussian power. D₅₀, D₈₀ and D₉₀ enclose 50%, 80% and 90% of the power launched after the exit stop.

| Design | D₅₀ (m) | D₈₀ (m) | D₉₀ (m) | Receiver power (mW/incident W) |
| --- | ---: | ---: | ---: | ---: |
| Tuned Gaussian | 1.47609 | 2.20943 | 2.62833 | 25.12231 |
| Original plates | 1.42657 | 2.38794 | 5.04259 | 30.54052 |
| New plates | 1.41593 | 2.21475 | 4.10503 | 30.30966 |

Relative to the original plates, D₅₀ changes by -0.746%, D₈₀ by -7.253%, D₉₀ by -18.593% and receiver power by -0.756%. The new plates collect 20.65% more power than the tuned Gaussian.

The first plate has a clear radius of 27.75 mm, followed by a 45 cm gap and a 15 mm radius exit stop. The target field is exp(−0.380 u²), with u normalized to 1.002 times the exit stop radius. The second plate corrects the propagated wavefront. A 10× pupil relay and ordinary focusing produce the final launch field. The phase tables are unwrapped optical prescriptions for 4 µm.

The discrete sweep tested 162 combinations of first plate radius, spacing, taper and target radius. Both phase tables were simulated with interpolation, and the final result was checked at two quadrature resolutions. The reference reproduced Step 14. This is a diffraction-only design calculation with clipping and spill, and excludes material loss, phase fabrication errors, relay aberrations, pointing and atmosphere.

![Retuned phase shaper comparison](retuned-phase-shaper-100km.png)

Reproduce with `python improve-phase-shaper-100km.py` alongside the earlier scripts and plate data.
