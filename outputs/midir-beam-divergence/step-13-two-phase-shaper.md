# Step 13: Two-plate phase shaper at 400 km

The first plate uses a radial power-conserving ray map to move light outward. A Fresnel calculation gives the field at the second plate, whose phase cancels the computed wavefront error across the exit pupil. An ideal 10× pupil relay images this pupil onto the 30 cm transmitter. Ordinary quadratic focusing is included in the 400 km propagation model.

The reference uses the same incident Gaussian, the same transmitter and receiver apertures, and ordinary focusing. Both cases use power measured upstream of any stops. The model accounts for entrance truncation and exit spill, and assumes ideal continuous thin phase plates and an ideal relay.

| Design | Launch fraction (%) | D₅₀ at 400 km (m) | Received per incident watt (mW) |
| --- | ---: | ---: | ---: |
| Tuned Gaussian | 91.896 | 5.9044 | 1.58852 |
| Two phase plates | 99.438 | 5.7063 | 1.93684 |

The candidate reduces D₅₀ by **3.35%** and raises receiver power by **21.93%** before extra optical losses. Its additional loss budget relative to the baseline is **17.98%** or **0.86 dB**.

![Two-plate shaper](two-phase-shaper-400km.png)

The incident Gaussian radius is 13.382 mm (1/e² intensity). The first plate clear radius is 23.25 mm and the second stop radius is 15.00 mm. The plate separation is 0.45 m. The ray-map target field is proportional to exp[−0.00u²] with u measured in units of the mapped radius, 1.000 times the exit stop radius. The exit field used to compute performance comes from wave propagation between the plates. The included radial tables give continuous phase and optical path difference. They are design prescriptions, with material, coatings, surface conversion, tolerances, and hardware validation still to be specified.

The sweep used 80 combinations of plate separation, target taper and edge margin. Final selection maximized received power among trials with at least 3% narrower D₅₀ and improved reception. The final result was verified on finer quadratures, with the exported phase profiles interpolated between samples, and against the original Gaussian aperture sweep. Atmospheric loss, pointing, and turbulence are excluded.

Two-surface Gaussian pupil remapping is established optics. [Hoffnagle and Jefferson](https://doi.org/10.1364/AO.39.005488).

Run `python two-phase-shaper.py` alongside the other project scripts with NumPy, Pillow and Matplotlib.
