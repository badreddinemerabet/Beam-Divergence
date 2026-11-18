# Step 11: Beam design at 400 km

4 µm, aligned scalar Fresnel propagation, 2 cm receiver radius, and equal launched power. The launch phase includes the quadratic phase for 400 km. This is a diffraction study.

| Design at 15 cm | D₅₀ (m) | Received µW per W launched | Change in D₅₀ |
| --- | ---: | ---: | ---: |
| Focused top-hat | 11.40975 | 8.67442 | +0.000% |
| Best sampled Gaussian, g=0.35 | 11.32591 | 8.58694 | -0.735% |
| Focused annulus, inner radius 0.4a | 14.38443 | 7.26553 | +26.071% |
| Minimum D₅₀ amplitude | 11.32588 | 8.58906 | -0.735% |
| Power-weighted amplitude | 11.33491 | 8.63633 | -0.656% |

The Gaussian amplitude is exp[−g(r/a)²], where a is the pupil radius. The optimized amplitude comes from the leading eigenvector of the radial Fresnel disk operator. The power-weighted design adds 0.25 times the receiver operator divided by the focused top-hat receiver power. Its pupil amplitude at r/a = 0, 0.25, 0.5, 0.75, 1, relative to the center, is 1.0000, 0.9857, 0.9441, 0.8785, 0.7945.

For a centered observation disk the pupil-plane power kernel is proportional to J₁(t)/t, with t bounded by twice the observation disk's normalized radius. The kernel is positive throughout the pupil at the reference D₅₀ and at the 2 cm receiver. Therefore, for a fixed launch amplitude, matching the quadratic phase maximizes the disk power at both radii. With uniform illumination, a further phase-only correction cannot decrease D₅₀ or increase receiver power. The positive kernel also makes the top mode real, positive, and rotationally symmetric, so radial quadrature suffices for the unconstrained D₅₀ benchmark.

Changing amplitude can reduce D₅₀ at the cost of receiver power. The table compares equal power after shaping. An absorbing mask would incur additional loss from the original source.

| Transmitter diameter (cm) | Focused top-hat D₅₀ (m) | Received µW per W launched |
| ---: | ---: | ---: |
| 15 | 11.4098 | 8.6744 |
| 20 | 8.5573 | 15.4211 |
| 30 | 5.7049 | 34.6972 |
| 40 | 4.2787 | 61.6831 |
| 60 | 2.8524 | 138.7817 |

## A first design to try with the Gaussian source

Use a beam expander with the 15 cm clear aperture and ordinary 400 km focus. With the ideal 5 cm Gaussian radius at the pupil as a reference, the optimized Gaussian radius at the transmitter pupil is **6.69 cm** (1/e² intensity). The simulated receiver gets **7.066 µW per watt before clipping**, up from 6.171 µW for the 5 cm radius, a 14.5% gain before additional optical losses. D₅₀ decreases from **13.120 m to 11.808 m**. Both Gaussian runs use the same aperture, ordinary focusing, and equal source power before clipping.

A lossless Gaussian-to-uniform pupil remapper could add at most about 0.89 dB over this tuned Gaussian for receiver power. It must transmit about 81.5% of source power to break even in the ideal model. This study assumes a clean Gaussian and equal power at the stated reference plane. The expander setting should be checked against the measured source field. For a much larger reduction in diameter, use the aperture sweep above. All results assume an unobstructed, perfectly aligned path and exclude atmospheric losses.

Gaussian-to-uniform field mapping has been demonstrated with two aspheric surfaces. [Hoffnagle and Jefferson](https://pubmed.ncbi.nlm.nih.gov/18354545/).

| Gaussian pupil radius (cm) | D₅₀ (m) | Receiver µW per W before clipping |
| ---: | ---: | ---: |
| 5.00 | 13.120 | 6.171 |
| 6.69 | 11.808 | 7.066 |
| 7.50 | 11.585 | 6.932 |
| 8.00 | 11.501 | 6.750 |
| 9.00 | 11.403 | 6.262 |

For a diffraction-only bench test at 4 µm, scaling all transverse dimensions by 0.005 and the range by its square maps 400 km to 10 m. The corresponding pupils are 0.75 mm at the transmitter and 0.20 mm at the receiver, both diameters. The 5.00 cm and 6.69 cm Gaussian radii map to 0.250 mm and about 0.335 mm. Record incident power before clipping, camera encircled power, and power in the receiver disk.


The results reproduced the analytic Airy D₅₀ and stayed below the receiver power bound. The 52- and 80-node quadratures agreed within 1e-8 m in D₅₀ and 1e-12 in received fraction on the optimization curve. Run `python phase-design-400km.py` alongside the existing simulator with NumPy, Pillow and Matplotlib.

Prior art: [Dhara et al., optimum transmission between circular apertures](https://doi.org/10.1364/JOSAA.604132).
