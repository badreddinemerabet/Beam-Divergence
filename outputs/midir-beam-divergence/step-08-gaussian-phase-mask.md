# Step 8: The same phase mask on a Gaussian beam

The input is a 4 µm Gaussian with a 5 cm launch envelope radius clipped by a 15 cm diameter transmitter. The receiver is a fixed 2 cm radius disk. All four cases use the same launch amplitude and power. The simulation assumes perfect alignment and diffraction-only propagation.

The transferred mask uses the original Step 7 coefficients without retuning: reciprocal focus −0.225 km⁻¹ and quartic phase −1.175 rad at the edge. The quadratic term alone is included to distinguish the quartic correction from changing focus.

| Gaussian launch phase | Largest FWHM (cm) | Lowest core power (%) | Peak centered at all samples? |
| --- | ---: | ---: | --- |
| Flat wavefront | 34.4803 | 0.98124 | Yes |
| 10 km focus | 34.3891 | 0.99392 | Yes |
| Quadratic term alone | 35.4394 | 0.86747 | Yes |
| Transferred quartic mask | 34.3860 | 0.97527 | Yes |

| Distance (km) | Flat FWHM (cm) | Flat core (%) | 10 km focus FWHM (cm) | 10 km focus core (%) | Quadratic only FWHM (cm) | Quadratic only core (%) | Mask FWHM (cm) | Mask core (%) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 6.4333 | 23.57578 | 5.3560 | 28.08822 | 8.6677 | 15.93136 | 6.9108 | 21.25795 |
| 2 | 7.4501 | 16.34664 | 7.2127 | 18.28975 | 8.5350 | 11.59947 | 7.3062 | 16.08580 |
| 3 | 10.6499 | 9.16329 | 10.4718 | 9.84800 | 11.4595 | 7.09006 | 10.5246 | 9.08612 |
| 4 | 13.9948 | 5.60113 | 13.8388 | 5.89485 | 14.7634 | 4.54166 | 13.8775 | 5.56272 |
| 5 | 17.3821 | 3.72638 | 17.2402 | 3.87229 | 18.1590 | 3.10925 | 17.2700 | 3.70261 |
| 6 | 20.7881 | 2.64300 | 20.6577 | 2.72323 | 21.5907 | 2.24807 | 20.6802 | 2.62661 |
| 7 | 24.2040 | 1.96673 | 24.0841 | 2.01413 | 25.0409 | 1.69604 | 24.0999 | 1.95467 |
| 8 | 27.6261 | 1.51831 | 27.5158 | 1.54781 | 28.5013 | 1.32295 | 27.5252 | 1.50905 |
| 9 | 31.0519 | 1.20649 | 30.9513 | 1.22557 | 31.9682 | 1.05975 | 30.9544 | 1.19915 |
| 10 | 34.4803 | 0.98124 | 34.3891 | 0.99392 | 35.4394 | 0.86747 | 34.3860 | 0.97527 |

Metrics use a 50 m distance grid. Refining the pupil, radial, and core quadrature on a 500 m subset changed FWHM by at most 0.00022 cm and core power by at most 0.000000 percentage points. The flat Gaussian result also reproduced the previous 10 km benchmark.

For a profile with an off-axis maximum, the reported FWHM is the first crossing relative to the on-axis intensity.
