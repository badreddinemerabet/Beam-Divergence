# Step 4: Fresnel simulator and checks

The simulator propagates a circularly symmetric Gaussian with a flat launch wavefront at 4 µm. It uses the radial Fresnel integral, including the zero-order Bessel kernel, and composite Simpson quadrature. FWHM is the diameter of the first half-maximum crossing of the central spot. Arrival radius is the distance from the axis to the first point where intensity falls to 1/e² (13.5%) of its on-axis value. Core power is integrated within a radius of 2 cm.

The launch waist radius is 5 cm in both cases. A 60 cm numerical pupil diameter captures effectively all of the Gaussian and is used for the analytical check. The illustrative 15 cm hard aperture clips 1.11% of the incident power. Its core-power column is normalized to power after the aperture. The final column uses power before the aperture.

| Distance (km) | Gaussian formula FWHM (cm) | Fresnel FWHM (cm) | Gaussian formula core (%) | Fresnel core (%) | 15 cm aperture FWHM (cm) | 15 cm aperture core, launched (%) | 15 cm aperture core, incident (%) | Gaussian formula arrival radius (cm) | Fresnel arrival radius (cm) | 15 cm aperture arrival radius (cm) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 6.607 | 6.607 | 22.438 | 22.438 | 6.433 | 23.576 | 23.314 | 5.611 | 5.611 | 5.266 |
| 2 | 8.403 | 8.403 | 14.534 | 14.534 | 7.450 | 16.347 | 16.165 | 7.137 | 7.137 | 6.572 |
| 3 | 10.750 | 10.750 | 9.151 | 9.151 | 10.650 | 9.163 | 9.061 | 9.130 | 9.130 | 8.984 |
| 4 | 13.360 | 13.360 | 6.024 | 6.024 | 13.995 | 5.601 | 5.539 | 11.347 | 11.347 | 11.658 |
| 5 | 16.106 | 16.106 | 4.185 | 4.185 | 17.382 | 3.726 | 3.685 | 13.679 | 13.679 | 14.402 |
| 6 | 18.928 | 18.928 | 3.048 | 3.048 | 20.788 | 2.643 | 2.614 | 16.076 | 16.076 | 17.177 |
| 7 | 21.798 | 21.798 | 2.307 | 2.307 | 24.204 | 1.967 | 1.945 | 18.513 | 18.513 | 19.967 |
| 8 | 24.698 | 24.698 | 1.802 | 1.802 | 27.626 | 1.518 | 1.501 | 20.976 | 20.976 | 22.766 |
| 9 | 27.619 | 27.619 | 1.443 | 1.443 | 31.052 | 1.206 | 1.193 | 23.457 | 23.457 | 25.571 |
| 10 | 30.555 | 30.555 | 1.181 | 1.181 | 34.480 | 0.981 | 0.970 | 25.951 | 25.951 | 28.380 |

## Validation

All reported errors are the maximum over the ten distances, except the Bessel-kernel check.

- Arrival radius: relative error against the analytical Gaussian 1.36E-009, relative change under final aperture grid refinement 3.87E-011.

- Analytical Gaussian comparison: FWHM relative error 9.07E-010, core-power relative error 3.23E-010.
- Aperture grid refinement, 256 to 512 pupil intervals: FWHM relative change 3.45E-009, core-power relative change 7.59E-010.
- Aperture grid refinement, 512 to 1024 pupil intervals: FWHM relative change 2.17E-010, core-power relative change 4.74E-011. Core integration intervals also doubled at each refinement.
- Bessel kernel compared with independent angular quadrature: maximum absolute error 2.96E-011.
- Validation status: PASS. The thresholds are 1e-5 relative for the analytical comparison and final grid refinement, and 1e-7 absolute for the kernel.

## Run again

From this folder, run `pwsh -NoProfile -File ./fresnel-simulator.ps1`. The script updates this report. It uses PowerShell and .NET without Python dependencies.

The radial model covers centered circular pupils and axisymmetric launch profiles. It can be extended to radial phase masks, Bessel–Gaussian beams, and circular Airy beams. A conventional Airy beam that bends sideways requires a two-dimensional model.
