# Step 7: First phase mask

Phase-only simulation at 4 µm with uniform amplitude across the full 15 cm transmitter. The receiver is a fixed on-axis disk of radius 2 cm. No pointing error, turbulence, or shaping losses are modeled.

Launch phase is −π r²/(λ f) + c(r/a)⁴, where a = 7.5 cm, f is signed focal distance, and c is the quartic phase in radians at the aperture edge. Each phase is held fixed from 1 to 10 km.

Goal: minimize the largest FWHM while retaining at least 1.36% of launched power in the receiver at each sampled distance. The axis must be a local maximum and no sampled off-axis point may exceed its intensity by more than 0.01%.

Screened 6561 unique settings over reciprocal focus −0.8 to 1.2 km⁻¹ and quartic phase −5 to +5 rad. 137 passed the far-end power screen and 137 passed the full 250 m scan. Then searched around the strongest settings and checked the final shortlist at 25 m intervals, using finer pupil and receiver quadrature. These are sampled results, not a global optimum certificate.

| Design | Focus distance (km) | Quartic phase at edge (rad) | Largest FWHM (cm) | Lowest core power (%) | Distance of largest width (km) | Distance of lowest power (km) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 km reference | 10.0000 | +0.0000 | 27.439839 | 1.378319 | 10.000 | 10.000 |
| Focus-only control | 10.0000 | +0.0000 | 27.439839 | 1.378319 | 10.000 | 10.000 |
| Quartic candidate | -4.4444 | -1.1750 | 27.394233 | 1.360031 | 10.000 | 10.000 |

Width improvement over the focus-only control: 0.045607 cm (0.1662%).

## Radial checks at 1, 5, and 10 km

Outer peak is the largest sampled intensity beyond the first radial minimum, relative to the on-axis intensity.

| Design | Distance (km) | FWHM (cm) | Core power (%) | Outer peak (% of on-axis intensity) |
| --- | ---: | ---: | ---: | ---: |
| 10 km reference | 1 | 3.06440 | 17.38375 | 39.718 |
| 10 km reference | 5 | 13.72632 | 5.31265 | 1.885 |
| 10 km reference | 10 | 27.43984 | 1.37832 | 1.750 |
| Focus-only control | 1 | 3.06440 | 17.38375 | 39.718 |
| Focus-only control | 5 | 13.72632 | 5.31265 | 1.885 |
| Focus-only control | 10 | 27.43984 | 1.37832 | 1.750 |
| Quartic candidate | 1 | 2.78823 | 12.62673 | 53.952 |
| Quartic candidate | 5 | 13.66823 | 5.14094 | 2.503 |
| Quartic candidate | 10 | 27.39423 | 1.36003 | 1.977 |

Reproduce with `python test-phase-mask.py` alongside `tune-beams.py` using NumPy and Pillow.
