# Step 5: 2D Fresnel comparison

All runs use 4 µm, a 15 cm diameter circular pupil, equal launched power after clipping, and aligned free-space propagation at 1–10 km. The receiver is a fixed, on-axis disk of radius 2 cm. Launch profiles are representative examples without optimization or modeled shaping losses.

- Gaussian, LG(p=0, l=+1), and HG(m=1, n=0) use the same 5 cm Gaussian envelope radius. LG includes its vortex phase and HG includes its sign change.
- The finite-energy Airy field is Ai(sx) Ai(sy) exp[0.12(sx+sy)], with s = coordinate/1.8 cm − 0.90, so the launch main lobe is approximately centered.
- The circular top-hat has uniform amplitude and phase inside the pupil.

FWHM and the 1/e² half-widths are x/y cuts through a brightest sampled point and use the first threshold crossing on each side. For a ring or multiple lobes these describe local cuts, and some cuts can span multiple lobes. Peak offset is the distance from that point to the fixed receiver axis. The receiver disk does not follow the peak.

| Beam | Distance (km) | FWHM x / y (cm) | 1/e² half-width x / y (cm) | Peak offset (cm) | Power in fixed core (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gaussian | 1 | 6.43 / 6.43 | 5.27 / 5.27 | 0.00 | 23.575 |
| Gaussian | 2 | 7.45 / 7.45 | 6.57 / 6.57 | 0.00 | 16.346 |
| Gaussian | 3 | 10.65 / 10.65 | 8.99 / 8.99 | 0.00 | 9.163 |
| Gaussian | 4 | 14.00 / 14.00 | 11.66 / 11.66 | 0.00 | 5.601 |
| Gaussian | 5 | 17.38 / 17.38 | 14.40 / 14.40 | 0.00 | 3.726 |
| Gaussian | 6 | 20.79 / 20.79 | 17.18 / 17.18 | 0.00 | 2.643 |
| Gaussian | 7 | 24.20 / 24.20 | 19.97 / 19.97 | 0.00 | 1.967 |
| Gaussian | 8 | 27.63 / 27.63 | 22.77 / 22.77 | 0.00 | 1.518 |
| Gaussian | 9 | 31.05 / 31.05 | 25.57 / 25.57 | 0.00 | 1.206 |
| Gaussian | 10 | 34.48 / 34.48 | 28.38 / 28.38 | 0.00 | 0.981 |
| LG (p=0, l=1) | 1 | 10.55 / 4.86 | 7.58 / 3.86 | 2.96 | 5.323 |
| LG (p=0, l=1) | 2 | 13.04 / 13.75 | 9.97 / 10.21 | 4.56 | 1.403 |
| LG (p=0, l=1) | 3 | 18.48 / 20.02 | 12.65 / 13.22 | 6.76 | 0.356 |
| LG (p=0, l=1) | 4 | 25.40 / 25.40 | 16.69 / 16.69 | 8.97 | 0.123 |
| LG (p=0, l=1) | 5 | 30.70 / 32.44 | 20.25 / 20.92 | 11.21 | 0.052 |
| LG (p=0, l=1) | 6 | 34.05 / 16.07 | 23.12 / 25.88 | 13.42 | 0.026 |
| LG (p=0, l=1) | 7 | 43.06 / 45.00 | 28.14 / 28.89 | 15.65 | 0.014 |
| LG (p=0, l=1) | 8 | 46.19 / 23.09 | 30.96 / 34.00 | 17.88 | 0.008 |
| LG (p=0, l=1) | 9 | 56.28 / 56.77 | 36.42 / 36.61 | 20.12 | 0.005 |
| LG (p=0, l=1) | 10 | 59.03 / 66.31 | 39.09 / 41.91 | 22.35 | 0.003 |
| HG (m=1, n=0) | 1 | 4.81 / 5.70 | 3.78 / 5.12 | 2.93 | 5.323 |
| HG (m=1, n=0) | 2 | 5.22 / 7.55 | 4.77 / 6.45 | 4.61 | 1.403 |
| HG (m=1, n=0) | 3 | 7.46 / 11.11 | 6.11 / 9.25 | 6.68 | 0.356 |
| HG (m=1, n=0) | 4 | 9.81 / 14.71 | 7.88 / 12.16 | 9.03 | 0.123 |
| HG (m=1, n=0) | 5 | 12.19 / 18.36 | 9.72 / 15.13 | 11.08 | 0.052 |
| HG (m=1, n=0) | 6 | 14.58 / 21.96 | 11.59 / 18.06 | 13.57 | 0.026 |
| HG (m=1, n=0) | 7 | 16.98 / 25.66 | 13.47 / 21.09 | 15.48 | 0.014 |
| HG (m=1, n=0) | 8 | 19.38 / 29.29 | 15.35 / 24.05 | 17.82 | 0.008 |
| HG (m=1, n=0) | 9 | 21.79 / 32.90 | 17.24 / 27.00 | 20.25 | 0.005 |
| HG (m=1, n=0) | 10 | 24.19 / 36.59 | 19.14 / 30.03 | 22.25 | 0.003 |
| Airy (2D) | 1 | 3.72 / 3.72 | 5.81 / 5.81 | 3.01 | 9.060 |
| Airy (2D) | 2 | 8.10 / 8.10 | 13.56 / 13.56 | 7.37 | 1.635 |
| Airy (2D) | 3 | 18.88 / 18.88 | 20.98 / 20.98 | 11.67 | 0.934 |
| Airy (2D) | 4 | 28.74 / 28.74 | 28.50 / 28.50 | 15.88 | 0.591 |
| Airy (2D) | 5 | 38.69 / 38.69 | 36.10 / 36.10 | 20.21 | 0.401 |
| Airy (2D) | 6 | 49.59 / 49.59 | 43.71 / 43.71 | 24.95 | 0.288 |
| Airy (2D) | 7 | 61.39 / 61.39 | 51.41 / 51.41 | 29.00 | 0.216 |
| Airy (2D) | 8 | 73.39 / 73.39 | 59.05 / 59.05 | 33.80 | 0.167 |
| Airy (2D) | 9 | 85.04 / 85.04 | 66.74 / 66.74 | 38.18 | 0.133 |
| Airy (2D) | 10 | 96.42 / 96.42 | 74.43 / 74.43 | 42.70 | 0.109 |
| Top-hat | 1 | 8.15 / 8.15 | 6.99 / 6.99 | 0.00 | 11.702 |
| Top-hat | 2 | 5.57 / 5.57 | 4.75 / 4.75 | 0.00 | 19.139 |
| Top-hat | 3 | 8.28 / 8.28 | 6.76 / 6.76 | 0.00 | 11.881 |
| Top-hat | 4 | 11.01 / 11.01 | 8.90 / 8.90 | 0.00 | 7.496 |
| Top-hat | 5 | 13.75 / 13.75 | 11.06 / 11.06 | 0.00 | 5.058 |
| Top-hat | 6 | 16.49 / 16.49 | 13.24 / 13.24 | 0.00 | 3.614 |
| Top-hat | 7 | 19.23 / 19.23 | 15.42 / 15.42 | 0.00 | 2.701 |
| Top-hat | 8 | 21.97 / 21.97 | 17.61 / 17.61 | 0.00 | 2.091 |
| Top-hat | 9 | 24.71 / 24.71 | 19.79 / 19.79 | 0.00 | 1.665 |
| Top-hat | 10 | 27.45 / 27.45 | 21.98 / 21.98 | 0.00 | 1.356 |

## Numerical checks

- Against the independent radial Gaussian model, maximum core-power difference 0.0006 percentage points and maximum x-width relative error 0.015%.
- Refining the launch grid from 112² to 224², the image grid from 181² to 281², and the core grid from 48² to 80² changed core power by at most 0.0032 percentage points and sampled peak offset by at most 0.75 cm. Local width cuts and peak offsets can vary with the sampling of tied maxima.
- LG and HG retained the expected on-axis null. Validation status: PASS.

Run again with pwsh -NoProfile -File ./fresnel-beam-comparison.ps1 from this folder.

Airy launch reference: [Siviloglou and Christodoulides, Optics Letters 32, 979–981](https://opg.optica.org/ol/abstract.cfm?uri=ol-32-8-979).

