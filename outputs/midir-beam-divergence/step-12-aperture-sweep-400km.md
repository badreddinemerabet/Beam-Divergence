# Step 12: Transmitter and receiver aperture sweep

Wavelength 4 µm, range 400 km, centered circular apertures, ordinary quadratic focus, and diffraction only. Both sizes below are diameters. The Gaussian uses a 1/e² intensity radius of 0.4461 times the transmitter diameter, a practical starting fill near the small-receiver power optimum. Gaussian power includes clipping and is referenced to the entire incident Gaussian. The uniform-pupil columns use power already launched. The same nominal upstream power is available to both if the uniform feed is lossless.

![Aperture sizing at 400 km](aperture-sweep-400km.png)

| Tx diameter (cm) | Rx diameter (cm) | Uniform D₅₀ (m) | Uniform received (% launched) | Gaussian D₅₀ (m) | Gaussian received (% incident, clipping included) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | 4 | 11.410 | 0.000867442 | 11.809 | 0.000706557 |
| 15 | 30 | 11.410 | 0.0487819 | 11.809 | 0.0397363 |
| 30 | 4 | 5.705 | 0.00346972 | 5.904 | 0.0028262 |
| 30 | 30 | 5.705 | 0.194985 | 5.904 | 0.158852 |
| 30 | 50 | 5.705 | 0.540686 | 5.904 | 0.440648 |
| 50 | 30 | 3.423 | 0.540686 | 3.543 | 0.440648 |
| 50 | 50 | 3.423 | 1.49469 | 3.543 | 1.21934 |
| 60 | 40 | 2.852 | 1.37832 | 2.952 | 1.12427 |
| 100 | 100 | 1.711 | 21.379 | 1.771 | 17.8458 |
| 150 | 150 | 1.141 | 68.1224 | 1.181 | 62.5116 |

For example, a 30 cm transmitter and 30 cm receiver give a D₅₀ of 5.705 m for uniform illumination. At 30 cm transmit diameter the Gaussian starting radius is about 13.38 cm. A 50 cm transmitter and 50 cm receiver give a uniform-pupil D₅₀ of 3.423 m and a Gaussian starting radius of about 22.30 cm. The Gaussian D₅₀ values are about 5.90 m and 3.54 m for the two pairs. Swapping 30/50 cm to 50/30 cm preserves centered collection at the same fill ratio and narrows the beam because the transmitting pupil is larger.

| Desired uniform-pupil capture | Equal transmitter and receiver diameters (cm) |
| ---: | ---: |
| 0.1% | 25.38 |
| 1% | 45.19 |
| 10% | 81.32 |
| 50% | 130.82 |

## Full sweep, uniform-pupil capture as percent of launched power

| Tx diameter (cm) / Rx diameter (cm) | 4 | 10 | 20 | 30 | 40 | 50 | 60 | 80 | 100 | 150 | 200 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | 0.00086744 | 0.0054214 | 0.021684 | 0.048782 | 0.086707 | 0.13545 | 0.19498 | 0.34638 | 0.54069 | 1.2124 | 2.1452 |
| 20 | 0.0015421 | 0.0096378 | 0.038546 | 0.086707 | 0.15409 | 0.24067 | 0.34638 | 0.61495 | 0.9592 | 2.1452 | 3.7818 |
| 30 | 0.0034697 | 0.021684 | 0.086707 | 0.19498 | 0.34638 | 0.54069 | 0.77766 | 1.3783 | 2.1452 | 4.7619 | 8.3072 |
| 40 | 0.0061683 | 0.038546 | 0.15409 | 0.34638 | 0.61495 | 0.9592 | 1.3783 | 2.4372 | 3.7818 | 8.3072 | 14.282 |
| 50 | 0.0096378 | 0.060221 | 0.24067 | 0.54069 | 0.9592 | 1.4947 | 2.1452 | 3.7818 | 5.8455 | 12.669 | 21.379 |
| 60 | 0.013878 | 0.086707 | 0.34638 | 0.77766 | 1.3783 | 2.1452 | 3.0745 | 5.3999 | 8.3072 | 17.713 | 29.225 |
| 80 | 0.024671 | 0.15409 | 0.61495 | 1.3783 | 2.4372 | 3.7818 | 5.3999 | 9.3957 | 14.282 | 29.225 | 45.593 |
| 100 | 0.038546 | 0.24067 | 0.9592 | 2.1452 | 3.7818 | 5.8455 | 8.3072 | 14.282 | 21.379 | 41.535 | 60.496 |
| 150 | 0.086707 | 0.54069 | 2.1452 | 4.7619 | 8.3072 | 12.669 | 17.713 | 29.225 | 41.535 | 68.122 | 81.292 |
| 200 | 0.15409 | 0.9592 | 3.7818 | 8.3072 | 14.282 | 21.379 | 29.225 | 45.593 | 60.496 | 81.292 | 83.781 |

## Model and validation

The uniform-pupil calculation uses the full Airy encircled power 1 − J₀(c)² − J₁(c)², where c = π Dₜ Dᵣ / (2λz). The Gaussian uses a radial Fresnel integral and finite receiver disk. The original 15 cm / 4 cm result and analytic half-power diameter were reproduced. Gaussian quadrature was refined from 60 to 100 nodes and checked against the independent 15/4 cm Gaussian result and transmitted-power limit.

## First bench build

Start with the 30/30 cm equivalent. At 4 µm, scaling transverse dimensions by 0.005 and distance by its square maps the 400 km geometry to a 10 m bench.

| Equivalent Tx/Rx | Bench Tx and Rx stop diameters | Gaussian radius at Tx | Predicted bench Gaussian D₅₀ | Received per mW incident |
| --- | ---: | ---: | ---: | ---: |
| 30/30 cm | 1.50 mm each | 0.669 mm | 29.5 mm | 1.59 µW |
| 50/50 cm | 2.50 mm each | 1.115 mm | 17.7 mm | 12.19 µW |

1. Measure the pupil intensity and adjust the expander to the target 1/e² radius. Set the launch curvature for 10 m or measure the actual wavefront and use it in the Fresnel calculation.
2. Measure power before the transmitter stop and just after it. At 10 m, center the receiver stop on the beam and record dark-subtracted power through it with a calibrated detector. Account for any collection optics between the stop and detector.
3. Sweep a larger iris at the same plane or integrate calibrated beam profiles to find D₅₀. Use an independent total-power reference so the camera crop does not set the denominator.
4. Repeat the 30/30 cm measurement before switching to 50/50 cm. Report both receiver power per incident watt and per launched watt.

These are scaled bench parameters. Atmospheric extinction, turbulence, pointing, hardware losses, and field link feasibility are outside the simulation.

Run `python aperture-sweep-400km.py` with the other project scripts and NumPy, Pillow and Matplotlib.
