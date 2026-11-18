# Step 14: Two-plate propagation at 100 km

4 µm, aligned scalar Fresnel propagation, 30 cm transmitter and receiver diameters, and equal Gaussian power before aperture clipping. Both cases have the same quadratic focus at 100 km, held fixed for every propagation distance.

The no-mask case sends the tuned Gaussian directly to the launch pupil. The shaped case uses the original two phase tables, a 45 cm gap, and the ideal pupil relay. The model includes clipping and spill, with ideal plates and no additional transmission losses or atmosphere.

| 100 km result | Without masks | With both masks |
| --- | ---: | ---: |
| Power through launch aperture | 91.896% | 99.438% |
| FWHM diameter | 1.5486 m | 1.3735 m |
| D₅₀ | 1.4761 m | 1.4266 m |
| Power per incident watt | 25.1223 mW | 30.5405 mW |

The plates reduce D₅₀ by **3.35%** and increase collected power by **21.57%**. The additional loss budget relative to the baseline is **0.85 dB**.

![100 km propagation comparison](two-phase-shaper-100km.png)

| Distance (km) | D₅₀ without (m) | D₅₀ with (m) | Power without (mW/W) | Power with (mW/W) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.1493 | 0.1974 | 895.2604 | 904.5377 |
| 5 | 0.1386 | 0.1744 | 842.9087 | 789.1479 |
| 10 | 0.1688 | 0.1695 | 767.5173 | 714.4604 |
| 25 | 0.3744 | 0.3629 | 327.7913 | 379.3981 |
| 50 | 0.7392 | 0.7147 | 96.5991 | 116.3060 |
| 75 | 1.1073 | 1.0702 | 44.2217 | 53.6264 |
| 100 | 1.4761 | 1.4266 | 25.1223 | 30.5405 |

The endpoint passed a radial quadrature refinement check. The script also checks the Gaussian power against the aperture sweep and recovers the earlier 400 km prediction from the exported phase tables. Reproduce with `python two-phase-shaper-100km.py` in the project folder with NumPy, Pillow, and Matplotlib.
