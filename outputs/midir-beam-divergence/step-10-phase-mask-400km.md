# Step 10: The unchanged quartic mask at 400 km

Scalar Fresnel propagation at 4 µm for a full 15 cm circular top-hat pupil, equal launched power and a centered receiver disk of radius 2 cm. The original reference uses fixed 10 km focus. The mask keeps the Step 7 coefficients of −0.225 km⁻¹ reciprocal focus and −1.175 rad quartic edge phase. The 400 km focus is an ordinary quadratic phase set for the final distance. The modeled path is unobstructed and excludes atmospheric loss, turbulence, pointing errors and optical losses.

![400 km comparison](phase-mask-400km.png)

| Design at 400 km | FWHM (m) | D₅₀ (m) | 2 cm disk power per watt launched (µW) |
| --- | ---: | ---: | ---: |
| Original 10 km focus | 10.9808 | 11.5424 | 8.54113 |
| Unchanged quartic mask | 10.9891 | 11.4899 | 8.58745 |
| 400 km focus | 10.9759 | 11.4098 | 8.67442 |

Relative to the original focus, the unchanged mask makes FWHM 8.34 mm wider and the 50% power diameter 5.25 cm smaller at 400 km. The 400 km focus has a smaller FWHM and D₅₀ and collects 1.01% more power than the mask.

At 400 km, the finite-aperture power bound is (πaR/λz)² = 8.674457e-06, or 8.67446 µW per watt launched (-50.62 dB relative to launch). Here a is the transmitter radius and R is the receiver radius. The quadratic focus is within 0.001% of the bound. The width of the mask also grows nearly in proportion to distance beyond 50 km, as expected for a beam in the far field.

## Propagation samples

| Distance (km) | Original FWHM (m) | Mask FWHM (m) | 400 km focus FWHM (m) | Original D₅₀ (m) | Mask D₅₀ (m) | 400 km focus D₅₀ (m) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.03064 | 0.02788 | 0.03775 | 0.07946 | 0.08446 | 0.08649 |
| 5 | 0.13726 | 0.13668 | 0.13746 | 0.14437 | 0.14840 | 0.14970 |
| 10 | 0.27440 | 0.27394 | 0.27452 | 0.28524 | 0.28839 | 0.28856 |
| 20 | 0.54886 | 0.54863 | 0.54885 | 0.57222 | 0.57394 | 0.57205 |
| 50 | 1.37240 | 1.37285 | 1.37201 | 1.43734 | 1.43482 | 1.42675 |
| 100 | 2.74502 | 2.74659 | 2.74399 | 2.88065 | 2.87100 | 2.85263 |
| 200 | 5.49028 | 5.49411 | 5.48797 | 5.76781 | 5.74389 | 5.70492 |
| 300 | 8.23554 | 8.24162 | 8.23195 | 8.65510 | 8.61690 | 8.55732 |
| 400 | 10.98080 | 10.98914 | 10.97594 | 11.54241 | 11.48993 | 11.40975 |

## Numerical checks

The model reproduced the Step 7 10 km widths and powers and matched the analytic Airy FWHM for the 400 km focus. Refining the pupil quadrature from 96 to 160 nodes and halving the radial step changed D₅₀ by at most 0.0009 mm and the receiver power fraction by 4.64e-15 on checks at 1, 5, 10 and 400 km. Run `python phase-mask-400km.py` in this folder to reproduce.
