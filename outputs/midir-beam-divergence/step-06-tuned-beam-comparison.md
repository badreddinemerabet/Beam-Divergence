# Step 6: Fixed-beam tuning at 4 µm

Aligned scalar Fresnel propagation, 15 cm diameter circular transmitter, a fixed receiver disk of radius 2 cm, and equal power after clipping. Each candidate uses one fixed launch profile over the whole range. The model does not include the efficiency of beam generation.

The parameter grid tested 2760 profiles at 250 m intervals. 940 passed the centered-peak check at every sampled distance. 25 shortlisted profiles passed the finer 50 m check. The winning profiles were checked again at 25 m intervals. These are sampled results for a discrete parameter search.

| Beam | Illuminated diameter (cm) | Launch envelope radius (cm) | Bessel parameter | Focus distance (km) | Largest FWHM (cm) | Lowest core power (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Gaussian | 15.00 | 15.00 | — | 10.00 | 28.065 | 1.3716 |
| Top-hat | 15.00 | — | — | 10.00 | 27.440 | 1.3783 |
| Bessel–Gaussian | 15.00 | 11.75 | 2.5 | 10.00 | 38.074 | 0.8198 |

The focus distance parameter sets the quadratic launch phase −πr²/(λf). The Bessel parameter is the transverse wavenumber multiplied by the 7.5 cm transmitter radius. The Gaussian envelope multiplies the signed J₀ field, including its ring phase reversals.

The Gaussian search used envelope radii from 2 to 15 cm. A very wide Gaussian envelope approaches uniform illumination after clipping. This search compares launched power after the aperture and does not penalize the power discarded by clipping. The top-hat search used illuminated diameters from 7.5 to 15 cm. The Bessel–Gaussian search used envelope radii from 2.75 to 11.75 cm and Bessel parameters from 2.5 to 14. The lower bound places the first zero of J₀ inside the aperture, so all tested Bessel–Gaussian pupils contain a ring with a phase reversal. All used the same grid of reciprocal focal distances from −0.2 to 0.9 km⁻¹, including a flat wavefront and an exact 10 km focus. Centering was checked by the on-axis intensity curvature and a radial intensity scan extending at least six diffraction scales.

The 10 km finite-aperture Fresnel bound is 1.388% in the 2 cm core for any launch field at this aperture and wavelength. It follows from Cauchy–Schwarz applied to the Fresnel integral: the collected fraction cannot exceed (π a R / (λ z))², where a and R are the transmitter and core radii. The focused top-hat retains about 99.3% of this bound at its weakest sampled distance. Lines in the trade-off plot guide the eye between discrete designs.

## Per-distance results for the highest minimum core power designs

| Range (km) | Gaussian FWHM (cm) | Gaussian core (%) | Top-hat FWHM (cm) | Top-hat core (%) | Bessel–Gaussian FWHM (cm) | Bessel–Gaussian core (%) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 3.410 | 18.6415 | 3.065 | 17.3838 | 4.535 | 33.0319 |
| 2 | 5.689 | 22.4808 | 5.535 | 22.3868 | 7.806 | 16.6103 |
| 3 | 8.454 | 13.0419 | 8.254 | 13.0617 | 11.515 | 8.4143 |
| 4 | 11.245 | 7.9818 | 10.988 | 8.0076 | 15.280 | 4.9386 |
| 5 | 14.043 | 5.2916 | 13.726 | 5.3126 | 19.065 | 3.2181 |
| 6 | 16.845 | 3.7382 | 16.467 | 3.7545 | 22.859 | 2.2546 |
| 7 | 19.648 | 2.7716 | 19.210 | 2.7843 | 26.659 | 1.6643 |
| 8 | 22.453 | 2.1329 | 21.953 | 2.1431 | 30.462 | 1.2777 |
| 9 | 25.259 | 1.6903 | 24.696 | 1.6985 | 34.268 | 1.0111 |
| 10 | 28.065 | 1.3716 | 27.440 | 1.3783 | 38.074 | 0.8198 |

## Checks and reproduction

- Reproduced the earlier flat-wavefront Gaussian and top-hat at 1 and 10 km. Maximum differences were 0.0032 cm in FWHM and 0.0021 percentage points in core power.
- Refining the winning designs from 50 m to 25 m range spacing and increasing pupil and receiver resolution changed their worst-case widths by at most 0.0002 cm and core powers by at most 0.00000 percentage points.
- Run the Python script with NumPy and Pillow to regenerate the report and plot.
