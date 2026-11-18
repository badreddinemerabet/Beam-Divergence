# Beam benchmark catalog at 4 µm

These are simulations of centered, unobstructed propagation. Atmospheric effects and real surface losses are outside the model. The tables give representative endpoints for the named designs and controls. The source reports contain the full distance and aperture sweeps.

- **FWHM** is the width at half the reference intensity peak.
- **D₅₀, D₈₀, and D₉₀** are the diameters of centered circles enclosing 50%, 80%, and 90% of launched power after clipping.
- **Incident power** is taken upstream of the aperture or the modeled shaping optics. **Launched power** is measured after clipping. Each table identifies the denominator used for receiver power.

## 100 km results with a 30 cm receiver

Receiver power is in mW per watt entering the modeled design, including clipping or modeled mask attenuation. The Gaussian and uniform-input cases use different specified input fields. The uniform-input simulation assumes that field is already available at the first optic. A circular transmitter diameter is given for each design.

| Beam or optical design | Tx (cm) | FWHM (m) | D₅₀ (m) | D₈₀ (m) | D₉₀ (m) | Receiver power (mW per W incident) | Launched (% incident) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Collimated Gaussian baseline | 30 | 1.549 | 1.478 | 2.215 | 2.638 | 25.06 | 91.90 |
| Tuned Gaussian, focused | 30 | 1.549 | 1.476 | 2.209 | 2.628 | 25.12 | 91.90 |
| Gaussian with original phase plates and focus | 30 | 1.373 | 1.427 | 2.388 | 5.043 | 30.54 | 99.44 |
| Gaussian with retuned phase plates and focus | 30 | 1.420 | 1.416 | 2.215 | 4.105 | 30.31 | 99.68 |
| Collimated Gaussian | 45 | 1.019 | 0.981 | 1.480 | 1.784 | 54.63 | 89.20 |
| Focused Gaussian | 45 | 1.017 | 0.973 | 1.461 | 1.748 | 55.31 | 89.20 |
| Gaussian with compact phase plates and focus | 45 | 1.011 | 0.969 | 1.457 | 1.749 | 62.52 | 99.84 |
| Focused Gaussian | 60 | 0.763 | 0.730 | 1.096 | 1.311 | 96.17 | 89.20 |
| Focused Gaussian | 65 | 0.704 | 0.674 | 1.011 | 1.210 | 111.87 | 89.20 |
| Collimated Gaussian | 70 | 0.684 | 0.674 | 1.030 | 1.261 | 120.16 | 94.52 |
| Focused Gaussian | 90 | 0.509 | 0.487 | 0.730 | 0.874 | 203.16 | 89.20 |
| Uniform input, clear opening | 65 | 0.634 | 0.688 | 1.342 | 2.464 | 128.64 | 100.00 |
| Uniform input, single focusing optic | 65 | 0.633 | 0.658 | 1.104 | 2.339 | 136.28 | 100.00 |
| Uniform input, absorbing mask and focus | 65 | 0.704 | 0.674 | 1.011 | 1.210 | 50.27 | 40.08 |
| Uniform input, two-element shaper and focus | 65 | 0.693 | 0.667 | 1.007 | 1.221 | 126.14 | 98.44 |
| Uniform input, receiver-matched pair and focus | 65 | 0.673 | 0.660 | 1.015 | 1.303 | 130.03 | 98.68 |

### Phase-plate spacing sweep

Both designs use a 65 cm transmitter and the same uniform input. Each pair was tested at 11 spacings from −5 mm to +5 mm around its own nominal gap.

| Phase pair | Nominal gap (mm) | Nominal D₉₀ (m) | Largest D₉₀ across tested spacings (m) | Lowest receiver power (mW per W incident) |
|---|---:|---:|---:|---:|
| Previous uniform-input pair | 250 | 1.221 | 1.268 | 123.88 |
| Receiver-matched uniform-input pair | 340 | 1.303 | 1.314 | 129.77 |

[Original 30 cm plate study](step-14-two-phase-shaper-100km.md) · [Retuned 30 cm plate study](step-15-retuned-phase-shaper-100km.md) · [45 cm design comparison](divergence-design-100km.png) · [Larger-aperture sweep](fifty-percent-reduction-100km.png) · [Optical-element study](optical-element-comparison-100km.png) · [Spacing sweep](receiver-matched-shaper-100km.png)

### 100 km samples from the earlier 15 cm transmitter study

The centered receiver is 4 cm across. All three designs launch a uniform amplitude through the same opening. These are samples of the phase settings tested for the 400 km comparison.

| Phase setting | Arrival FWHM (m) | D₅₀ (m) | Receiver power (mW per W launched) |
|---|---:|---:|---:|
| Fixed 10 km focus | 2.7450 | 2.8806 | 0.13696 |
| Original quartic mask | 2.7466 | 2.8710 | 0.13751 |
| Fixed 400 km focus | 2.7440 | 2.8526 | 0.13877 |

[Earlier quartic-mask propagation](step-10-phase-mask-400km.md)

## 10 km results with a 4 cm receiver

Receiver percentages use launched power. All designs here use a 15 cm transmitter except the analytical Gaussian, which is unclipped. The fixed receiver stays on axis. For multi-lobed beams the x/y FWHM values come from cuts through the brightest sampled point and depend on the selected lobe.

| Beam or optical design | Arrival FWHM (cm) | Radius or x/y half-width at 1/e² intensity (cm) | Receiver power (% launched) |
|---|---:|---:|---:|
| Analytical unclipped Gaussian, 5 cm launch waist radius | 30.55 | 25.95 | 1.18 |
| Clipped Gaussian, 5 cm radius, collimated | 34.48 | 28.38 | 0.981 |
| Laguerre–Gaussian, p=0, ℓ=1 | 59.03 / 66.31 | 39.09 / 41.91 | 0.003 |
| Hermite–Gaussian, m=1, n=0 | 24.19 / 36.59 | 19.14 / 30.03 | 0.003 |
| Finite-energy 2D Airy | 96.42 / 96.42 | 74.43 / 74.43 | 0.109 |
| Uniform disk (top-hat), collimated | 27.45 | 21.98 | 1.356 |
| Tuned Gaussian, 15 cm envelope radius, 10 km focus | 28.065 | — | 1.3716 |
| Uniform disk (top-hat), 10 km focus | 27.440 | — | 1.3783 |
| Tuned Bessel–Gaussian, 10 km focus | 38.074 | — | 0.8198 |
| Uniform disk with original quartic phase mask | 27.394 | — | 1.3600 |
| Gaussian, 5 cm radius, 10 km focus | 34.389 | — | 0.9939 |
| Gaussian, 5 cm radius, transferred quadratic term | 35.439 | — | 0.8675 |
| Gaussian, 5 cm radius, transferred quartic mask | 34.386 | — | 0.9753 |

The Airy beam’s brightest sampled point was 42.70 cm off axis at 10 km. The 10 km focused uniform disk had D₅₀ of 28.524 cm. The quartic mask brought FWHM down slightly and increased D₅₀ to 28.839 cm.

[Analytical Gaussian](step-02-gaussian-table.md) · [Fresnel validation](step-04-fresnel-validation.md) · [2D beam profiles](step-05-beam-comparison.md) · [Tuned 1–10 km profiles](step-06-tuned-beam-comparison.md) · [Original quartic mask](step-07-phase-mask-results.md) · [Gaussian mask transfer](step-08-gaussian-phase-mask.md) · [Encircled power](step-09-encircled-power.md) · [Full 2,760-setting grid](fixed-launch-settings.csv)

## 400 km results with a 4 cm receiver

These cases use a 15 cm transmitter and power normalized after launch clipping. The matched focus is set to 400 km.

| Beam or optical design | Arrival FWHM (m) | D₅₀ (m) | Receiver power (µW per W launched) |
|---|---:|---:|---:|
| Uniform disk with 10 km focus | 10.981 | 11.542 | 8.541 |
| Uniform disk with unchanged quartic mask | 10.989 | 11.490 | 8.587 |
| Uniform disk with 400 km focus | 10.976 | 11.410 | 8.674 |
| Gaussian amplitude taper, g=0.35, with matched focus | — | 11.326 | 8.587 |
| Focused annulus, inner radius 0.4× outer radius | — | 14.384 | 7.266 |
| Amplitude optimized for smallest D₅₀ | — | 11.326 | 8.589 |
| Amplitude optimized for width and receiver power | — | 11.335 | 8.636 |

[400 km quartic-mask study](step-10-phase-mask-400km.md) · [400 km amplitude design and Gaussian expander sweep](step-11-beam-design-400km.md)

## 400 km results with power per incident watt

| Beam or optical design | Transmitter / receiver (cm) | D₅₀ (m) | Received power per incident watt |
|---|---:|---:|---:|
| Gaussian, 5.00 cm radius, matched focus | 15 / 4 | 13.120 | 6.171 µW |
| Gaussian, 6.69 cm radius, matched focus | 15 / 4 | 11.808 | 7.066 µW |
| Gaussian, 7.50 cm radius, matched focus | 15 / 4 | 11.585 | 6.932 µW |
| Gaussian, 8.00 cm radius, matched focus | 15 / 4 | 11.501 | 6.750 µW |
| Gaussian, 9.00 cm radius, matched focus | 15 / 4 | 11.403 | 6.262 µW |
| Tuned Gaussian, matched focus | 30 / 30 | 5.904 | 1.58852 mW |
| Original two-plate shaper and matched focus | 30 / 30 | 5.706 | 1.93684 mW |

[Full 400 km aperture sweep](step-12-aperture-sweep-400km.md) · [Original two-plate shaper](step-13-two-phase-shaper.md)

## Scaled 10 m bench predictions for the 100 km designs

At 4 µm, scaling every transverse size by 1/100 and the propagation distance by 1/10,000 preserves the diffraction calculation. These are predicted bench values.

| Design represented | Launch opening (mm) | D₉₀ after 10 m (mm) |
|---|---:|---:|
| 30 cm collimated Gaussian | 3.0 | 26.38 |
| 45 cm collimated Gaussian | 4.5 | 17.84 |
| 45 cm compact two-plate design | 4.5 | 17.49 |
| 65 cm focused Gaussian | 6.5 | 12.10 |
| 70 cm collimated Gaussian | 7.0 | 12.61 |

[Scaled Gaussian calculations](simulate-50-percent-reduction-100km.py) · [Compact optical design comparison](divergence-design-100km.png)
