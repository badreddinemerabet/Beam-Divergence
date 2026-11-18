# A direct 4 µm link: how much source diversity can a narrow beam afford?

Use one transmitting telescope and one receiving aperture, with no intervening optic. Put most of the launched power in a central mode and a small fraction in two orthogonal modes that change sign across the pupil. Send the three modes without mutual interference, either by cycling among three equal-power launch patterns within a receiver integration block, or by separating and recombining suitable independent channels. When a random wavefront makes the main mode interfere destructively at the receiver, the two other modes can leave nonzero received power. The point of the design is to put a limit on how much wider the beam is allowed to become while protecting against those fades.

## What we modeled

- **Wavelength:** 4.00 µm. **Path:** one aligned, 500 km line of sight, representative of a 500 km overhead pass. **Clear apertures:** 1.00 m at the transmitter and 30 cm at the receiver.
- **Power:** incident on the receiver aperture per watt launched after the transmitter stop. Modulator and conversion losses, atmospheric absorption, pointing-control latency, detector noise and receiver coupling are outside the calculation. The 90% widths refer to the sum of the three intensities over a pattern cycle, in the absence of the random phase screen.
- **Clear optics:** scalar Fresnel propagation with a finite circular transmitter and a finite circular receiver. The exact lower limit on the 500 km arrival diameter enclosing 90% of power is **3.932 m**. The separately optimized, clear-air upper bound on power into the 30 cm receiver is **13.78 mW/W**. Those two optima need not correspond to the same pupil. The far-field 90% half-angle is reported separately.
- **Random channel:** 3,072 design draws of an illustrative pupil-plane phase screen. The coefficients of orthonormal real Zernike functions are independent centered Gaussians. Standard deviations (rad) are 0.84 for each tilt, 0.63 for defocus, 0.66 for each primary astigmatism, 0.40 for each primary coma, 0.39 for each trefoil, and 0.34 for primary spherical aberration. The ensemble pupil RMS is about 1.85 radians at 4 µm. All pupils see the same phase in each realization. A distinct set of 10,000 draws supplies the main benchmark. There is no assumed site, elevation distribution, or mapping of these coefficient weights to statistics of a real pass.
- **Tests beyond the fitted model:** weaker/stronger screens, a case with the two tilt standard deviations halved, and a case with more high-order phase. An independent family of single pupil-plane von Kármán-shaped screens with matched phase RMS tests sensitivity to the modal assumption. Neither screen model propagates through distributed turbulence or clouds.

## Why there is a bound

Let the centered clear-air propagation from the transmitter pupil to a disk of radius \(R\) define \(C_R=H_R^\dagger H_R\), where \(H_R\) is Fresnel propagation restricted to the disk. If the modes are \(u_i\) and their power fractions are \(p_i\), set \(W=\sum_i p_i u_i u_i^\dagger\), with \(W\succeq0\) and \(\operatorname{Tr}W=1\). Then the clear-air encircled fraction is \(\operatorname{Tr}(C_R W)\). Changing from a point irradiance to a bucket measurement means using the physical receiver disk instead of a single pixel. For a channel realization \(j\), use its own concentration operator \(A_j\) for that bucket; the fraction is \(\operatorname{Tr}(A_j W)\).

For a circular transmitter, the clear-air eigenvalues follow from circular Slepian concentration. After a quadratic rephasing, the singular values come from the finite Hankel operator

\[
[T_{c,m}g](v)=c\int_0^1 J_m(cuv)g(u)u\,du,\qquad c=\frac{2\pi a R}{\lambda L},
\]

where \(a\) is the transmitter radius, \(L\) the slant distance, and \(m\) the integer angular order. \(C_R\) has eigenvalues equal to the squared singular values. For a centered true far-field angle instead, use \(c=(2\pi a/\lambda)\alpha\), with the appropriate launch phase.

Let \(v_1\) be the leading concentration mode, with eigenvalue \(s_1\); let \(s_2\) be the next largest eigenvalue. The fraction in the leading mode is \(f_1=\langle v_1,Wv_1\rangle\). Expanding the trace in this basis yields

\[
\operatorname{Tr}(C_R W)\le s_1f_1+s_2(1-f_1),\qquad
f_1\ge\frac{q-s_2}{s_1-s_2}\quad(s_2<q\le s_1).
\]

For \(q=0.90\) and a diameter 15% above the minimum, \(s_1=0.949269\), \(s_2=0.665370\). Thus **at least 82.65%** of all launched power must lie in the leading aperture mode, and at most **17.35%** can lie outside it. This applies to any normalized coherence matrix, with any number of patterns. Equality is possible for a mixture of the first and second concentration modes when there is just this one clear-air concentration constraint. The bound does not assume a distribution for the atmosphere. A separate angular cap may further restrict the design. The underlying concentration spectrum is established; the use of this bound to plan and test a fade-versus-width curve is the proposed research contribution.

The numerical objective is the mean power among the weakest 10% of channel states, using the same random screens for all candidate pupils. For a sampled ensemble this is the minimum over all averages of the corresponding number of samples, so it is a concave objective in \(W\). This gives a convex formulation with trace and positive-semidefinite constraints. The numerical optimizer uses projected subgradients; a weighted Rayleigh bound on the same training set gives an upper check for the chosen modal space, not a population or all-fields bound. A separate nonconvex search refits a coherent complex pupil (one mode) against the same objective. The Gaussian and the truncated Gaussian–Schell control also have their parameters refitted. For the common-cap comparison both clear-air \(D_{90}\) and \(\alpha_{90}\) must be at most **4.502 m** and **4.502 µrad**, respectively.

## Results

The table compares clear-air widths with power measured in the simulated random channel at the same 30 cm receiver. Power is in mW per launched watt. The 1st percentile is a threshold: 99% of sampled states are above it. The “weakest 10% mean” averages all samples in the bottom tenth.

| Source at common caps | Clear-air \(D_{90}\) (m) | Clear-air \(\alpha_{90}\) (µrad) | Mean power | Weakest 10% mean | 1st percentile |
|---|---:|---:|---:|---:|---:|
| Retuned Gaussian | 4.494 | 4.493 | 2.355 | 0.2024 | 0.0417 |
| Optimized single complex pupil | 4.488 | 4.477 | 2.334 | 0.1941 | 0.0386 |
| Retuned partially coherent Gaussian–Schell | 4.458 | 4.496 | 2.152 | 0.2773 | 0.1435 |
| Three-pattern design, 14.5% in the two auxiliary modes | 4.483 | 4.483 | 2.152 | **0.2946** | **0.1516** |

The three patterns improved the weakest-decile mean by **45.5% (1.63 dB)** over the coherent Gaussian, while reducing mean power by **8.6%**. Compared with the stronger Gaussian–Schell control the gain was **6.2% (0.26 dB)**. The paired resampling intervals over the nominal simulation draws were **1.45–1.82 dB** and **0.24–0.28 dB**, respectively. These intervals do not cover atmospheric model uncertainty or hardware loss. On the separate von Kármán-shaped pupil screens the common-cap mixture delivered **0.2014 mW/W** in the weakest decile, versus **0.0923** for the Gaussian and **0.1936** for Gaussian–Schell. The matching gain over Gaussian–Schell there was only **4.0%**. In the separate diameter-only sweep, weakening the modal screen or halving its tilt largely removed the weakest-decile advantage over the Gaussian.

The same three profiles can also use less auxiliary power. At **4.1%** auxiliary power the clear-air diameter and half-angle fall to **4.137 m** and **4.137 µrad**, approximately **8% smaller** than the same-cap coherent Gaussian. The weakest-decile powers were **0.2062** and **0.2024 mW/W**, respectively; the paired interval on the difference in dB spans zero (**−0.06 to +0.23 dB**). This is evidence for a width reduction at comparable fade performance in the test model. The margin is far smaller relative to the partially coherent baseline: at **13.3%** auxiliary power the mixture gives **4.444 m and 4.444 µrad**, versus **4.458 m and 4.496 µrad** for Gaussian–Schell, with **0.2853 versus 0.2773 mW/W** in the weakest decile. The diffraction-limited static pupil still gives the smallest clear-air diameter.

![Numerical comparison of narrow direct uplinks and the diffraction bound](direct-coherence-diversity-benchmark.png)

## How to make the three patterns

Use orthonormal real Zernike polynomials on the unit disk with inner product \(\int f^*g\,d^2u/\pi\) and with no Noll sign convention. Let \(Z_n^m\) denote the cosine term when \(m=0\) or a positive-order cosine/sine term as specified below. The simple engineering prescription is:

| Mode | Basis components before renormalizing the column |
|---|---|
| Central mode \(g_0\) | \(0.920Z_0^0-0.387Z_2^0+0.050Z_4^0\) |
| Horizontal odd mode \(g_x\) | \(0.904Z_{1,c}^1-0.419Z_{3,c}^1+0.058Z_{5,c}^1\) |
| Vertical odd mode \(g_y\) | Same coefficients, using the sine functions |

For the common-cap version the three fractions are 85.5%, 7.25%, and 7.25%. Use the same phase curvature in all patterns: multiply the field by \(e^{-ik r^2/(4L)}\) at the transmitter, where \(k=2\pi/\lambda\); the clear-air receive and true angular patterns then have equal normalized 90% widths because the residual quadratic phases have opposite signs and these mode profiles are real. The corresponding pupil amplitude is proportional to the sum of the modes with appropriate phase offsets. To keep total instantaneous launched power constant, let \(\omega=e^{2\pi i/3}\) and send \(b_j=\sqrt{p_0}g_0+\omega^j\sqrt{p_x}g_x+\omega^{2j}\sqrt{p_y}g_y\) for equal times, \(j=0,1,2\), with the common quadratic phase applied. The three states each have unit total power, and their sum of outer products divided by three is exactly \(W\). The numerical implementation checks this identity and verifies equality of received powers when the channel is fixed during all three slots. A static complex-field bench can first record all three masks for each frozen screen; a data link would need the same data over the three slots or simultaneous separated channels, with throughput, bandwidth, noise and latency accounted for.

See the [Python simulation](design-direct-coherence-diversity.py) and [numerical pupil coefficients](direct-coherence-diversity-benchmark.npz). The latter stores the optimized mixture and the simpler three-mode coefficients. The plots are generated by the script.

## What would support a serious publication?

- **First, a tabletop discrimination test at 4 µm.** At 10 m, the Fresnel-similar scale is \(\sqrt{10/500000}\). Use **4.47 mm** and **1.34 mm** clear apertures and a converging launch curvature radius of **20.0 m** for the equal-curvature modes. The full-size 4.483 m and 4.483 µrad correspond to about **20.05 mm** at the arrival plane and **1.00 mrad** in the far field. Measure the latter in a diagnostic lens's Fourier plane, with its plate scale calibrated. Measure both output power and power incident on the shaping optics; a few percent of extra loss can erase the gain over the partially coherent control. Replay the same frozen phase screens for every design, then repeat with moving screens at realistic switching speeds.
- **Then, a propagation and data test.** Add several physically distributed turbulent layers with wind, vary the slant range and elevation, and simulate the spectral transmission at the QCL's measured emission wavelength. Use held-out turbulence profiles or recorded phase screens rather than tuning to every test set. Compare with a phase-only control and a Gaussian with the same tip/tilt or adaptive-optics correction. Measure real link outages, useful bit rate, and power before the beam shaper. Only then seek a controlled outdoor trial in the 1–10 km range; a satellite experiment comes later.
- **Make the hypothesis easy to reject.** Use the same apertures and energy per delivered information bit, cap both measured widths, and compare with a retuned partially coherent benchmark. A result around 0.3 dB that disappears under plausible tracking, throughput, and noise assumptions does not warrant a broad-journal performance claim. A reproducible width–fade law across different apertures and channels, backed by a clean experiment or an outdoor repeat, would make a stronger case.

## Nearest published ideas

- [Slepian, circular concentration eigenfunctions](https://doi.org/10.1002/j.1538-7305.1964.tb01037.x) and [the comparison with a truncated Gaussian](https://doi.org/10.1364/JOSAA.604132): the underlying free-space diffraction basis and the strong Gaussian control are established.
- [Schulz, optimal beams in random media](https://doi.org/10.1364/OL.30.001093), [Nair, Li and Stechmann, scintillation versus intensity](https://arxiv.org/abs/2211.09265), and [Wang et al., general beam synthesis in turbulence](https://doi.org/10.1364/OE.530561): optimizing spatial coherence has already been studied. Wang et al. report simulations and experiments, so using AI to optimize the pupil is not itself a contribution.
- [Badás et al., Gaussian and LG mixtures for pointing jitter](https://pure.tudelft.nl/ws/portalfiles/portal/220000876/oe-32-18-31597.pdf) and [Mata Calvo et al., experimental uplink transmitter diversity](https://elib.dlr.de/88762/1/MataCalvo-2014-ArtemEx_TxDiversity_GEO_uplink-SPIE_copyright.pdf): combining beams and mitigating uplink fades with diversity also have published precedents.
- [Fast bidirectional ground-space adaptive optics simulation](https://researchportal.northumbria.ac.uk/ws/portalfiles/portal/108309341/oe_30_13_23050.pdf) and [4 µm QCL free-space communication](https://arxiv.org/abs/2109.09465): reference points for physical uplink modeling and hardware, respectively.

The literature checked so far did not establish priority for this exact combination of a clear-air diffraction allocation bound, measured angular and arrival-width caps, and low-tail power. It also does not establish that the combination is new. The numerical study is a feasibility result. There is no basis yet to promise *Nature* or *Science*; [Nature's research criteria](https://www.nature.com/nature/for-authors/editorial-criteria-and-processes) emphasize original insight with broad relevance, which in this case would need to survive the strongest comparison and the experiment.
