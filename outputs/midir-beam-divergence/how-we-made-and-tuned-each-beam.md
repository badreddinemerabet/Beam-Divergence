# How we made and tuned the 4 µm beams

This is a speaking reference for the simulations. Each beam starts as a specified **intensity profile and wavefront** at the transmitter. We apply the aperture and any modeled optics, propagate the field, then calculate the beam size and the power collected by the receiver. The beam profiles, phase masks, and bench results described here are numerical designs and predictions.

[Benchmark catalog](beam-benchmark-catalog.md) · [Irradiance maps and setup descriptions](mid-ir-2d-irradiance-maps.pptx) · [Intensity and benchmark slides](mid-ir-beam-arrival-benchmarks.pptx)

## The questions people are most likely to ask

### What is a collimated Gaussian, and how did we get it?

> A Gaussian beam is brightest at the center and fades smoothly toward the edge. We modeled a collimated Gaussian by setting its launch wavefront flat and choosing its diameter at the transmitter, then clipping its outer tails at the circular opening.

The **Gaussian** part describes the intensity shape. At launch, the ideal profile is $I(r)=I(0)\exp(-2r^2/w^2)$, where $r$ is distance from the beam axis. At $r=w$, the intensity is $1/e^2$, or about 13.5% of the center value. The **$1/e^2$ diameter** is $2w$. The opening is a separate, physical diameter. For example, our 30 cm transmitter passed a Gaussian with a $1/e^2$ diameter of **26.76 cm**. The Gaussian tails still extended beyond the opening, so the simulation clipped them.

The **collimated** part describes the wavefront. We used zero quadratic curvature at the launch plane. A finite beam with a flat launch wavefront still spreads by diffraction. In a lab, the corresponding idea is to collimate the source, use a beam expander to reach the chosen diameter, and check the beam size and wavefront at the opening. The model assumed a circular Gaussian, and a real source can be elliptical.

A **waist** is where an ideal Gaussian is narrowest along its path. For a collimated ideal Gaussian we put that waist at launch. For the focused and masked designs, the numbers in the setup tables are **intensity sizes at launch**. The arrival field gets its own measured-in-simulation widths. [Gaussian baseline](step-02-gaussian-table.md) · [30 and 45 cm collimated simulations](simulate-collimated-gaussians-100km.py)

### How did we fine-tune the tuned Gaussian?

> We adjusted two launch settings, the Gaussian diameter and the wavefront curvature. We propagated each setting with the same aperture and selected the one that served the objective, such as collecting more receiver power or keeping 90% of the power in a smaller circle.

There were three useful meanings of **tuned** in our work:

| Study | What we varied | What we selected and why |
|---|---|---|
| 1–10 km beam comparison | Beam size, focus, and the Bessel ring spacing where applicable | We screened 2,760 settings for fixed performance along the link. The winning Gaussian used a **15 cm envelope radius** through a **15 cm diameter opening**, with focus set to **10 km**. A broad envelope illuminates the opening more evenly, and this study ranked candidates at equal **launched** power after clipping. |
| 30 cm Gaussian for the long-link comparisons | How much of the opening the incident Gaussian filled, plus the launch focus | We used a **26.76 cm diameter** in a **30 cm opening**. That is about 89% of the opening diameter. This fill is near the optimum for collecting power in a small centered receiver at fixed **incident** Gaussian power. The flat and focused controls used this same diameter. |
| Larger 100 km Gaussian designs | Transmitter diameter, the Gaussian fill within it, and flat versus focused launch | For the **45, 60, 65, and 90 cm focused** cases, we used a diameter about 94.8% of the opening, a fill chosen for small $D_{90}$. The first **45 cm collimated** case reused the 45 cm focused case’s diameter. We tuned the **70 cm collimated** case separately with the flat wavefront fixed. Its winning diameter was **58.09 cm**, about 83% of the opening. |

A Gaussian that is too narrow uses only the middle of the available opening. A larger Gaussian lights more of the aperture and can reduce diffraction spread. Once it gets wide enough, the opening clips more of the available input power and changes the diffraction rings. The optimum depends on whether we care most about a small spot, collected power, or both. [Short-link tuning](step-06-tuned-beam-comparison.md) · [Gaussian fill and aperture sweep](aperture-sweep-400km.py) · [100 km beam-size search](simulate-50-percent-reduction-100km.py)

**Where did 26.76 cm come from?** In the small-receiver approximation, a Gaussian focused at the observation plane gives receiver power per incident watt proportional to $(1-e^{-\beta})^2/\beta$, where $\beta=(a/w)^2$ and $a$ is the transmitter radius. The optimum satisfies $e^\beta=1+2\beta$, giving $\beta\approx1.25643$. For the 30 cm opening, this gives the launch diameter $2w=30/\sqrt{1.25643}\approx26.76$ cm. We used finite-receiver integration for the reported benchmark. [Gaussian aperture model](aperture-sweep-400km.py)

### What did we mean by focus at 100 km?

> We gave the outgoing wavefront a slight converging curvature. In the Fresnel calculation, its quadratic phase compensates the propagation phase across the aperture at the chosen distance, so the contributions arrive more nearly in phase at the receiver center.

The modeled launch phase is $-\pi r^2/(\lambda f)$, where $f$ is the selected focus distance and $\lambda$ is 4 µm. A flat wavefront has zero curvature. A negative $f$ in the quartic-mask benchmark describes a **diverging quadratic term**. Even with focus set to a range such as 100 km, the arrival spot has a finite size because diffraction depends on the illuminated aperture. [Launch-phase model](simulate-collimated-gaussians-100km.py) · [Original quartic-mask study](step-07-phase-mask-results.md)

### How did we make the phase masks?

> A phase mask delays the light by different amounts across the beam. We calculated those delays as a function of radius. With two plates, the first redirects light across the pupil, and the second corrects the wavefront that arrives after propagation between the plates.

**Single quartic mask.** We started with a uniform beam and added a radial phase with a quadratic term and a fourth-order term. We scanned 6,561 settings and looked for the smallest worst-case FWHM over 1–10 km while keeping the brightness peak centered and the receiver power above a floor. The selected mask had a quadratic focus parameter of **−4.444 km** and a quartic phase of **−1.175 rad at the rim**. We also transferred that same mask to the 5 cm radius Gaussian, with a quadratic-only control to isolate the effect of the fourth-order term. [Single-mask design and checks](step-07-phase-mask-results.md) · [Transfer to the Gaussian](step-08-gaussian-phase-mask.md)

**Two-plate designs.** We started from a target brightness profile across the output pupil. For each radius on plate 1, we found the radius on plate 2 that should contain the same fraction of enclosed power. That mapping gave the radial slope of the first phase plate. We propagated the field through the gap with Fresnel diffraction, then set plate 2 to cancel the computed phase error across the output pupil. An optical relay images that pupil onto the transmitter opening, and ordinary focus sets the outgoing curvature for the long link. The simulations account for power that spills outside the clear stops. [Original two-plate method](step-13-two-phase-shaper.md) · [Retuned phase-pair method](step-15-retuned-phase-shaper-100km.md)

**Receiver-matched pair.** We calculated target pupils by asking how much power could fit in the actual **30 cm receiver** while at least 90% of launched power fit inside a larger circle. We designed the second plate using fields computed at the nominal gap and at **±5 mm**, then simulated the same fixed plates at 11 gap settings. The winning pair used a **340 mm nominal gap** and kept the simulated $D_{90}$ at or below **1.314 m** across the tested spacings. [Receiver-matched design code](design-receiver-matched-shaper.py) · [Spacing sweep](receiver-matched-shaper-100km.png)

The `.dat` files give radius in millimeters, unwrapped phase in radians, and relative optical path difference in micrometers. The conversion is $\Delta\mathrm{OPD}=\lambda\Delta\phi/(2\pi)$. For a simple transmissive relief at near-normal incidence in air, the corresponding relative thickness is approximately $\Delta\mathrm{OPD}/(n-1)$, using the material’s refractive index $n$ at the design wavelength. A physical optic requires a chosen material, surface prescription, coatings, tolerances, and bench validation. [Original plate 1](remapper-first-phase.dat) · [30 cm retuned plate 1](retuned-100km-first-phase.dat) · [45 cm compact plate 1](compact-45cm-mask-1.dat) · [65 cm receiver-matched plate 1](receiver-matched-phase-1.dat) · [65 cm receiver-matched plate 2](receiver-matched-phase-2.dat)

## Each beam in the benchmark

### Early beam families and phase masks at 10 km

The finite-aperture cases used a **15 cm transmitter** and a **4 cm centered receiver**. Gaussian envelope radii are $1/e^2$ intensity radii of the Gaussian envelope before clipping. The same envelope can shape a beam with rings or lobes.

| Beam or control | What to say about the setup |
|---|---|
| Analytical unclipped Gaussian | We set an ideal Gaussian waist radius of **5 cm** at the launch plane and used the Gaussian propagation formula with the full transverse field. |
| Clipped collimated Gaussian | We used the **5 cm Gaussian radius** and flat launch phase, then blocked the field outside the **15 cm circular opening**. |
| Laguerre–Gaussian, $p=0$, $\ell=1$ | We set a **5 cm Gaussian envelope** and added the radial shape and one full turn of phase around the axis for a charge-one vortex. The intensity forms a ring with a dark center. |
| Hermite–Gaussian, $m=1$, $n=0$ | We multiplied the same Gaussian envelope by a horizontal position factor. It creates two lobes of opposite field sign, which means a phase difference of $\pi$ between them. |
| Finite-energy 2-D Airy | We multiplied an Airy profile in $x$ by one in $y$, applied an exponential taper to make the energy finite, and shifted the launch pattern so the main lobe started near the axis. |
| Collimated top-hat | We filled the circular opening with uniform amplitude and used a flat wavefront. The sharp edge creates diffraction rings. |
| Tuned wide Gaussian | We selected a **15 cm envelope radius** and **10 km focus** in the fixed-setting sweep. The transmitter clipped the broad envelope and launched a comparatively even pupil. |
| Focused top-hat | We applied ordinary **10 km focus** to a uniformly filled opening. This was the reference for the first quartic phase mask. |
| Tuned Bessel–Gaussian | We multiplied a signed Bessel $J_0$ radial field by an **11.75 cm Gaussian envelope**, chose a ring parameter $k_r a=2.5$, and applied **10 km focus**. The sign changes of $J_0$ preserve the phase reversal across successive rings. |
| Top-hat with the quartic mask | We used the uniform pupil and put the selected quadratic-plus-quartic phase across it. The mask was fixed while we propagated from 1 to 10 km. |
| Focused 5 cm Gaussian | We kept the original clipped **5 cm radius** Gaussian and added ordinary **10 km focus**. |
| Gaussian with the transferred quadratic term | We applied only the diverging quadratic term from the top-hat mask to the **5 cm radius** Gaussian. |
| Gaussian with the transferred quartic mask | We applied the full quadratic-plus-quartic mask from the top-hat study to the **5 cm radius** Gaussian. |

[Early beam definitions](step-05-beam-comparison.md) · [Tuned beam settings](step-06-tuned-beam-comparison.md) · [Quadratic and quartic controls](step-08-gaussian-phase-mask.md)

### The 16 main designs at 100 km

The centered receiver is **30 cm across**. Gaussian diameters refer to the transmitter plane unless the description names a plate. The uniform-input designs assume uniform illumination is already available at the first optic. Any upstream optics needed to create it would have their own throughput.

| Beam or control | What to say about the setup |
|---|---|
| 30 cm collimated Gaussian baseline | We launched a **26.76 cm Gaussian** with a flat wavefront through the **30 cm opening**. |
| 30 cm focused tuned Gaussian | We used the same **26.76 cm Gaussian** and set its launch curvature for **100 km focus**. |
| 30 cm original Gaussian phase pair | We sent a **26.76 mm Gaussian** into the original pair spaced **45 cm** apart, targeting a nearly uniform pupil. We corrected phase at plate 2, used a **10× relay** to the 30 cm aperture, and applied **100 km focus**. |
| 30 cm retuned Gaussian phase pair | We kept the **45 cm gap** and redesigned the two radial phases to give the exit pupil a smoother taper. The retuning minimized $D_{50}$ among the tested pairs while requiring at least 99% of the original pair’s received power. |
| 45 cm collimated Gaussian | We expanded the Gaussian to **42.66 cm** inside the **45 cm opening** and used a flat launch wavefront. |
| 45 cm focused Gaussian | We kept the **42.66 cm** Gaussian and added **100 km focus**. |
| 45 cm compact Gaussian phase pair | We used a tapered two-plate remapper with a **13.38 mm Gaussian input**, a **112.5 mm gap**, and an ideal relay that scales the second plate’s pupil to the field transmitter. The modeled launch phase focuses at **100 km**. |
| 60 cm focused Gaussian | We expanded the Gaussian to **56.88 cm** and set the wavefront for **100 km focus**. |
| 65 cm focused Gaussian | We set the Gaussian diameter to **61.62 cm** and applied **100 km focus**. |
| 70 cm collimated Gaussian | We searched the Gaussian fill with a flat launch wavefront and selected a **58.09 cm launch diameter**. |
| 90 cm focused Gaussian | We expanded the Gaussian to **85.32 cm** and applied **100 km focus**. |
| 65 cm uniform beam, clear opening | We launched a uniform circular field with flat phase. It served as the control for comparing the optical elements. |
| 65 cm uniform beam with single focusing optic | We applied the quadratic phase for **100 km focus** to the uniform pupil. Among the tested quadratic and quartic profiles, ordinary focus gave the best result for the single phase optic. |
| 65 cm uniform beam with absorbing mask and focus | We attenuated the edge smoothly so the output pupil had a Gaussian-shaped amplitude, then focused at **100 km**. The power benchmark includes the attenuation in the mask. |
| 65 cm uniform beam with two-element shaper and focus | We used two phase plates **250 mm** apart to redistribute uniform input into a pupil brighter in the center. We corrected the wavefront on plate 2 and modeled ordinary **100 km focus** at launch. |
| 65 cm uniform beam with receiver-matched pair and focus | We set the plate gap to **340 mm** and used a receiver-power objective with a $D_{90}$ limit. We calculated one fixed phase pair for multiple gap settings and applied **100 km focus** through the field transmitter. |

[Original and retuned 30 cm plates](step-15-retuned-phase-shaper-100km.md) · [45 cm compact design](divergence-design-100km.png) · [Larger Gaussian designs](simulate-50-percent-reduction-100km.py) · [65 cm optical element study](rank-optical-elements-100km.py) · [Receiver-matched pair](design-receiver-matched-shaper.py)

### Earlier 15 cm transmitter at 100 and 400 km

We propagated three uniform-pupil settings with a **4 cm receiver**. The **fixed 10 km focus** carried the original short-link quadratic phase to both observation distances. The **original quartic mask** carried the short-link quadratic and quartic terms to both distances. The **fixed 400 km focus** used a quadratic phase set to 400 km, so its 100 km result is a sample taken earlier along that link. [Earlier 100 and 400 km phase comparison](step-10-phase-mask-400km.md)

### Additional 400 km pupil and Gaussian designs

| Beam or control | What to say about the setup |
|---|---|
| Gaussian amplitude taper, 15 cm transmitter | We made the pupil field fade toward the rim with a Gaussian amplitude taper of strength **$g=0.35$**, then applied **400 km focus**. This comparison fixes power after launch. |
| Focused annulus, 15 cm transmitter | We modeled an illuminated ring with an inner radius **40% of its outer radius**, then applied **400 km focus**. |
| Minimum-$D_{50}$ amplitude, 15 cm transmitter | We optimized the radial amplitude to place half the launched power in the smallest possible centered circle within the numerical model. |
| Width-and-power optimized amplitude, 15 cm transmitter | We optimized the radial amplitude while giving weight to both concentration and power within the **4 cm receiver**. |
| 5.00 cm Gaussian radius, 15 cm transmitter | We used the original **5.00 cm radius** as the reference in the incident-power fill sweep and focused at **400 km**. |
| 6.69 cm Gaussian radius, 15 cm transmitter | We expanded the Gaussian to **6.69 cm radius**, the setting with the highest receiver power among the sampled fills, and focused at **400 km**. |
| 7.50 cm Gaussian radius, 15 cm transmitter | We matched the Gaussian radius to the aperture radius and retained the same **400 km focus**. |
| 8.00 cm Gaussian radius, 15 cm transmitter | We expanded the Gaussian slightly beyond the aperture radius and included power lost to clipping in the **400 km** benchmark. |
| 9.00 cm Gaussian radius, 15 cm transmitter | We used the widest Gaussian in this fill sweep and modeled its clipping and **400 km focus**. |
| Tuned Gaussian, 30 cm transmitter | We used a **26.76 cm Gaussian diameter** inside the **30 cm opening** and applied **400 km focus**. |
| 30 cm original phase pair at 400 km | We used the original Gaussian-to-uniform pair with its **45 cm gap** and **10× pupil relay**. The launch phase was set for **400 km focus**. |

The broader aperture sweep reused a focused uniform pupil and a focused Gaussian while changing transmitter and receiver diameters. The Gaussian radius was set to about **0.4461 times the transmitter diameter** in that sweep. [Amplitude design and fill sweep](step-11-beam-design-400km.md) · [Transmitter and receiver aperture sweep](step-12-aperture-sweep-400km.md) · [Two-plate shaper at 400 km](step-13-two-phase-shaper.md)

## How the 10 m bench represents the 100 km link

> At the same wavelength, we scale transverse dimensions by 1/100 and distance by 1/10,000 so the diffraction calculation is equivalent. A design focused at 100 km therefore needs the equivalent 10 m launch curvature on the bench.

| 100 km design represented | What we modeled in the scaled 10 m setup |
|---|---|
| 30 cm collimated Gaussian | **2.68 mm Gaussian diameter**, **3.0 mm launch opening**, and a flat launch wavefront. |
| 45 cm collimated Gaussian | **4.27 mm Gaussian diameter**, **4.5 mm launch opening**, and a flat launch wavefront. |
| 45 cm compact phase pair | The modeled optical relay images the compact pair’s exit pupil onto a **4.5 mm opening**, with separate **10 m focus**. |
| 65 cm focused Gaussian | **6.16 mm Gaussian diameter**, **6.5 mm opening**, and **10 m focus**. |
| 70 cm collimated Gaussian | **5.81 mm Gaussian diameter**, **7.0 mm opening**, and a flat launch wavefront. |

The corresponding **30 cm receiver** becomes a **3.0 mm opening** on the bench. These are scaled diffraction predictions, with the stated input fields and ideal optics. [Bench predictions and main benchmarks](beam-benchmark-catalog.md)

## How to explain what the results mean

**Does a narrower center mean less overall spread?** FWHM is the width at half the peak intensity. $D_{90}$ is the diameter enclosing 90% of the launched power. Light in the outer rings raises $D_{90}$ even when the bright central feature narrows. For example, the first top-hat quartic mask at 10 km reduced FWHM from **27.440 to 27.394 cm**, and its $D_{50}$ increased from **28.524 to 28.839 cm**. [Original mask results](step-07-phase-mask-results.md) · [Short-link encircled power](step-09-encircled-power.md)

**Why did the original 30 cm phase plates collect more while $D_{90}$ got larger?** At 100 km they put more light inside the small receiver and more light into the outer rings. The focused Gaussian delivered **25.12 mW per incident watt** with a **2.628 m $D_{90}$**. The original plates delivered **30.54 mW** with a **5.043 m $D_{90}$**. The retuned plates reduced the footprint to **4.105 m** and delivered **30.31 mW**. [100 km phase-pair comparison](step-15-retuned-phase-shaper-100km.md)

**What caused the 50% reduction with the 70 cm collimated design?** We increased the illuminated aperture and tuned the Gaussian diameter while using a flat launch wavefront. The simulated $D_{90}$ went from **2.638 m** for the 30 cm collimated control to **1.261 m** for the 70 cm collimated design. [50% reduction simulation](simulate-50-percent-reduction-100km.py)

**What should I say about receiver power?** We integrated intensity across the receiver disk. A bright center in W/m² and power collected in mW are different quantities. The early beam-family percentages use **power already launched** through the aperture. The main 100 km comparisons use **power entering the modeled design**, so clipping and any absorbing mask reduce the reported throughput. Quote the transmitter, receiver, and power reference when comparing two designs. [Benchmark catalog and definitions](beam-benchmark-catalog.md)
