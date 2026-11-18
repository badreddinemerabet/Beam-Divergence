# A practical design for lower divergence at 4 µm

The centered 65 cm tuned Gaussian is already within **0.45 mm** of the smallest ideal $D_{90}$ at 100 km for that opening. A **1.00 m clear transmitter** with a weakly converging Gaussian gives **0.847 m** at 100 km and reduces the far-field 90%-power half-angle from **6.661 µrad to 5.013 µrad**. I chose the aperture and launch curvature to target about 30% less spread at 100 km while also reducing the far-field angular spread of the fixed beam.

## Build prescription

| Parameter | Full-scale link | Scaled bench test |
|---|---:|---:|
| Wavelength | 4 µm | 4 µm |
| Transmitter clear diameter | 1.00 m | 10.00 mm |
| Gaussian $1/e^2$ irradiance diameter at the transmitter | 0.948 m | 9.48 mm |
| Radius of the converging wavefront at the transmitter | 160 km | 16 m |
| Receiver location | 100 km | 10 m |
| Receiver clear diameter | 30 cm | 3.00 mm |
| Predicted centered $D_{90}$ | 0.847 m | 8.47 mm |

Use a beam expander to make the Gaussian illumination and set a small converging curvature with the final optic. For an initially flat wavefront, the required quadratic phase is that of a thin lens of focal length 16 m on the bench. This is the **equivalent phase at the launch stop**. The actual Gaussian waist position depends on both amplitude and curvature. A wavefront measurement or a multi-plane irradiance fit can determine the launch curvature. The desired center-to-edge optical path difference has magnitude $a^2/(2R_c)=0.781\,\mathrm{µm}$ in either geometry.

The exact target field is

$$U_0(r)=C\exp[-(r/w)^2]\exp[-ikr^2/(2R_c)]\,\mathbf{1}_{r\le a},\qquad w=a/\sqrt{1.11270},\qquad k=2\pi/\lambda.$$

Here $a$ is the clear radius, $R_c$ is the positive magnitude of the converging wavefront radius, and $C$ sets the power. The Gaussian irradiance at its $1/e^2$ radius $w$ is $e^{-2}$ of the on-axis irradiance. The aperture passes about 89.2% of the power in an ideal incident Gaussian of this size, before other optical losses. The benchmark below normalizes to launched power after this aperture. The bench and link have the same scalar Fresnel geometry because all transverse sizes scale by 0.01 and all axial distances and wavefront radii scale by $0.01^2$.

## Free-space simulation

Each row is one fixed launch field propagated through all the listed planes. The last column is the asymptotic angle about the beam axis enclosing 90% of launched power. It is calculated from the angular spectrum with the actual launch curvature included.

| Transmitter and launch field | $D_{90}$ at 50 km | 100 km | 200 km | 400 km | Far-field half-angle |
|---|---:|---:|---:|---:|---:|
| 65 cm, earlier tuned Gaussian | 0.666 m | 1.210 m | 2.474 m | 5.095 m | 6.661 µrad |
| 65 cm, minimum-$D_{90}$ prolate pupil at 100 km | 0.665 m | 1.210 m | 2.472 m | 5.089 m | 6.649 µrad |
| 1 m, prolate pupil with 100 km curvature | 0.651 m | 0.786 m | 1.808 m | 4.491 m | 6.507 µrad |
| **1 m, Gaussian with 160 km curvature** | **0.748 m** | **0.847 m** | **1.585 m** | **3.387 m** | **5.013 µrad** |
| 1 m, collimated prolate pupil | 0.995 m | 1.301 m | 1.808 m | 3.243 m | 3.932 µrad |

At 100 km the 1 m weak-focus Gaussian delivers **262.7 mW per launched watt** through the centered 30 cm receiver. The earlier Gaussian delivers **125.4 mW/W**. The weak-focus design is about **30.0% narrower** at 100 km and its far-field angle is **24.7% smaller**. The 100 km curvature produces the smallest spot at that plane. The 160 km curvature gives a smaller footprint at 200 and 400 km. This comparison models ideal scalar propagation, perfect alignment, and aperture power. The quoted improvements are simulation results for the specified geometry and do not include absorption, turbulence, or optical fabrication losses.

![Pupil profiles and D90 versus distance](minimum-d90-beam-benchmark.png)

## Derive the 65 cm limit

Let $u=r/a$ and $s=kaR/z$, using $R$ for the observation-plane radius. The Fresnel transform of a centered radial pupil is proportional to

$$F_z(s)=\int_0^1 A(u)e^{i\gamma_z u^2}J_0(su)u\,du,\qquad \gamma_z=\frac{ka^2}{2}\left(\frac{1}{z}-\frac{1}{R_c}\right).$$

Encircled power is

$$\eta_z(R)=\frac{\int_0^{kaR/z}|F_z(s)|^2s\,ds}{\int_0^1|A(u)|^2u\,du}.$$

For a specified plane, the quadratic phase can be absorbed into the definition of the launch pupil. Separate the circular aperture problem into angular orders $m$. With $c=kaR/z$, write $s=cv$. The power ratio in each $m$ is the squared norm of $T_{c,m}A$ divided by the squared norm of $A$, with weight $u\,du$, where

$$[T_{c,m}A](v)=c\int_0^1 J_m(cvu)A(u)u\,du,\qquad 0\le v\le1.$$

The squared largest singular value gives the maximum fraction possible in the observation disk. Angular orders are orthogonal in that disk, so mixing orders gives a power-weighted average of their fractions. This is the circular Slepian concentration problem. [Slepian, Generalized Prolate Spheroidal Functions](https://onlinelibrary.wiley.com/doi/abs/10.1002/j.1538-7305.1964.tb01037.x)

Numerical quadrature gives $c_{90}=3.0878248033$ for the $m=0$ radial mode, where its squared singular value first reaches 0.90. Checks using 72 and 100 radial nodes agreed to the verified tolerance. The largest fraction among orders 1–7 at that radius is about 0.514, and for $m\ge8$ a Hilbert–Schmidt bound using $|J_m(t)|\le(t/2)^m/m!$ gives at most $1.53\times10^{-6}$. Thus the predicted ideal diameter limit and collimated far-field half-angle limit are

$$D_{90,\min}(z)=\frac{2c_{90}\lambda z}{\pi D_{\rm Tx}},\qquad \alpha_{90,\min}=\frac{c_{90}\lambda}{\pi D_{\rm Tx}}.$$

The first expression assumes a pupil and curvature optimized for that plane. A fixed curved pupil generally has a larger far-field half-angle than the collimated limit. This is why both widths and angles are shown in the benchmark.

The calculated minimum at 100 km is **1.209705 m** for 65 cm, versus **1.210151 m** for the earlier tuned Gaussian. Reaching **0.85 m** requires at least **92.5 cm clear diameter** in this ideal model, even with the mathematically optimal pupil. The prolate profile is useful as a reference field. If generated from a uniform beam by absorbing apodization, it transmits only about 42% before other losses. The Gaussian prescription is easier to test and keeps the optics simple.

[Simulation code](design-minimum-d90-beam.py)
