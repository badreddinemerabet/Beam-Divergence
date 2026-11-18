# A 4 µm beam designed for both 100 km width and far-field divergence

The design uses one fixed, coherent launch field in free space. The receiver is centered and has a clear diameter of 30 cm. I chose a **2 m clear transmitter** after a numerical aperture sweep and tested three complex pupil profiles on that opening. The earlier 1 m design is the immediate reference. The original 65 cm tuned Gaussian sets the scale for the balanced optimization.

## The improvement

| Transmitter and design | $D_{90}$ at 100 km | Far-field 90%-power half-angle | 30 cm receiver at 100 km |
|---|---:|---:|---:|
| 65 cm original tuned Gaussian | 1.210 m | 6.661 µrad | 125.4 mW/W |
| 1 m previous weakly focused Gaussian | 0.847 m | 5.013 µrad | 262.7 mW/W |
| 2 m retuned Gaussian | 0.731 m | 4.021 µrad | 329.1 mW/W |
| **2 m balanced structured pupil** | **0.717 m** | **3.945 µrad** | **288.5 mW/W** |
| **2 m structured pupil prioritizing 100 km width** | **0.605 m** | **4.740 µrad** | **433.3 mW/W** |
| 2 m structured pupil prioritizing far-field angle | 0.854 m | 3.330 µrad | 179.6 mW/W |

The balanced field shrinks both dimensions by **40.8%** relative to the original 65 cm design. Compared with the previous 1 m design, its arrival diameter falls **15.3%** and its far-field half-angle falls **21.3%**. Relative to a Gaussian tuned for the same 2 m aperture and objective, it gains about **1.9% in each width metric**. The 2 m Gaussian collects about 41 mW more per launched watt because more of its power falls into the much smaller 30 cm receiver. If higher collected power is the main objective at 100 km, the 100 km width-priority pupil is the best of the profiles in this table. The Gaussian control was tuned for the balanced objective, so the priority rows do not establish gains over independently retuned Gaussians for those alternate objectives.

All power values are per watt after the transmitter pupil. Absorption, turbulence, alignment errors, and optical fabrication and conversion losses are outside the simulation. In particular, a passive absorbing mask illuminated uniformly achieves only **13.3% ideal throughput** for the balanced structured profile. The same-aperture tuned Gaussian is a practical experimental control and is much simpler to generate. Preserving more power in the structured design would require a different illumination or a low-loss field converter and a new throughput measurement.

![Arrival diameter versus far-field angle, launch irradiance, and launch phase](joint-diffraction-beam-design.png)

## Why halving both widths is impossible for this link

Let $P$ be projection onto a centered spatial disk of radius $R=D_{90}/2$ in the 100 km receiver plane. Let $Q$ be projection onto a disk of transverse spatial frequencies of radius $k\alpha$ in that plane's Fourier spectrum, where $k=2\pi/\lambda$ and $\alpha$ is the paraxial far-field half-angle. Free-space propagation changes the phase of the angular spectrum and preserves its magnitude, so $Q$ also measures the far-field power fraction of the same launch field. For any unit-power receiver field $\psi$,

$$\|P\psi\|^2+\|Q\psi\|^2\le 1+\|PQ\|.$$

This two-projection inequality follows from the norm of $P+Q$. For example, the map $\psi\mapsto(P\psi,Q\psi)$ has squared norm bounded by the largest eigenvalue of a block operator whose diagonal blocks are identities on the two ranges and whose off-diagonal block has norm $\|PQ\|$. Both concentrations can reach 90% only if $\|PQ\|\ge0.8$. For the two disks, $\|PQ\|$ is the largest singular value of the circular finite Fourier transform, which depends only on $c=kR\alpha$. The fundamental limit is sharp in the unrestricted model. At a given $c$, the normalized sum of the two principal projection vectors has equal concentrations $(1+\|PQ\|)/2$. [Miyadera and Imai, generalized Landau–Pollak uncertainty relation](https://arxiv.org/abs/0707.4450) · [Slepian, circular concentration modes](https://onlinelibrary.wiley.com/doi/abs/10.1002/j.1538-7305.1964.tb01037.x)

With circular disks, the principal singular value reaches 0.8 at $c=2.028781873$. At 4 µm,

$$D_{90}(100\,\mathrm{km})\,\alpha_{90,\infty} \;\ge\; 2.5831\,\mathrm{m\,µrad}.$$

Halving both original widths would demand a product of about **2.015 m·µrad**, below this bound even before restricting the transmitter size. The largest theoretically possible equal percentage reduction from the original design is **43.4%**. From the previous 1 m design it is **22.0%**. These are limits on simultaneous improvement of the two 90%-power metrics for a fixed field in this paraxial, single-span geometry.

## Derive the 2 m pupil

With launch radius $a$ and $u=r/a$, write the normalized radial launch field as $B(u)$ for $0\le u\le1$. Any launch curvature is part of the complex function $B$. Let

$$[T_{c,m}B](v)=c\int_0^1 J_m(cuv)B(u)u\,du,$$

with radial inner product weighted by $u\,du$. Let $G_z$ multiply a pupil by $\exp[ika^2u^2/(2z)]$, the residual input factor in the Fresnel propagator before any launch phase is accounted for. The power fractions are the quadratic forms for

$$M_{100}=G_z^\dagger T_{c_1,m}^\dagger T_{c_1,m}G_z,\quad c_1=\frac{kaD_{90}}{2z},\qquad M_{\infty}=T_{c_2,m}^\dagger T_{c_2,m},\quad c_2=ka\alpha.$$

For any $p$ in $[0,1]$, the smaller of the two fractions is bounded above by the top eigenvalue of $pM_{100}+(1-p)M_{\infty}$. Bisection on $p$ finds the top eigenvector with equal fractions, when the solution is interior. Bisection on the common scale of the two widths then finds the smallest widths that still allow 90% in both. The two other profiles use the same procedure with one width fixed. The mode $m=0$ achieved the maximum in each of the three selected 2 m cases. The script checks competing angular orders and bounds the uncomputed high-order tail. An independent Hankel power calculation at the resulting radii verifies both fractions, and the balanced aperture solution was repeated with 56 and 84 radial quadrature nodes.

## 10 m bench prescription

Scale transverse lengths by 0.01 at the same wavelength to reproduce the normalized 100 km geometry over 10 m. Use **20 mm and 3 mm clear transmitter and receiver stops**. The balanced structured pupil gives a predicted **7.17 mm $D_{90}$**. The width-priority pupil gives **6.05 mm**. For the retuned Gaussian, illuminate the 20 mm stop with a **10.11 mm $1/e^2$ intensity diameter** and set a **converging wavefront radius of 18.18 m at the stop**. Its predicted $D_{90}$ is **7.31 mm**. The bench far-field angles are 100 times the full-scale angles, so the balanced structured pupil's half-angle is **0.395 mrad**, measurable from the 90%-power radius in a diagnostic lens's Fourier plane divided by that lens's focal length.

The balanced complex pupil is specified by $B(u)=\sum_{j=0}^{15}b_j T_j(2u^2-1)$, where $T_j$ is a Chebyshev polynomial and the center amplitude is normalized to one. A pupil generator uses irradiance proportional to $|B|^2$ and phase $\arg B$. The expression already includes the wavefront phase and is applied at the transmitter stop. The coefficients below give the validated 16-term fit.

| $j$ | Real part | Imaginary part |
|---:|---:|---:|
| 0 | 0.190293714 | −0.093737419 |
| 1 | −0.463236613 | 0.131841029 |
| 2 | 0.302101837 | 0.063462933 |
| 3 | −0.081819839 | −0.090694805 |
| 4 | 0.003968823 | 0.059438509 |
| 5 | 0.025913302 | −0.025236555 |
| 6 | −0.017593962 | −0.005505444 |
| 7 | 0.000560851 | 0.007484346 |
| 8 | 0.002343667204 | −0.000960734094 |
| 9 | −0.000451375359 | −0.000575461807 |
| 10 | −0.000112596200 | 0.000146558032 |
| 11 | 0.000037899114 | 0.000017069402 |
| 12 | 0.000001721343 | −0.000008249967 |
| 13 | −0.000001555936 | 0.000000000579 |
| 14 | 0.000000051251 | 0.000000258383 |
| 15 | 0.000000038955 | −0.000000014374 |

[Simulation code and complete coefficient generator](design-joint-diffraction-beam.py) · [Previous 1 m setup and normalization](minimum-d90-beam-design.md)
