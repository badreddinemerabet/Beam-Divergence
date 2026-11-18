# A structured beam optimized for a pointing-error window

A beam that looks excellent when perfectly aligned can lose most of its received power when it moves sideways. This design uses a fixed, noncircular transmitter field to improve the **minimum power through the receiver aperture** while capping the nominal $D_{90}$. The field can redistribute part of the power into side lobes along the direction with the larger pointing error. Where those lobes land matters as much as their peak brightness.

The model uses **4 µm light, a 65 cm transmitter, a 30 cm circular power-collecting receiver, and nominal focus at 100 km**. I chose 90–110 km to test one fixed pupil across different link ranges. The ±1 µrad vertical error and the two horizontal windows below are illustrative engineering inputs. They have not been measured on the proposed link. At 100 km, 1 µrad corresponds to a 10 cm displacement.

| Design | Horizontal error | Vertical error | Nominal $D_{90}$ cap |
|---|---:|---:|---:|
| Compact | ±8 µrad | ±1 µrad | 1.221 m |
| Extended | ±10 µrad | ±1 µrad | 1.500 m |

The first cap comes from the earlier two-jinc benchmark. I selected the second cap to explore whether allowing a larger arrival footprint could protect the link over a wider pointing window. The performance comparison is made **within each window**, with the same aperture and cap for all beams.

## 1. Start with Fresnel propagation

Let $a$ be the transmitter radius, $L=100\,\mathrm{km}$ the nominal focus, $k=2\pi/\lambda$, and $\mathbf u=\mathbf r/a$ the dimensionless transmitter coordinate. Write the launch field as

$$U_0(\mathbf r)=\frac{\sqrt{P_{\rm launch}}}{a}\,B(\mathbf r/a)\exp\!\left[-\frac{ik|\mathbf r|^2}{2L}\right],\qquad \int_{|\mathbf u|\le1}|B(\mathbf u)|^2\,d^2u=1,$$

with $B=0$ outside the unit disk. For the Fresnel propagator, expand $|\mathbf R-\mathbf r|^2=|\mathbf R|^2+|\mathbf r|^2-2\mathbf R\cdot\mathbf r$. Combining the $|\mathbf r|^2$ term with the launch focus leaves a residual quadratic phase. Define $\mathbf s=ka\mathbf R/z$ and $\gamma_z=(ka^2/2)(1/z-1/L)$. After factoring out the phase that depends only on the observation plane, the normalized field and physical irradiance are

$$F_z(\mathbf s)=\frac{1}{2\pi}\int_{|\mathbf u|\le1} B(\mathbf u)e^{i\gamma_z|\mathbf u|^2}e^{-i\mathbf s\cdot\mathbf u}\,d^2u,\qquad I_z(\mathbf R)=P_{\rm launch}\left(\frac{ka}{z}\right)^2|F_z(\mathbf s)|^2.$$

This Fourier normalization gives $\int|F_z|^2d^2s=1$ by Parseval. The circular receiver has dimensionless radius $b_z=ka R_{\rm Rx}/z$. Relative pointing error $\boldsymbol{\vartheta}$ displaces the disk center by $z\boldsymbol{\vartheta}$ in physical coordinates and $\mathbf s_0=ka\boldsymbol{\vartheta}$ in normalized coordinates. Choosing the opposite sign has the same collected power for the reflection-symmetric solutions reported here.

$$\eta(z,\boldsymbol{\vartheta})=\frac{P_{\rm Rx}}{P_{\rm launch}}=\int_{|\mathbf s-\mathbf s_0|\le b_z}|F_z(\mathbf s)|^2\,d^2s.$$

This finite-disk integral matters. A dip in point irradiance is spread over the actual 30 cm aperture. Replacing the aperture integral by the intensity at its center can change both the optimum and the location of the deepest fade.

## 2. Express the launch field in circular modes

Use real orthonormal Zernike basis functions $Z_j$ and complex coefficients $c_j$:

$$B(u,\phi)=\sum_j c_j Z_j(u,\phi),\qquad \mathbf c^\dagger\mathbf c=1.$$

For radial order $n$ and azimuthal order $m\ge0$ of the same parity, write $Z_j=N_{nm}R_n^m(u)\,T_m(\phi)$, with $T_m=\cos(m\phi)$ or $\sin(m\phi)$, and the sine term omitted for $m=0$. The normalization is $N_{n0}=\sqrt{(n+1)/\pi}$ and $N_{nm}=\sqrt{2(n+1)/\pi}$ for $m>0$. The radial polynomial is

$$R_n^m(u)=\sum_{p=0}^{(n-m)/2}\frac{(-1)^p(n-p)!}{p!\,[(n+m)/2-p]!\,[(n-m)/2-p]!}\,u^{n-2p}.$$

Integrating the plane-wave exponential against the angular harmonic gives $2\pi(-i)^mJ_m(su)T_m(\psi)$, where $(s,\psi)$ are the polar coordinates of $\mathbf s$. Substituting into the field integral gives the contribution of each pupil mode:

$$f_{j,z}(s,\psi)=N_{nm}(-i)^mT_m(\psi)\int_0^1 R_n^m(u)e^{i\gamma_z u^2}J_m(su)u\,du.$$

At nominal focus $\gamma_L=0$, the radial integral is $(-1)^{(n-m)/2}J_{n+1}(s)/s$. Away from focus the script computes the integral by quadrature. [Janssen, Zernike diffraction identities](https://arxiv.org/abs/1110.2369)

For receiver condition $q=(z,\boldsymbol{\vartheta})$, set

$$[M_q]_{jk}=\int_{|\mathbf s-\mathbf s_0|\le b_z} f_{j,z}(\mathbf s)^* f_{k,z}(\mathbf s)\,d^2s.$$

Expanding $|F_z|^2$ gives $\eta_q=\mathbf c^\dagger M_q\mathbf c$. At $z=L$, define $M_{90}$ the same way for a centered disk of *radius* $D_{90,\max}/2$. Then $H=M_{90}-0.9I$ and the cap is equivalent to $\mathbf c^\dagger H\mathbf c\ge0$.

## 3. Maximize minimum received power and bound the result

The design problem is

$$\max_{\mathbf c^\dagger\mathbf c=1,\ \mathbf c^\dagger H\mathbf c\ge0}\;\min_{q\ \text{in the design window}} \mathbf c^\dagger M_q\mathbf c.$$

Choose nonnegative weights $p_q$ that sum to one on selected receiver conditions. For any feasible pupil, its lowest received power is at most its weighted mean over those conditions. Add $\mu\mathbf c^\dagger H\mathbf c\ge0$ for $\mu\ge0$. The Rayleigh quotient yields the upper bound

$$\min_q \eta_q \le \mathbf c^\dagger\left(\sum_q p_qM_q+\mu H\right)\mathbf c \le \lambda_{\max}\!\left(\sum_q p_qM_q+\mu H\right).$$

The top eigenvector supplies a candidate pupil. Changing $\mu$ enforces the diameter cap. Changing the weights can balance two competing minima. Each chosen condition includes its reflected receiver positions, with equal weight on the signs. The upper bound includes **all** complex combinations of modes through the chosen order, including odd modes. The computed pupil happened to be even in both axes, which is why the numerical scans can use one quadrant.

In the extended design, an optimization using only the far edge produces a dip inside the pointing window. I located that dip, added it to the eigenvalue calculation, and rechecked its location after optimizing. The final design balances the two weak conditions at about **8.65 µrad and 10 µrad horizontally**, with 1 µrad vertically at 110 km. The spectral weight of the outer condition is about **0.966**, and the diameter multiplier is about **0.07088**. Those weights are numerical multipliers for the upper bound. They do not describe a pointing-error probability distribution.

Expanding the Zernike basis from radial order 10 to 14 changed the extended spectral bound from **5.01785053 to 5.01785061 mW/W**. The implementation also checks the field against direct two-dimensional Fresnel integration and checks uniform illumination against Airy encircled power. The bound is for the stated modal spaces, and the lower estimate comes from numerical scans rather than a proof over continuous ranges and pointing angles.

## 4. Reproduce the benchmark

The comparison includes the previous centered-power Gaussian and two Gaussians retuned to the new task. Their truncated pupil field is proportional to $\exp[-(\beta_x+i p_x)u_x^2-(\beta_y+i p_y)u_y^2]$ before the common focus term. The circular search ties both axis parameters together. The elliptical search allows two taper strengths and two quadratic phases aligned with the pointing axes. Both searches use a refined parameter grid subject to the same $D_{90}$ cap. The nominal $D_{90}$ is a **centered circle** containing 90% of launched power, including for an asymmetric beam. The denominator for all figures is power launched after the transmit aperture and optics.

### Compact window, ±8 µrad horizontal error

| Beam | Nominal $D_{90}$ (m) | Centered power at 100 km (mW/W) | Lowest power across scan (mW/W) |
|---|---:|---:|---:|
| Previous tuned Gaussian | 1.221 | 129.59 | 0.704 |
| Retuned circular Gaussian | 1.221 | 119.73 | 1.597 |
| Retuned elliptical Gaussian | 1.221 | 121.84 | 2.134 |
| Structured beam | 1.221 | 121.54 | **2.190** |

### Extended window, ±10 µrad horizontal error

| Beam | Nominal $D_{90}$ (m) | Centered power at 100 km (mW/W) | Lowest power across scan (mW/W) |
|---|---:|---:|---:|
| Previous tuned Gaussian | 1.221 | 129.59 | 0.232 |
| Retuned circular Gaussian | 1.500 | 94.45 | 1.431 |
| Retuned elliptical Gaussian | 1.500 | 92.69 | 4.211 |
| Structured beam | 1.500 | 109.19 | **5.018** |

The structured beam raises the sampled minimum by **2.6%** against the retuned elliptical Gaussian in the compact window and **19.2%** (about 0.76 dB) in the extended window. At 110 km the two limiting extended-window receiver centers are approximately $(0.952, 0.110)$ m and $(1.100, 0.110)$ m and their sign reflections. The beam uses the horizontal side lobes to raise the floor near those positions. The extended design trades some of the earlier Gaussian's perfectly aligned power for a higher power floor and uses a larger nominal footprint.

The scan uses five ranges from 90 to 110 km, five vertical offsets from 0 to 1 µrad, and 101 horizontal offsets per quadrant plus the identified interior dip when present. The selected dip was refined on a 201-point slice. These results assume free space and collecting all light passing through the aperture. Atmospheric absorption, turbulence, detector and fiber-coupling losses, and shaping efficiency are outside this comparison.

![Pointing-response curves, extended launch irradiance, and the receiver positions at arrival](pointing-tolerant-beam-benchmark.png)

The two response curves are slices at 110 km and +1 µrad vertical pointing error. In the arrival image, the cyan circle marks the centered receiver. The white and green circles show the receiver at the two limiting horizontal offsets, +8.65 µrad and +10 µrad.

[Simulation and pupil coefficients](design-pointing-tolerant-beam.py) · [Earlier two-jinc derivation](two-jinc-beam-derivation.md)

## 5. Test the optical effect in a 10 m bench experiment

For a shorter prescription, I repeated the inverse design through radial order 6. Only ten cosine terms are needed. This field achieved **5.014 mW/W** in the same scan, within **0.08%** of the order-10 design, with nominal $D_{90}=1.500$ m. Use the following coefficients in $B(u,\phi)=\sum_{n,m}c_{nm}N_{nm}R_n^m(u)\cos(m\phi)$ and then apply the focus phase from Section 1.

| $n$ | $m$ | $\operatorname{Re}(c_{nm})$ | $\operatorname{Im}(c_{nm})$ |
|---:|---:|---:|---:|
| 0 | 0 | 0.88779514 | 0.00000000 |
| 2 | 0 | −0.34922755 | −0.12504795 |
| 2 | 2 | 0.07078903 | −0.17107599 |
| 4 | 0 | 0.02109059 | 0.08753440 |
| 4 | 2 | −0.05337176 | 0.11973001 |
| 4 | 4 | −0.04771395 | 0.09697103 |
| 6 | 0 | 0.00444426 | −0.02186602 |
| 6 | 2 | 0.01249757 | −0.02992349 |
| 6 | 4 | 0.01194708 | −0.02606825 |
| 6 | 6 | 0.01146513 | −0.02169617 |

Scalar Fresnel propagation is unchanged in normalized coordinates if the propagation distances scale by $s^2$ and all transverse lengths scale by $s$, at fixed wavelength. Here $s=\sqrt{10\,\mathrm m/(100\,\mathrm{km})}=0.01$. The 65 cm transmitter and 30 cm receiver become **6.5 mm and 3.0 mm** diameter stops. Set the phase for nominal **10 m focus**, use 9, 9.5, 10, 10.5, and 11 m receiver planes, and keep the wavelength at **4 µm**. At the 10 m plane the extended pointing window is reproduced by scanning the receiver center over **±10 mm horizontally and ±1 mm vertically**. At another plane, scale these displacements in proportion to the plane distance. The extended nominal $D_{90}$ target on the bench is **15.0 mm**.

The complex pupil requires both an amplitude profile and a phase profile. For an ideal uniform input, a proof-of-principle complex mask has amplitude transmission $|B|/\max|B|$ and phase $\arg(B)-kr^2/(2L)$, using the scaled bench geometry. The extended pupil transmits about **39%** of the uniform incident power in that absorbing-mask model before additional hardware losses. A bench comparison should record incident and launched power separately to determine whether the shaping element preserves the advantage at equal laser power. No physical optic or lossless remapping system was fabricated or tested here.

## 6. Research scope

The research question is whether a synthesized, finite-pupil field can raise the minimum power collected by a displaced receiver under a fixed encircled-power constraint. Related work already includes divergence optimization for elliptical pointing errors, super-Gaussian shaping for outage probability, and annular profiles for pointing jitter. The specific comparison here is a coherent finite-pupil design under bounded anisotropic errors with a $D_{90}$ constraint and a modal upper bound. Publication-level originality would require a more complete literature comparison and experimental evidence. [Elliptical pointing-error optimization](https://doi.org/10.1016/j.optcom.2025.131732) · [Super-Gaussian shaping preprint](https://arxiv.org/abs/2606.15362) · [Annular beams preprint](https://arxiv.org/abs/2604.07491)
