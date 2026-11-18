# Structured beam from two receiver-plane disks

## The design in plain words

Imagine drawing two circles at the receiver. The **inner circle** is the 30 cm receiver opening. The **outer circle** sets how much the beam can spread. We use each disk as a mathematical template and back-project it to the transmitter. Each back-projection gives a radial field called a **jinc**. We combine the two fields, truncate them at the 65 cm transmitter opening, and choose the mixture that gives the most receiver power while keeping 90% of the launched power inside the outer circle.

The ingredients are established optics. Generalized jinc functions have been studied for circular-aperture diffraction, and constrained encircled-energy design has published precedents. The candidate here is the specific **two-template launch field** with its weight set by the receiver opening and a hard $D_{90}$ requirement. The preliminary literature check supports describing it as a new candidate in this project. A claim of research originality requires a fuller comparison with the literature. [Cao, circular-aperture jinc functions](https://opg.optica.org/josaa/abstract.cfm?uri=josaa-20-4-661) · [Clements and Wilkins, constrained encircled-energy optimization](https://opg.optica.org/josa/abstract.cfm?uri=josa-64-1-23)

## 1. Geometry and objective

| Quantity | Value |
|---|---:|
| Wavelength $\lambda$ | 4 µm |
| Propagation distance $L$ | 100 km |
| Transmitter clear diameter $2a$ | 65 cm |
| Inner disk diameter $2R_i$ | 30 cm |
| Outer disk diameter $2R_o$ | 1.221 m |

The **1.221 m** outer diameter is the rounded $D_{90}$ of the earlier 65 cm two-element design. The objective is to maximize the fraction of **launched** power falling inside radius $R_i$ while requiring that at least 90% fall inside radius $R_o$. The receiver is centered, and the model uses scalar Fresnel diffraction through a circular aperture. [Earlier optical-element benchmark](beam-benchmark-catalog.md)

Define $k=2\pi/\lambda$, the transmitter radius coordinate $u=r/a$, and the dimensionless observation radius

$$s = \frac{k a R}{L}.$$

The inner and outer disks have normalized radii

$$c_i=\frac{k a R_i}{L}=0.76576321,\qquad c_o=\frac{k a R_o}{L}=3.11665626.$$

## 2. Derive the jinc from a disk

For propagation with phase matched to the receiver distance, the amplitude transform of a circular pupil reduces to a radial Fourier transform, also called the order-zero Hankel transform. For the design step, back-project a uniform disk of radius $c$ using that transform. The angular integral of the plane-wave phase is $2\pi J_0$, where $J_0$ is the Bessel function of order zero. After dividing the result by its on-axis value, the radial profile is

$$b_c(u)=\frac{2}{c^2}\int_0^c J_0(su)s\,ds.$$

Apply $\frac{d}{dx}[xJ_1(x)]=xJ_0(x)$ with $x=su$. Then

$$b_c(u)=\frac{2J_1(cu)}{cu}\equiv\operatorname{jinc}(cu),\qquad b_c(0)=1.$$

This back-projection uses the reduced Fresnel transform, with the usual quadratic phase factors handled separately. The disks serve as design templates on a computer. The launch field is set at the transmitter.

## 3. Define the finite launch field

Let $t$ be the weight of the outer-disk contribution, with $0\le t\le1$. The real launch amplitude inside the aperture is

$$b(u;t)=(1-t)\operatorname{jinc}(c_i u)+t\operatorname{jinc}(c_o u).$$

The small disk gives a relatively flat launch contribution. The larger disk gives a more strongly tapered contribution. Both equal one at the axis, so $t$ adjusts the taper while $b(0;t)=1$. Set the physical complex field to

$$U_0(r)=C\,b(r/a;t)\,\mathbf{1}_{r\le a}\,\exp\!\left(-i\frac{k r^2}{2L}\right).$$

Here $C$ sets the power, $\mathbf{1}_{r\le a}$ is the clear-aperture stop, and the final exponential sets ordinary focus at $L$. In the scalar field convention $I=|U|^2$,

$$S_b=\int_0^1 b(u;t)^2u\,du,\qquad |C|^2=\frac{P_{\rm launch}}{2\pi a^2 S_b}.$$

## 4. Derive the arrival intensity and encircled power

Start from the circular Fresnel field, using $R$ for the physical observation-plane radius:

$$U_L(R)=\frac{2\pi e^{ikL}e^{ikR^2/(2L)}}{i\lambda L}\int_0^a U_0(r)e^{ikr^2/(2L)}J_0\!\left(\frac{kRr}{L}\right)r\,dr.$$

The launch focus cancels the quadratic phase inside the integral at the design range. Writing $r=au$ gives

$$F(s;t)=\int_0^1 b(u;t)J_0(su)u\,du,$$

$$I_L(R)=\left(\frac{2\pi |C| a^2}{\lambda L}\right)^2 |F(s;t)|^2.$$

To obtain power inside radius $R$, integrate $2\pi R' I_L(R')$ from 0 to $R$. Using $s'=kaR'/L$ and dividing by launched power gives

$$\boxed{\eta(R;t)=\frac{\int_0^{kaR/L} |F(s';t)|^2 s'\,ds'}{\int_0^1 b(u;t)^2u\,du}.}$$

The receiver power is $P_{\rm Rx}=P_{\rm launch}\eta(R_i;t)$. Find $D_{90}$ by solving $\eta(D_{90}/2;t)=0.90$.

For a propagation map, keep the same launch field and evaluate it at a general distance $z$. The residual quadratic phase multiplies the integrand:

$$F_z(s_z;t)=\int_0^1 b(u;t)\exp\!\left[i\frac{ka^2u^2}{2}\left(\frac{1}{z}-\frac{1}{L}\right)\right]J_0(s_zu)u\,du,\qquad s_z=\frac{kaR}{z}.$$

Use the same intensity and power formulas with $L$ replaced by $z$ and $F$ replaced by $F_z$. A curve of $D_{90}(z)$ would show how the beam spreads over a range of distances. The benchmark below evaluates the arrival footprint at one distance in ideal free space.

For an explicit series, the launch template is

$$\operatorname{jinc}(cu)=\sum_{m=0}^{\infty}\frac{(-1)^m(cu/2)^{2m}}{m!(m+1)!}.$$

Multiplying the series for $\operatorname{jinc}(cu)$ and $J_0(su)$ and integrating each power of $u$ gives the contribution of one disk:

$$F_c(s)=\sum_{m,n\ge0}\frac{(-1)^{m+n}(c/2)^{2m}(s/2)^{2n}}{2(m+n+1)m!(m+1)!(n!)^2}.$$

The design uses $F=(1-t)F_{c_i}+t F_{c_o}$. The benchmark evaluates the original Hankel integrals by numerical quadrature, which avoids cancellation in the double series at larger $s$.

## 5. Solve for the coefficient

Write $b(u;t)=g_0(u)+t g_1(u)$, with $g_0=b_{c_i}$ and $g_1=b_{c_o}-b_{c_i}$. Let $f_j(s)=\int_0^1 g_j(u)J_0(su)u\,du$. Define the $2\times2$ matrices

$$S_{jk}=\int_0^1 g_j(u)g_k(u)u\,du,\qquad M_{jk}(c)=\int_0^c f_j(s)f_k(s)s\,ds.$$

With $x=(1,t)^\mathsf{T}$, the efficiency inside a disk of radius $c$ is $x^\mathsf{T}M(c)x/(x^\mathsf{T}Sx)$. So the width requirement becomes one quadratic inequality:

$$x^\mathsf{T}[M(c_o)-0.90S]x\ge0.$$

For this geometry, the coefficients are approximately

$$-0.03015660+0.07535612t-0.04584588t^2\ge0.$$

Within the feasible interval in $[0,1]$, maximize the inner-disk ratio $N(t)/D(t)$, where $N(t)=x^\mathsf{T}M(c_i)x$ and $D(t)=x^\mathsf{T}Sx$. Both are quadratics. The stationary points satisfy $N'D-ND'=0$. Its cubic terms cancel, so the global search **within this two-template family** only needs the real roots of two quadratics and the endpoints. Comparing the feasible points gives $t=0.68901930$. The width constraint is active at this optimum.

$$\boxed{b(u)\simeq0.310981\operatorname{jinc}(0.765763u)+0.689019\operatorname{jinc}(3.116656u),\quad 0\le u\le1.}$$

The resulting rim amplitude is **0.4189** of its on-axis value, corresponding to **17.55%** of the central launch intensity. [Reproducible design code](design-two-jinc-beam.py)

## 6. Numerical test at 100 km

Every row uses the same 65 cm transmitter and 30 cm receiver, with ordinary focus at 100 km. The receiver figures here use **one watt launched after the shaping optic and aperture**.

| Launch profile | $D_{90}$ at 100 km | Receiver power per launched watt |
|---|---:|---:|
| Uniform pupil | 2.3393 m | 136.2793 mW |
| Earlier focused Gaussian taper | 1.2102 m | 125.4226 mW |
| Gaussian retuned to the same $D_{90}$ | 1.2210 m | 129.5918 mW |
| **Two-jinc profile** | **1.2210 m** | **129.5924 mW** |

The two-jinc profile reduces the diameter containing 90% of the power by **47.8%** relative to the uniform pupil. The uniformly filled pupil delivers more power to the center receiver and also puts more power into the far rings. At the **same 1.221 m beam-width constraint**, the two-jinc beam and the retuned Gaussian have essentially identical receiver power. The useful result is that the two-disk recipe gives a geometry-based analytic field and requires only a one-variable calculation. A practical performance advantage over the matched Gaussian remains unestablished. Related FSO work also shows that a clipped Gaussian can closely approximate the receive-power optimum for centered circular apertures. [Dhara et al., optimum transmission between circular apertures](https://opg.optica.org/josaa/abstract.cfm?uri=josaa-43-10-1544)

![Calculated launch intensity, receiver-plane encircled power, and two-jinc arrival map](two-jinc-beam-benchmark.png)

## 7. Physical implementation options

**Amplitude mask and ordinary focus.** Illuminate a mask with a uniform beam and set its intensity transmission to $T(u)=b(u)^2$ inside the pupil. Then add the quadratic launch phase for 100 km focus. The ideal mask transmits **47.39%** of the incident uniform power through the pupil. This brings the model prediction to **61.41 mW per incident watt** at the receiver, prior to additional hardware losses. The incident and launched power references matter here.

**Two phase plates.** For a loss-minimizing realization, use the first plate to redistribute power radially. For uniform illumination and an equal-radius internal pupil, define

$$G(u_2)=\frac{\int_0^{u_2}b(v)^2v\,dv}{S_b}.$$

The power-conserving ray map satisfies $G(u_2)=u_1^2$. For plates separated by a gap $d$ and physical mapped radii $r_1$ and $r_2$, the paraxial starting prescription is $d\phi_1/dr_1\simeq k(r_2-r_1)/d$. A Fresnel calculation then gives the wavefront at plate 2, whose phase correction is the negative of that arriving phase up to a constant. This would be a separate design and tolerance study for the new pupil. The results in this note evaluate the specified launch field and the ideal absorbing-mask throughput.

**What to say aloud.** “I back-projected the receiver aperture and a second circle that defines the maximum beam spread. That gave two jinc-shaped launch fields, and I solved for the mix that maximizes received power while keeping 90% of the light in the larger circle. It reached a 1.221 m arrival diameter at 100 km and matched the performance of a Gaussian tuned to the same diameter.”
