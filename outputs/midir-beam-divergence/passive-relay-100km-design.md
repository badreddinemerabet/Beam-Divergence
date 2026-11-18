# A passive focusing relay for the 100 km, 4 µm link

We kept the 65 cm transmitter and the 30 cm receiver and placed one ideal, passive focusing optic in the propagation path. The optic catches most of the expanding beam and changes its wavefront so that it converges on the receiver. This is a two-hop link using a Gaussian launch. The previous phase plates shaped the launch field before a single uninterrupted hop.

## Results with the same power reference

Every number is referenced to power just after the transmitter stop. The **arrival $D_{90}$** is the diameter of a centered circle containing 90% of that original power. The **far-field half-angle** similarly encloses 90% of launched power in angular space. In the relay case, the angle refers to the light leaving the relay, with the 100 km receiver removed for that evaluation. The relay itself is assumed to pass 98% of the power incident on its clear aperture. The calculation includes clipping at the relay but no atmospheric absorption, turbulence, pointing error, or aberration. The receiver number is incident power on the entrance aperture, not detector conversion or fiber coupling.

| Layout | $D_{90}$ at 100 km | Far-field half-angle | In the 30 cm receiver |
|---|---:|---:|---:|
| Previous 65 cm direct tuned Gaussian | 1.2102 m | 6.661 µrad | 125.4 mW/W |
| Previous 1 m direct weakly focused Gaussian | 0.8468 m | 5.013 µrad | 262.7 mW/W |
| 1.193 m direct, optimized for both widths | 0.7620 m | 4.511 µrad | 305.7 mW/W |
| 65 cm transmitter + 1 m relay, weak focus at 53.78 km | 0.7863 m | 4.655 µrad | 359.7 mW/W |
| **65 cm transmitter + 1 m relay, smallest spot at 72.40 km** | **0.2770 m** | **19.401 µrad** | **906.2 mW/W** |

The weaker relay reduces both widths by about 7.1% versus the previous 1 m Gaussian. The same-area direct transmitter gives a smaller diameter and angle than that weaker relay, while the weaker relay delivers about 54 mW more into the 30 cm receiver. Both designs were tuned for the same equal-percentage reduction relative to the 1 m Gaussian. The next table lets the direct design optimize each metric independently and is a stricter comparison for the smallest-spot relay.

| Single-span control | Best possible $D_{90}$ | Highest possible power in 30 cm |
|---|---:|---:|
| 1.193 m aperture with the same total clear area | 0.6593 m | 389.1 mW/W |
| 2.000 m aperture | 0.3932 m | 746.0 mW/W |

The 1.193 m control puts all the clear area at the transmitter: $D_{\rm direct}=\sqrt{0.65^2+1.00^2}$ m. This equal-area comparison restricts aperture area and says nothing about installation costs. The two entries in each control row are separate ideal limits; they do not assume a single pupil attains both. The smallest-spot relay cuts the diameter by **58.0%** and collects **2.33 times** the power relative to these equal-area limits. Its wider far field is the cost of stronger convergence to the selected receiver plane. This design does not reduce the intrinsic angular spread of a beam over an uninterrupted span.

![Arrival profiles, captured power, placement, and angle versus spot diameter](passive-relay-100km.png)

## How we designed it

Let $a=0.325$ m be the transmitter radius, $b=0.50$ m the relay radius, and $R$ a test radius at the receiver plane. The two hop lengths are $z_1$ and $z_2$, with $L=z_1+z_2=100$ km and $k=2\pi/\lambda$. The Gaussian envelope at the transmitter stop is $\exp[-\beta(r/a)^2]$ and is given a converging quadratic phase $-kr^2/(2z_1)$. The launch envelope width is set by $\beta$; this phase curvature is a separate parameter.

For a hop between centered circular pupils, remove the quadratic propagation phases and scale each pupil radius to one. The remaining radial Fresnel operator is

$$[T_c g](v)=c\int_0^1 J_0(cuv)g(u)u\,du,\qquad c=\frac{k\,r_{\rm in} r_{\rm out}}{z}.$$

We normalize the field in the weighted norm $\int_0^1|g(u)|^2u\,du$. That norm gives power after accounting for the physical scaling of each disk. In standard scalar Fresnel propagation the incident wave carries a quadratic factor $+kr^2/(2z_1)$ at the relay. The full refocus applies a phase $-kr^2/(2f)$ with

$$\frac{1}{f}=\frac{1}{z_1}+\frac{1}{z_2}.$$

The outgoing phase is then $-kr^2/(2z_2)$ and cancels the input chirp of the second Fresnel integral. With only this one optic in the path, the end-to-end fraction within radius $R$ is

$$\eta(R)=\rho\,\|T_{c_2}T_{c_1}g\|^2,\qquad c_1=\frac{kab}{z_1},\quad c_2=\frac{kbR}{z_2},$$

where $g$ is the normalized launch envelope and $\rho$ is the optic's power throughput. The objective was to find the smallest $2R$ such that $\eta(R)\ge0.90$, varying both $z_1$ and $\beta$. The solution found is $z_1=72.402$ km, $z_2=27.598$ km, $\beta=1.31460$, and effective focal length $f=19.981$ km. The 1 m relay catches 94.66% of launched power; 92.77% leaves it; 90.62% arrives inside the 30 cm receiver. If the reference is moved upstream to include clipping of the ideal Gaussian at the transmitter stop, the stop itself transmits 92.79% and the corresponding collected fraction becomes about 84.1% before any other optics losses.

For the weaker configuration we set $1/f=1/z_1+t/z_2$ and tune $z_1$, $\beta$, and $t$ together. The best setting found in this search is $z_1=53.778$ km, $\beta=2.325$, and $t=0.15069$, with $f=45.756$ km. The outgoing wavefront converges more gently, which helps control angular spread. This setting minimizes the larger of the arrival diameter and the far-field angle after dividing each metric by its value for the 1 m direct Gaussian.

## A relay placement rule and a limit

Let $\sigma(c)$ be the largest singular value of $T_c$. In the radial model, any phase the relay applies between hops has operator norm one, so

$$\eta(R)\le\rho\,\sigma(c_1)^2\sigma(c_2)^2.$$

When $c_1=c_2$, both hops have the same normalized operator. Its principal mode is the best launch pupil; the quadratic relay passes that same normalized mode to the second hop. In this case the upper bound is attained exactly by that mode. The placement rule is $z_1=L a/(a+R)$ and the common bandwidth is $c=k b(a+R)/L$. For the 30 cm receiver this gives a station at **68.42 km**; its predicted maximum power is **906.1 mW/W**, and a tuned Gaussian at that site gives **905.7 mW/W**. Equal normalized coupling is an exact matching condition at this site. The site minimizing the actual arrival diameter can be different.

The product bound can also be used over a continuous interval of locations: $\sigma(c_1)$ decreases as the optic moves toward the receiver while $\sigma(c_2)$ increases. Bounding the first term at the left end of each interval and the second term at the right end gives an upper bound for all locations in that interval. Within the assumed radial model and with the chosen 65 cm / 1 m apertures, the resulting numerical lower bound for the diameter is **25.95 cm**, versus **27.70 cm** achieved using the Gaussian. To get 90% in the 30 cm receiver, the bound requires **at least 96.37 cm** of relay diameter, and a Gaussian with a quadratic optic achieves it with **97.75 cm**. The exact mode-matching recipe at 68.42 km needs **98.61 cm**. These numbers put limits on how much further phase engineering could help under these assumptions.

## Loss and the 10 m experiment

At the smallest-spot setting, a site optic must transmit or reflect **at least 97.33% of intercepted power** into the useful path to put 90% of the original launched power in the 30 cm receiver. The relay still beats the equal-area direct $D_{90}$ limit when throughput is above **95.99%**. Below **95.08%** throughput, 90% of launched power cannot reach the final plane even with an arbitrarily large receiver, because the relay misses some of the input beam. At 94% optic throughput the 30 cm receiver still collects 869 mW/W, but absolute $D_{90}$ is undefined. This is why the same denominator matters when evaluating a width. The 98% assumption must be measured on candidate hardware; the model does not predict that an actual optic reaches it.

For a 10 m proof of principle at the same 4 µm wavelength, divide transverse lengths by 100 and axial lengths and focal lengths by 10,000. This preserves both quadratic phase and the Fresnel diffraction operators. For the smallest-spot setup:

1. Put a **6.5 mm clear stop** at the transmitter and set the Gaussian envelope to **5.67 mm $1/e^2$ intensity diameter** there. Set the converging wavefront radius to **7.24 m** at that plane.
2. Place a focusing optic with **10.0 mm clear aperture** and **2.00 m effective focal length** at **7.24 m** from the transmitter. Use an opaque aperture screen around the test lens to exclude the direct bypass. The field model for a deployed folded relay assumes that uncaught light does not propagate along the receiver path.
3. Put the receiver plane **2.76 m** past the optic. Use a **3.0 mm** receiving aperture for bucket power, then remove it and measure the centered cumulative power for $D_{90}$. The predicted arrival $D_{90}$ is **2.77 mm** at 98% relay throughput. Measure the reference power after the launch stop and separately measure the optic's throughput.
4. Repeat with no relay and a **10.0 m** launch curvature radius for the direct Gaussian control. Use the same 6.5 mm stop and a **6.16 mm** Gaussian envelope diameter. Its predicted $D_{90}$ is **12.10 mm**. A direct **11.93 mm** clear aperture is the same-area control; the ideal single-span lower bound is **6.59 mm**.

The two-hop radial calculation was checked at 36 and 84 quadrature nodes, against the analytic centered Airy power for a focused uniform pupil, and against the exact equal-hop operator identity. An independent Cartesian Fresnel integral with explicit physical phases at 10 m returned 94.6615% relay capture, 90.6228% power in the 3 mm receiver, and 90.0001% inside the predicted $D_{90}$. This is a numerical cross-check; a laboratory run remains to be done.

## What could be new here?

- G. Goubau and F. Schwering, [*On the Guided Propagation of Electromagnetic Wave Beams*](https://doi.org/10.1109/TAP.1961.1144999) (1961): refocusing periodically to recover an optical wave mode is established prior work.
- H. Ajam et al., [*Optical IRSs: Power Scaling Law, Optimal Deployment, and Comparison with Relays*](https://arxiv.org/abs/2303.10124) (2023 preprint): the closest FSO reference found in this search. It explicitly studies the collected power, focusing phase profiles, the reflector aperture, and optimal placement, so the use of a passive focusing surface and optimization of where to put it cannot be claimed as new.
- D. Slepian, [*Prolate Spheroidal Wave Functions, Fourier Analysis and Uncertainty — IV*](https://doi.org/10.1002/j.1538-7305.1964.tb01037.x) (1964): the circular concentration modes are also established.

The research question is whether a **loss-accounted arrival diameter can be cut by more than half under the same clear aperture budget**, with an experimental check of where that advantage disappears as losses and misalignment are introduced. The matched-hop result and the interval bound give concrete design targets for that experiment. I did not find this exact equal-area and launched-power comparison in the papers checked. That is a candidate contribution, not a first-ever claim. The next evidence would be a scaled experiment with the same-area direct control and a measured throughput sweep around the predicted crossover.

[Reproduce the benchmark with the Python simulation](design-passive-relay-100km.py).
