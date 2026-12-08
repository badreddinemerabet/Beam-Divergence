# Compact phase plates and relay placement at 4 µm

Moving the relay from 20% to 72% of a simulated 500 km link increased average power at the destination by **8.84 dB with an active relay** and **0.37 dB with a passive relay**. The active relay's end-to-end PAM8 bit error rate fell from 10.99% to 0.51%. The percentages measure distance from the ground transmitter. At 500 km they place the relay 100 km and 360 km along the link, respectively.

## Measurements and eye diagrams

Each JSON file covers five link lengths (100, 200, 300, 400 and 500 km). Each eye diagram has one row per distance and columns for the direct link, passive relay and active relay.

| Placement | Measurements | OOK eyes | PAM4 eyes | PAM8 eyes |
|---|---|---|---|---|
| Fixed 20 km | [JSON](results/fixed-20km/results.json) · [Gaussian comparison](results/fixed-20km/comparison.txt) | [OOK](results/fixed-20km/ook-eyes.png) | [PAM4](results/fixed-20km/pam4-eyes.png) | [PAM8](results/fixed-20km/pam8-eyes.png) |
| 20% of link | [JSON](results/20pct/results.json) | [OOK](results/20pct/ook-eyes.png) | [PAM4](results/20pct/pam4-eyes.png) | [PAM8](results/20pct/pam8-eyes.png) |
| 72% of link | [JSON](results/72pct/results.json) | [OOK](results/72pct/ook-eyes.png) | [PAM4](results/72pct/pam4-eyes.png) | [PAM8](results/72pct/pam8-eyes.png) |

### 500 km benchmark

| Optical path | Average power at destination aperture | OOK bit errors | PAM4 BER | PAM8 BER |
|---|---:|---:|---:|---:|
| Direct | −25.67 dBm | 37,342 | 22.09% | 33.25% |
| Passive at 20% | −20.93 dBm | 0 | 3.21% | 13.94% |
| Passive at 72% | −20.56 dBm | 0 | 2.39% | 12.70% |
| Active at 20% | −20.02 dBm | 0 | 1.44% | 10.99% |
| Active at 72% | −11.18 dBm | 0 | 0 observed | 0.51% |

Each case uses 1,048,576 symbols. That gives 1,048,576 tested bits for OOK, twice as many for PAM4 and three times as many for PAM8. BER compares the destination bits to the original ground bits, including any errors introduced at the active relay. Zero observed errors describes this finite run.

## Optical and communication setup

- The ground transmitter images the output of the original compact phase plates onto a 65 cm aperture. A coherent Gaussian illuminates plate 1 with a 13.382 mm input diameter at the 1/e² intensity level. The gap between plates is 112.5 mm. The simulation uses the saved radial optical path differences in [plate 1](../compact-45cm-mask-1.dat) and [plate 2](../compact-45cm-mask-2.dat).
- The destination has a 30 cm aperture. The passive 1 m relay refocuses the incident field with 98% optical throughput. The active 1 m relay detects the symbols, makes hard decisions and drives a fresh transmitter with its own copy of the compact plates. The external focus is adjusted to each hop.
- OOK, PAM4 and PAM8 use 1 Gbaud and equally spaced optical power levels from 0.01 to 1 mW. Each transmitting aperture launches 0.505 mW on average. The receiver model includes bandwidth limits, thermal noise, shot noise and 50% aperture-to-detector coupling.
- The planes are aligned in free space. The calculation omits atmospheric loss, turbulence and pointing errors. The positions specify optical path lengths. Deployment and platform feasibility are outside the model.

## Reproduce the figures and measurements

From the repository root, run with Python 3.10 or later.

```sh
python -m pip install -r requirements.txt
cd outputs/midir-beam-divergence/relay-placement
python fixed_relay.py
python fractional_relay.py --percent 20
python fractional_relay.py --percent 72
```

The fixed run uses the [Gaussian reference measurements and receiver model](references/) and writes to `results/fixed-20km/`. Each percentage run reads that fixed reference and writes to its own folder. To test another position, pass an integer percentage from 1 to 99. The scripts check numerical convergence and consistency with a separate 100 km optical benchmark.

[compact_pupil.py](compact_pupil.py) propagates the field through the plate pair. [fixed_relay.py](fixed_relay.py) propagates the resulting complex field through each link and runs the fixed reference. [fractional_relay.py](fractional_relay.py) varies the relay position while reusing the reference symbols and noise realizations.

## Reading the JSON

`optical_channels` contains aperture collection fractions. For an active link, `first_hop` is ground-to-relay capture and `active` is relay-to-destination capture from the regenerated transmitter. The fixed result also records the common first hop in `ground_to_relay_fraction`. In the percentage runs, `received_dBm` uses average optical power at the destination aperture, before detector coupling. `change_from_fixed_20km_dB` is relative to the fixed 20 km relay.

`measurements` contains end-to-end bit and symbol error counts and rates. The active rows in the percentage runs also report the relay's own decisions under `first_hop`. The eye plots display receiver current normalized to the modulation swing.
