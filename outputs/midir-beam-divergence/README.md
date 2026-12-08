# Mid-infrared beam divergence at 4 µm

This folder contains the Fresnel simulations, optical designs, data, and figures for a 4 µm free-space optical communication study. The results are simulations. The ground-to-LEO study uses illustrative phase screens; the scaled bench procedures have not been run as hardware experiments.

| Study | Start here |
| --- | --- |
| Relay placement at 4 µm, 100–500 km | [Fixed 20 km, 20% and 72% placements with OOK, PAM4 and PAM8](relay-placement/) |
| Gaussian, Laguerre–Gaussian, Hermite–Gaussian, Airy, Bessel–Gaussian, and top-hat baselines | [Benchmark catalog](beam-benchmark-catalog.md) · [How we made and tuned each beam](how-we-made-and-tuned-each-beam.md) |
| Finite apertures and diffraction | [Minimum 90%-power diameter](minimum-d90-beam-design.md) · [Joint arrival diameter and far-field angle](joint-diffraction-beam-derivation.md) |
| 100 km relay simulation | [Design and 10 m bench procedure](passive-relay-100km-design.md) · [Optical layout](passive-relay-layout.svg) · [Lens mount](relay-mount-100km.svg) · [Ground-to-LEO layouts](ground-to-leo-relay-layout.svg) |
| 500 km direct ground-to-LEO link | [Three-pattern design, controls, and bench plan](direct-coherence-diversity-research.md) · [Benchmark figure](direct-coherence-diversity-benchmark.png) · [Pupil coefficients](direct-coherence-diversity-benchmark.npz) |
| Presentation decks | [Arrival intensity and measurements](mid-ir-beam-arrival-benchmarks.pptx) · [Propagation maps](mid-ir-2d-irradiance-maps.pptx) |

## Reproduce key simulations

Run from the repository root with Python and the packages in [the repository requirements](../../requirements.txt):

```sh
python -m pip install -r requirements.txt
python outputs/midir-beam-divergence/design-passive-relay-100km.py
python outputs/midir-beam-divergence/design-direct-coherence-diversity.py
```

The scripts print the numerical results and write their figures and data beside the source. For the earlier Fresnel examples, run `fresnel-simulator.ps1` and `fresnel-beam-comparison.ps1` in PowerShell. The [tools directory](tools/) contains the supporting Python scripts for the schematics, historical phase mask figures, and launch sweep. Run those from the repository root; `compute-phase-mask-effect.py` generates the input used by `render-phase-mask-effect.py`.

The earlier link studies use different conventions for normalizing receiver power. Check whether each table is per watt incident before clipping or per watt launched after clipping. The [direct link report](direct-coherence-diversity-research.md) states which aperture, angle, turbulence and throughput assumptions apply to its results.


## Propagation maps and compact phase plates

Run these commands from the repository root.

    python outputs/midir-beam-divergence/tools/plot-compact-phase-plates.py
    python outputs/midir-beam-divergence/tools/plot-beam-propagation-maps.py
    python outputs/midir-beam-divergence/tools/plot-research-propagation-maps.py
    python outputs/midir-beam-divergence/tools/illustrate-compact-plate-link.py --receiver-diameter 0.90
    python outputs/midir-beam-divergence/tools/measure-compact-receiver.py

The two propagation commands generate the benchmark maps followed by the later research cases and combine them into beam-propagation-maps/mid-ir-2d-propagation-maps.pdf. Intermediate figures and PDFs are written under tools/propagation-atlas/. The compact-plate measurement command prints FWHM, D50, D80, D90 and receiver power for centered 30 cm and 90 cm openings at 100 km. Its dB values use power entering the design as the reference. The illustration command accepts the receiver diameter in meters.
