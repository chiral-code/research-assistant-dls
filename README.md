<div align="center">

# 🧬 DLS Fibril Sizer

**Estimate the length of fibrils and other rod-like particles from dynamic light scattering data.**

[![tests](https://github.com/chiral-code/research-assistant-dls/actions/workflows/tests.yml/badge.svg)](https://github.com/chiral-code/research-assistant-dls/actions/workflows/tests.yml)
![python](https://img.shields.io/badge/python-3.9%2B-blue)
![license](https://img.shields.io/badge/license-MIT-green)
![status](https://img.shields.io/badge/status-prototype-orange)

<img src="docs/media/explainer.gif" alt="A rod grows from 0.1 to 5 µm while its DLS correlogram shifts to longer lag times; the sphere-equivalent size the instrument reports stays far smaller than the real length" width="820">

<sub>Schematic. A 3 µm fibril is reported as a ~500 nm "particle" by sphere-based DLS software.</sub>

</div>

---

## Why this exists

DLS instruments measure how fast particles diffuse, then convert that into the diameter of a **sphere** that would diffuse at the same rate. For globular proteins and nanoparticles that works. For fibrils it doesn't: a 10 nm wide, 3 µm long peptide fibril comes out as a ~500 nm "Z-average," which is neither its length nor its width.

DLS Fibril Sizer models the particles as **rigid rods** instead, takes the fibril diameter from an independent measurement (AFM height or TEM), and solves for length. It also tells you, in plain language, when the data or the model can't be trusted.

> **Status: prototype.** The fitting engine is verified on simulated data (see [Benchmark](#benchmark)). It has not yet been validated against AFM contour lengths of real samples. Treat results as estimates.

## Demo

<img src="docs/media/demo_fit.gif" alt="Fitting a simulated correlogram: the rod model overlays the data and returns a 3.01 µm median length with warnings about model limits" width="820">

<sub>Fitting a correlogram of 3 µm rods. The app recovers 3.01 µm, while the sphere model reports 522 nm, and it flags that this sample is outside the rigid-rod comfort zone.</sub>

## Features

| | Tool | You give it | You get |
|---|---|---|---|
| 📏 | **Rod mode** | Instrument Z-average + fibril diameter | Rigid-rod length, and how it shifts with diameter |
| 📈 | **Correlogram fit** | Raw g₂(τ) export (CSV, TXT, or pasted) + diameter | Median length, length spread, β, residuals, sphere Z-avg for comparison |
| 🧪 | **Simulator** | Length, diameter, polydispersity, noise | Synthetic g₂(τ) and what the instrument would report |
| ⚠️ | **Model limits** | Rod length, instrument geometry | qL vs. angle map showing where single-angle sizing is biased |

Every result carries warnings when the sample is outside the model's range: qL > 3, aspect ratio > 30, likely flexibility, poor fit, or runaway polydispersity.

<table>
<tr>
<td width="50%"><img src="docs/media/screenshot_rod_mode.png" alt="Rod mode tab converting a 900 nm Z-average into a 6.05 µm rod length"><br><sub><b>Rod mode:</b> a 900 nm Z-average with 10 nm fibrils implies ~6 µm rods.</sub></td>
<td width="50%"><img src="docs/media/screenshot_limits.png" alt="Model limits tab plotting qL against scattering angle with a qL = 3 threshold"><br><sub><b>Model limits:</b> a 1 µm rod is past qL = 3 at almost every angle.</sub></td>
</tr>
</table>

<details>
<summary><b>Simulator: watch the sphere model fall behind as rods get longer</b></summary>
<br>
<img src="docs/media/demo_simulate.gif" alt="Simulator tab sweeping median length from 0.1 to 10 µm" width="820">
</details>

## Quick start

```bash
git clone https://github.com/chiral-code/research-assistant-dls.git
cd research-assistant-dls
pip install -r requirements.txt
streamlit run app.py
```

A browser tab opens at `localhost:8501`. Set your instrument (angle, wavelength, solvent, temperature, viscosity) in the sidebar first.

### Your own data

Export the **raw correlation function** (not the size distribution) from your instrument software as two columns, lag time and g₂ (or g₂ − 1). Then in the **Fit correlogram** tab:

1. Upload or paste the file. Header lines and junk rows are skipped.
2. Set the τ unit (µs, ms, s, ns) and tick **g₂ − 1** if that's what you exported.
3. Enter the fibril diameter from AFM height or TEM.
4. Click **Fit**, then read the warnings before the number.

### As a Python library

```python
from dlsfibril import length_from_dh, fit_rod, parse_correlogram

# Rod mode: instrument Z-avg = 900 nm, AFM height = 10 nm, PBS at 25 C
L = length_from_dh(900e-9, 10e-9, eta=0.882e-3)          # 6.0e-6 m

# Direct fit to a raw correlogram
tau, g2 = parse_correlogram(open("run01.csv").read(), tau_unit="us")
res = fit_rod(tau, g2, d_m=10e-9)
print(f"{res.L_median_m * 1e6:.2f} um, spread {res.sigma_ln:.2f}")
for w in res.warnings:
    print("!", w)
```

## How it works

**Rod diffusion.** Translational and rotational diffusion of a rigid cylinder (Tirado & García de la Torre):

$$D_t = \frac{k_BT\,(\ln p + \nu)}{3\pi\eta L}, \qquad D_r = \frac{3k_BT\,(\ln p + \delta)}{\pi\eta L^3}, \qquad p = L/d$$

with end corrections ν = 0.312 + 0.565/p − 0.100/p² and δ = −0.662 + 0.917/p − 0.050/p².

**Forward model.** Lengths follow a lognormal distribution. Each length is weighted by how much light it scatters, N·M²·P(qL), where P is the thin-rod form factor

$$P(x) = \frac{2\,\mathrm{Si}(x)}{x} - \left[\frac{\sin(x/2)}{x/2}\right]^2, \qquad x = qL$$

so $g_1(\tau) = \sum_i w_i\, e^{-D_{t,i} q^2 \tau}$ and $g_2 = B\,(1 + \beta g_1^2)$.

**Fit.** Nonlinear least squares on g₂(τ) for median length, lognormal width, β and baseline, with the diameter held fixed. Because diameter enters only through ln(L/d), a rough AFM height is good enough.

## Benchmark

`python scripts/benchmark.py` simulates 20 noisy correlograms per condition (173°, 633 nm, water, 25 °C, 10 nm rods, σ = 0.3) and refits them.

<img src="docs/benchmark.png" alt="Length error vs noise and vs diameter error" width="820">

- **Correct diameter:** median length recovered within 2% at every noise level tested. Spread grows from under 1% (noise 0.0005) to about 4 to 9% (noise 0.01).
- **Diameter off by 2×:** length shifts ~15% for 3 µm rods and ~30% for 200 nm rods.
- **Inverting the instrument Z-average** gives an intensity-weighted quantity about 5 to 8% above the median.

Full table: [`docs/benchmark.md`](docs/benchmark.md).

⚠️ The simulator and the fitter share the same physics. This measures noise robustness and diameter sensitivity, **not** whether rigid rods describe real fibrils.

## Limits

- **One angle can't give both length and diameter.** Diameter must come from AFM or TEM.
- **qL > 3:** at 173° and 633 nm, 1/q ≈ 38 nm, so nearly every fibril is in this regime. Rotation and bending then add to the decay, and the translational-only model is biased. Multi-angle DLS (extrapolate Γ/q² to q → 0) is the fix.
- **Aspect ratio > 30:** the end corrections are extrapolated. The effect on length is small because ln p dominates.
- **Rigid rods only.** Many amyloid fibrils longer than ~1 µm are semi-flexible.
- **Dust and aggregates** dominate intensity-weighted data. Filter samples and watch the residual warning.

## Roadmap

- [ ] Validate against AFM contour lengths of the same fibril preparations
- [ ] Multi-angle fitting (Γ/q² vs q² extrapolation)
- [ ] Rotational coupling term for qL > 3
- [ ] Worm-like-chain model for semi-flexible fibrils
- [ ] Importers for common instrument export formats

## Project layout

```
dlsfibril/        physics.py   rod and sphere diffusion, rod-mode inversion, warnings
                  simulate.py  form factor, lognormal populations, g2(tau)
                  fit.py       cumulants and direct rod fit
                  io.py        two-column correlogram parser
app.py            Streamlit interface
scripts/          benchmark.py
tests/            pytest suite (runs on every push)
docs/             benchmark results, screenshots, GIFs
```

## Tests

```bash
pip install pytest
pytest
```

## Citation

If you use this software, please cite it. GitHub's **"Cite this repository"** button (right sidebar) gives APA and BibTeX from [`CITATION.cff`](CITATION.cff).

> Christian, A. (2026). *DLS Fibril Sizer: Rod-length estimation from dynamic light scattering* (Version 0.1.0) [Computer software]. https://github.com/chiral-code/research-assistant-dls

## References

- Tirado, M. M., & García de la Torre, J. (1979). Translational friction coefficients of rigid, symmetric top macromolecules. *J. Chem. Phys.* 71, 2581.
- Tirado, M. M., & García de la Torre, J. (1980). Rotational dynamics of rigid, symmetric top macromolecules. *J. Chem. Phys.* 73, 1986.
- ISO 22412:2017. Particle size analysis: Dynamic light scattering (DLS).

## Author

**Ande Christian** ([@chiral-code](https://github.com/chiral-code)). Independent project, grown out of characterizing peptide fibrils with DLS, AFM and Raman spectroscopy.

## License

MIT. See [LICENSE](LICENSE).
