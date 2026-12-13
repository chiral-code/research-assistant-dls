# DLS Fibril Sizer 🧬

Estimate the **length of fibrils and other rod-like particles** from dynamic light scattering (DLS) data.

Commercial DLS software converts the measured decay into a *sphere-equivalent* hydrodynamic diameter. For a 10 nm wide, 3 µm long fibril, that number comes out near 500 nm, which is neither the length nor the width. This project models the particles as rigid rods instead and makes the assumptions (and where they break) visible.

> **Status: prototype.** The fitting engine is tested on simulated data. It has not yet been validated against AFM or TEM lengths of real samples. Treat results as estimates.

## What it does

| Tool | Input | Output |
|---|---|---|
| **Rod mode** | Instrument Z-average + fibril diameter (AFM/TEM) | Rigid-rod length with the same translational diffusion |
| **Correlogram fit** | Raw g₂(τ) export + fibril diameter | Median length, length spread, β, fit quality, warnings |
| **Simulator** | Length, diameter, polydispersity, noise | Synthetic g₂(τ) and what the instrument would report |
| **Model limits** | Length, angle | qL map showing where single-angle sizing is biased |

Every result comes with plain-language warnings when the sample is outside the model's comfort zone (qL > 3, aspect ratio > 30, likely flexibility, poor fit).

## Quick start

```bash
git clone https://github.com/ponchokunroro-cyber/research-assistant-dls.git
cd research-assistant-dls
pip install -r requirements.txt
streamlit run app.py
```

A browser tab opens at `localhost:8501`.

### Use it as a library

```python
from dlsfibril import length_from_dh, fit_rod, parse_correlogram

# Rod mode: instrument says Z-avg = 900 nm, AFM height says 10 nm
L = length_from_dh(900e-9, 10e-9, eta=0.882e-3)   # ~6.0e-6 m

# Direct fit to a raw correlogram
tau, g2 = parse_correlogram(open("run01.csv").read(), tau_unit="us")
res = fit_rod(tau, g2, d_m=10e-9)
print(res.L_median_m, res.sigma_ln, res.warnings)
```

## Physics

**Translational and rotational diffusion of a rigid cylinder** (Tirado & García de la Torre):

$$D_t = \frac{k_BT\,(\ln p + \nu)}{3\pi\eta L}, \qquad D_r = \frac{3k_BT\,(\ln p + \delta)}{\pi\eta L^3}, \qquad p = L/d$$

with end corrections ν = 0.312 + 0.565/p − 0.100/p² and δ = −0.662 + 0.917/p − 0.050/p².

**Forward model.** Lengths follow a lognormal distribution. Each length bin is weighted by its scattered intensity, N·M²·P(qL), using the thin-rod form factor P(x) = 2Si(x)/x − [sin(x/2)/(x/2)]². Then g₁(τ) = Σ wᵢ exp(−D_t,ᵢ q² τ) and g₂ = B(1 + β g₁²).

**Fit.** Nonlinear least squares on g₂(τ) for median length, lognormal width, β and baseline, with the diameter held fixed.

## Benchmark

`python scripts/benchmark.py` simulates 20 noisy correlograms per condition (173°, 633 nm, water, 25 °C, 10 nm rods, σ = 0.3) and refits them.

![benchmark](docs/benchmark.png)

Summary (full table in [`docs/benchmark.md`](docs/benchmark.md)):

- **Correct diameter:** median length is recovered within 2% at every noise level tested. Spread grows from <1% (noise 0.0005) to ~4 to 9% (noise 0.01).
- **Diameter off by 2×:** length shifts ~15% for 3 µm rods and ~30% for 200 nm rods. Get the diameter from AFM or TEM.
- **Inverting the instrument Z-average** gives a different (intensity-weighted) quantity, ~5 to 8% above the median here.

⚠️ The simulator and fitter share the same physics, so this measures noise robustness and diameter sensitivity, **not** whether rigid rods describe real fibrils.

## Limits (read these)

- **One angle cannot give both length and diameter.** Diameter must come from AFM height or TEM.
- **qL > 3:** at 173° and 633 nm, 1/q ≈ 38 nm, so almost every fibril is in this regime. Rotation and bending then contribute to the decay and the translational-only model is biased. Multi-angle DLS (extrapolate Γ/q² to q → 0) is the fix.
- **Aspect ratio > 30:** the end corrections are extrapolated. The effect on length is small because ln p dominates.
- **Rigid rods only.** Many amyloid fibrils longer than ~1 µm are semi-flexible. A worm-like-chain model is on the roadmap.
- **Aggregates and dust** dominate intensity-weighted data. Filter samples and watch the residual warning.

## Roadmap

- [ ] Validate against AFM contour lengths of the same fibril prep
- [ ] Multi-angle fitting (Γ/q² vs q² extrapolation)
- [ ] Rotational coupling term for qL > 3
- [ ] Worm-like-chain model for semi-flexible fibrils
- [ ] Importers for common instrument export formats

## Tests

```bash
pip install pytest
pytest
```

## References

- Tirado, M. M., & García de la Torre, J. (1979). Translational friction coefficients of rigid, symmetric top macromolecules. *J. Chem. Phys.* 71, 2581.
- Tirado, M. M., & García de la Torre, J. (1980). Rotational dynamics of rigid, symmetric top macromolecules. *J. Chem. Phys.* 73, 1986.
- ISO 22412:2017, Particle size analysis: Dynamic light scattering.

## Author

Ande Christian. Built as an independent project on sizing peptide fibrils characterized with DLS, AFM and Raman.

## License

MIT. See [LICENSE](LICENSE).
