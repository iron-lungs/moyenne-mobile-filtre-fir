# Moving average and FIR filter: smoothing a noisy signal

*From averaging a few points to the Z-transform: an educational project in MATLAB and Python.*

🇫🇷 [Version française](README.md)

![Bias-variance trade-off](results/matlab/fig3_eqm.png)

> The code, comments, figures and the guided course are in **French**; this page summarises everything in English. The maths and code are language-independent: function names such as `moyenne_mobile` (moving average), `reponse_frequentielle` (frequency response) and `eqm` (mean squared error) are easy to follow.

---

## Goal

Every measurement is noisy. The simplest way to see through the noise is to **average neighbouring samples**: this is the **moving average**. This repository shows that this everyday trick is a genuine **digital filter**, and answers four questions:

1. **How much** does it reduce noise?
2. **What does it cost** (delay, signal distortion)?
3. **Which window length** should be chosen? *There is an optimum, and it can be computed.*
4. **What does the Z-transform** tell us? *The filter is a simple polynomial whose zeros on the unit circle explain all of its behaviour.*

**Audience:** second-year undergraduates (physics, maths, engineering) and curious readers. Prerequisites: geometric series, complex numbers ($e^{i\theta}$), variance.

---

## Physical intuition

Picture a thermometer whose display jitters by ±0.1 °C. To read the true temperature, you naturally average the latest readings. Three effects appear:

* **Noise decreases.** Averaging $M$ independent values divides their variance by $M$.
* **The output lags.** The average of the last $M$ samples describes what happened in the *middle* of the window, $(M-1)/2$ samples ago.
* **The signal is distorted.** Fast variations get rounded off. A window exactly one oscillation period long erases the oscillation completely.

A short window lets noise through; a long window distorts the signal. In between lies an **optimum**: the **bias-variance trade-off**.

---

## The maths in brief

**Model:** a sampled sinusoid plus white Gaussian noise of variance $\sigma^2$:

$$x[n] = A\sin\left(2\pi f_0 \frac{n}{f_s}\right) + b[n].$$

**Filter:** the causal moving average of length $M$ is a convolution:

$$y[n] = \frac{1}{M}\sum_{k=0}^{M-1} x[n-k].$$

**Z-transform:** a one-sample delay is a multiplication by $z^{-1}$, so

$$H(z) = \frac{1}{M}\sum_{k=0}^{M-1} z^{-k} = \frac{1}{M}\,\frac{1 - z^{-M}}{1 - z^{-1}}.$$

The zeros $z_k = e^{2i\pi k/M}$ ($k = 1, \dots, M-1$) lie on the unit circle, and the only pole is at $z = 0$: the filter is always stable.

**Frequency response** (on the unit circle, $z = e^{2i\pi f/f_s}$):

$$H(f) = \underbrace{\frac{\sin(\pi f M/f_s)}{M\sin(\pi f/f_s)}}_{\text{gain: low-pass}}\ \underbrace{e^{-i\pi f(M-1)/f_s}}_{\text{delay of } (M-1)/2}.$$

**Bias-variance trade-off:** the mean squared error with respect to the clean signal is

$$\text{MSE}(M) = \underbrace{\frac{\sigma^2}{M}}_{\text{residual noise}} + \underbrace{\frac{A^2}{2}\big|H(f_0) - 1\big|^2}_{\text{signal distortion}},$$

which gives the scaling law, for a centred window,

$$M_{\text{opt}} \approx \left(\frac{18\,\sigma^2}{A^2}\right)^{1/5}\left(\frac{f_s}{\pi f_0}\right)^{4/5}.$$

The full derivations are in [`docs/theorie.md`](docs/theorie.md) (in French).

---

## Numerical method

* The moving average is computed as an exact **convolution** (`conv` / `np.convolve`, `valid` mode).
* Two versions: **causal** (past only, as in real time) and **centred** (past and future, odd $M$). They separate the effect of the delay from that of the attenuation.
* Incomplete windows at the edges yield `NaN`: no values are invented.
* The error is measured against the **clean** signal, and every measured quantity is compared with a **theoretical formula**.
* The random seed is fixed and all parameters live in one place: the results are reproducible.
* **No MATLAB toolbox** is required (tested with R2017a).

Default parameters: $A = 1$, $f_0 = 10$ Hz, 200 samples per period ($f_s = 2000$ Hz), duration 1 s, $\sigma^2 = 0.01$, seed 2019.

---

## Repository layout

| Path | Content |
|---|---|
| `src/matlab/` | MATLAB functions; `run_all.m` reproduces every figure |
| `src/python/` | Python port (`moyenne_mobile.py`); `run_all.py` reproduces every figure |
| `notebooks/` | Guided course: Jupyter notebook (Python) and MATLAB cell script |
| `tests/` | Physics tests: 14 in MATLAB, 20 in Python |
| `results/` | Figures and `eqm.csv` produced by each language |
| `docs/` | Theory, common pitfalls, extensions |

---

## Installation and reproduction

**MATLAB** (R2017a or later, no toolbox):

```matlab
cd src/matlab
run_all                      % computes, displays and saves the 7 figures to results/matlab/
cd ../..
runtests('tests/matlab')     % 14 tests, all must pass
```

**Python** (3.10 or later, tested with 3.12):

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate    macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt
python src/python/run_all.py # saves the 7 figures to results/python/ (--afficher to display them)
pytest                       # 20 tests, all must pass
jupyter notebook notebooks/cours_moyenne_mobile.ipynb
```

**Expected numbers**

| Quantity | Theory | MATLAB | Python |
|---|---|---|---|
| MSE without filter ($\approx \sigma^2$) | $1.0\cdot10^{-2}$ | $9.8\cdot10^{-3}$ | $9.6\cdot10^{-3}$ |
| Optimal $M$, **centred** | 19 | 19 | 17 |
| Minimum MSE, centred | $6.3\cdot10^{-4}$ | $6.0\cdot10^{-4}$ | $5.3\cdot10^{-4}$ |
| Optimal $M$, **causal** | 3 | 3 | 3 |

MATLAB and Python use different random generators, so their noise draws differ and the measured values scatter slightly around the theory.

---

## Expected figures

All figures are in `results/matlab/` and `results/python/`.

| Figure | What it shows |
|---|---|
| `fig1_signaux.png` | A 10 Hz sinusoid and a two-frequency signal buried in white noise |
| `fig2_lissage.png` | The causal average **lags**; the centred one does not lag but **attenuates** for large $M$; on the composite signal the 20 Hz harmonic is attenuated more than the 10 Hz fundamental |
| `fig3_eqm.png` | MSE versus $M$: measurements (dots) match the theory (lines) with no fitting; optimum near $M = 19$ |
| `fig4_reponse_frequentielle.png` | Low-pass gain with zeros at $f = k f_s/M$ and sidelobes around −13 dB |
| `fig5_poles_zeros.png` | z-plane for $M = 9$: 8 zeros on the unit circle, a pole of order 8 at the origin |
| `fig6_filter.png` | Our implementation equals MATLAB `filter` / SciPy `lfilter`, except during the initial transient |
| `fig7_transformee_z.png` | Hand-computed Z-transform of $[1,2,1,2,1]$: convolution equals polynomial multiplication |

![Smoothing](results/matlab/fig2_lissage.png)

---

## Going further

The details are in [`docs/extensions.md`](docs/extensions.md):

1. Exponential moving average: the discrete RC circuit, and the move from FIR to IIR.
2. Weighted windows (triangular, Hann, Gaussian).
3. The Savitzky-Golay filter: smoothing a spectral line without flattening its peak.
4. Real data (smartphone accelerometer) and coloured noise.
5. Wiener and Kalman filters.

Common mistakes are listed in [`docs/erreurs_classiques.md`](docs/erreurs_classiques.md).

---

## References

* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed., Pearson, 2010.
* S. W. Smith, *The Scientist and Engineer's Guide to Digital Signal Processing*, ch. 15, "Moving Average Filters": <https://www.dspguide.com/ch15.htm>.
* The full list is in [`docs/theorie.md`](docs/theorie.md#6-références).

## License

MIT (see [`LICENSE`](LICENSE)). Author: **iron-lungs**.
