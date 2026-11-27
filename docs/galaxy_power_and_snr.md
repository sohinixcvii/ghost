# Galaxy power spectrum and SNR: why the numbers look the way they do

**Date:** 2026-09-23
**Run examined:** `20260901_155921` (`outputs/runs/sim_20260901_155921.json`,
commit `3955fb9`): z = 6.5–7.5, 256² × 186 cells, 486.33 × 486.33 × 353.35 Mpc,
lightcone estimator (3 sub-bands of 62 slices, 117.8 Mpc each),
`GALAXY_WEIGHTING = "number"`, `--noise-model physical --mode-weighted`.
**Scripts:** `docs/checks/galaxy_power_check.py` (laptop, no data needed),
`docs/checks/measure_galaxy_bias.py` (cluster, reads `lightcone_data.h5`).

---

## 1. Summary

| Question | Answer |
|---|---|
| Is the **intrinsic** galaxy power spectrum too low? | **No.** It is 5.5 × 10³ – 6.3 × 10⁴ Mpc³, which is **1.1–1.8× *above*** what a b = 6.28 linear model gives through the same estimator. The estimator is unbiased (§2.2). The excess over Sheth-Tormen is open (§2.3). |
| Is the **observed** (photo-z damped) galaxy power too low? | **Yes, astronomically, and that is the correct result for the adopted σ_z.** In the first usable bin the damping factor on P_gal is W² ≈ 10⁻⁸⁷ (§3). |
| Why is the SNR ≈ 10⁻⁴³? | The foreground wedge removes every k_∥ below 0.157 Mpc⁻¹, and at σ_z = 0.256 photo-z smearing leaves W(0.157) = e^−100 ≈ 3 × 10⁻⁴⁴ there. The per-band SNR is that single number times a factor of 2–5 (§3, Table 3). |
| Is either a code bug? | No, but two bookkeeping issues came up, both small at the current σ_z (§4). Neither changes the conclusion. |

The two "low" results come from the same source. Photo-z smearing wipes out
the galaxy field's line-of-sight structure on every scale the 21 cm
foreground wedge leaves usable. Nothing in the simulation or the estimator is
suppressing power.

---

## 2. The intrinsic galaxy power spectrum is not low

### 2.1 What was measured

From `fig15_power_spectra_1d.pdf` (galaxy panel, "all modes", the sub-band
at z_eff = 6.977). Values were read off the plot, so they carry about ±10 %:

| k [Mpc⁻¹] | 0.066 | 0.090 | 0.125 | 0.175 | 0.24 | 0.33 | 0.46 | 0.63 | 0.87 | 1.20 | 1.65 | 2.20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P_gal [Mpc³] | 63 000 | 30 000 | 29 500 | 19 000 | 14 500 | 12 200 | 10 000 | 8 300 | 7 100 | 6 200 | 5 700 | 5 500 |

At high k the spectrum levels off at the shot noise, 1/n̄ = 5 446 Mpc³
(n̄ = 1.836 × 10⁻⁴ Mpc⁻³ = 21 121 selected galaxies / (486.33 Mpc)³). That is
the expected behaviour: **P_gal can never fall below 1/n̄**, so for this
sample ~5 × 10³ Mpc³ is the floor.

### 2.2 Validation: the estimator recovers a known input

`docs/checks/galaxy_power_check.py`:

1. Computes P_lin(k, z = 6.977) with CAMB for the run's cosmology
   (σ₈ = 0.811). The growth factor gives P_lin(z)/P_lin(0) = 0.0256.
2. Builds the linear expectation
   P_model = b² P_lin (1 + 2β/3 + β²/5) + 1/n̄ with b = 6.281 and β = 0.1588.
3. Draws a **lognormal galaxy field with exactly that power** on the run's
   grid (256² × 186, 1.90 Mpc cells) and **Poisson-samples** it at the run's
   n̄. That gives 15 238 galaxies, against 15 346 expected in the 353 Mpc slab.
4. Pushes the synthetic field through **the pipeline's own**
   `compute_subband_power_spectra` (per-slice means, Blackman-Harris taper,
   8 MHz bands) and `spherically_average_spectra`.

| k [Mpc⁻¹] | linear model + shot | synthetic, pipeline estimator | production run | run / synthetic |
|---|---|---|---|---|
| 0.067 | 25 623 | 48 935 | 60 984 | 1.25 |
| 0.092 | 19 219 | 20 063 | 29 965 | 1.49 |
| 0.127 | 13 252 | 17 259 | 28 980 | 1.68 |
| 0.174 | 9 827 | 10 406 | 19 089 | 1.83 |
| 0.240 | 7 754 | 7 995 | 14 501 | 1.81 |
| 0.330 | 6 644 | 6 651 | 12 194 | 1.83 |
| 0.455 | 6 047 | 5 906 | 10 072 | 1.71 |
| 0.625 | 5 740 | 5 602 | 8 335 | 1.49 |
| 0.861 | 5 586 | 5 472 | 7 137 | 1.30 |
| 1.185 | 5 512 | 5 326 | 6 234 | 1.17 |
| 1.630 | 5 476 | 5 223 | 5 718 | 1.09 |
| 2.244 | 5 460 | 5 184 | 5 500 | 1.06 |

What this shows:

- **The estimator is unbiased.** For k ≥ 0.09 Mpc⁻¹ the synthetic spectrum
  matches the model within ~5 %. The lowest bin reads 1.9× high in the
  synthetic too. That comes from the bin-centre k assignment on a steep
  spectrum, taper leakage, and very few modes in a 117.8 Mpc deep band, so
  the production run's lowest bin should be compared with the synthetic
  column, not the model column.
- **Normalisation, units and the FFT conventions are correct.** A factor of
  (2π)³, h³ or N-cells would show up as orders of magnitude, not ≤ 2×.
- **The production spectrum is *above* the b = 6.28 expectation** at every k.
  After subtracting shot noise, the clustering part is 2–7× the b = 6.28
  prediction, and the ratio rises with k up to about 0.5 Mpc⁻¹:

  | k [Mpc⁻¹] | P_gal − 1/n̄ (run) | same, synthetic | ratio | implied b |
  |---|---|---|---|---|
  | 0.127 | 23 530 | 12 060 | 2.0 | ≈ 8.8 |
  | 0.240 | 9 055 | 2 795 | 3.2 | ≈ 11.3 |
  | 0.330 | 6 750 | 1 450 | 4.7 | ≈ 13.5 |
  | 0.455 | 4 630 | 706 | 6.6 | ≈ 16 |

  The excess is **not white**. The difference between the run and the
  synthetic falls smoothly from 1.2 × 10⁴ at k = 0.13 to 3 × 10² at k = 2.2,
  so extra Poisson-like noise cannot explain it. It is extra clustering.

### 2.3 Why the clustering is higher than b = 6.28 predicts: open

The adopted b_g = 6.28 is a **prediction**: the mean Sheth-Tormen bias of the
selected halo masses (`analysis.effective_galaxy_bias`, with `hmf` at its
default cosmology). It was never measured from the field. The candidates,
none of which is confirmed:

1. **Non-linear, scale-dependent bias of rare peaks.** The selected halos
   are high-σ peaks at z = 7 (per-halo b = 3.8–12.0 across the sample). The matter field
   here is still linear: halofit and linear agree to < 0.3 % at k ≤ 0.9. But
   second-order bias terms scale with b₂ and are large for such peaks, and
   they grow with k. This fits a ratio that rises with k.
2. **The sample is more biased than its masses imply.** Selection is by SFR,
   not mass. Any environment dependence of the 21cmFAST SFR (scatter
   correlated with density, or with feedback) makes the SFR-selected sample
   more clustered than a mass-selected one of the same mass distribution.
3. **The Sheth-Tormen calibration does not fit the 21cmFAST v4 halo
   sampler.** The sampler's clustering is built in by construction, and
   Sheth-Tormen at z = 7 and ν ≳ 3 is an extrapolation.
4. **Sample variance at k < 0.13.** Each band has only a handful of modes
   there. This affects the first two or three bins only.

**Deciding test:** `docs/checks/measure_galaxy_bias.py` measures
b_x(k) = P_gm/P_mm, b_auto(k) = √((P_gg − 1/n̄)/P_mm) and r_gm(k) directly
from the lightcone density field stored in `lightcone_data.h5`. It runs on
the cluster; the data are not on the workstation. How to read it:

- **b_x flat at ≈ 6.3, with b_auto > b_x:** Sheth-Tormen is right and the
  excess is in the auto-spectrum only, i.e. non-Poisson stochasticity.
- **b_x flat at ≈ 9–11:** the sample really is more biased than its masses
  imply, which points to (2) or (3).
- **b_x rising with k:** scale-dependent bias, (1).
This is `TODO.md` P4 ("measure bias directly from the field"), which is a
physics decision and deliberately left open here.

The consequence for the forecast is modest. β = f/b and the bias used in any
analytic cross-check would change, but at the current σ_z the bias enters the
SNR (§3) only through an O(1) prefactor on a 10⁻⁴³ number.

### 2.4 Why P_gal may *look* low anyway

- **Units.** The pipeline uses Mpc³, not (Mpc/h)³. 5 446 Mpc³ = 1 664 (Mpc/h)³,
  so quoted in h-units the numbers look another 3.3× smaller.
- **Different units from P_21.** P_21 is in mK² Mpc³ and reaches 4 × 10⁵. The
  two spectra are not on a common scale, so side-by-side colour bars
  (`fig14`) are not a like-for-like comparison.
- **Compressed colour scale.** The `fig14`/`fig16` galaxy panels span only
  10^3.6–10^4.8, because the shot-noise floor squeezes the dynamic range.
- **In dimensionless units it is large.** Δ²_gal = k³P/2π² runs from 0.9 at
  k = 0.066 to ~3 000 at k = 2.2. It is shot-noise dominated for
  k ≳ 0.3 Mpc⁻¹, as a sparse tracer must be.
- **The damped spectrum.** Everything in `fig19` and the SNR uses P_gal × W²,
  which is covered in §3. That is the number that really is ~10⁻⁸⁰.

---

## 3. Why the SNR is ≈ 10⁻⁴³

### 3.1 The mechanism

Two cuts act on opposite ends of the k_∥ axis:

- **Foreground wedge (21 cm side):** a bin is usable only if
  k_∥ > m k_⊥ + 0.0677 Mpc⁻¹, where m ≈ 3.0–3.3 is the horizon slope. This
  removes **low** k_∥.
- **Photo-z smearing (galaxy side):** the cross-power is multiplied by
  W(k_∥) = exp(−k_∥² σ_r² / 2), with σ_r = c σ_z / H(z). This removes
  **high** k_∥, with a 1/e scale of 1/σ_r.

With σ_z = 0.256 (0.032 × (1+z), Allen et al. 2026), σ_r ≈ 90 Mpc and
1/σ_r = 0.011 Mpc⁻¹. The wedge floor is ten times higher, so **no bin
survives both cuts.**

### 3.2 The numbers, per sub-band

The band geometry sets which bins exist. Each band is 117.8 Mpc deep, so
Δk_∥ = 2π/117.8 = 0.0533 Mpc⁻¹, and the modes sit at k_∥ = 0.053, 0.107,
0.160, … Mpc⁻¹, landing in log bins centred at 0.0554, 0.1036, 0.1573,
0.1939, … Transverse bins centred above ~0.11–0.15 Mpc⁻¹ have **infinite
noise**, because no HERA baseline samples them (physical noise model), and
k_⊥ = 0.0136 is the lowest populated bin.

The smallest wedge floor is therefore 3.14 × 0.0136 + 0.0677 = 0.110 Mpc⁻¹
at z = 6.98. That excludes the 0.1036 row, so the first usable row is
**k_∥ = 0.1573**.

Table 3 (bin edges, wedge and noise masks rebuilt with the pipeline's own
functions for each band's geometry):

| Band | z_eff | σ_r [Mpc] | wedge slope | first usable bin (k_⊥, k_∥) | W there | reported band SNR | SNR / W |
|---|---|---|---|---|---|---|---|
| 0 | 6.652 | 95.73 | 3.039 | (0.0136, 0.1573) | 5.4 × 10⁻⁵⁰ | 1.3 × 10⁻⁴⁹ | 2.4 |
| 1 | 6.977 | 89.97 | 3.144 | (0.0136, 0.1573) | 3.1 × 10⁻⁴⁴ | 1.1 × 10⁻⁴³ | 3.5 |
| 2 | 7.323 | 84.44 | 3.253 | (0.0136, 0.1573) | 4.7 × 10⁻³⁹ | 2.4 × 10⁻³⁸ | 5.2 |

**The whole SNR is one bin's photo-z kernel times an O(1) factor.** Every
other usable bin has larger k_∥ and so a smaller W. Mode weighting, the noise
model, the bias and the 21 cm amplitude only move that O(1) factor. The
bands differ only because σ_r shrinks as H(z) grows. The combined
2.4 × 10⁻³⁸ is simply band 2.

The derived quantities in `pipeline_summary.json` fit the same picture:
`cosmic_variance_fraction` = 7.8 × 10⁻⁸⁹ ≈ W², and `photoz_kernel_first_bin`
= 0.029 is W at k_∥ = 0.0296, which is an **empty** bin centre below the
band's fundamental mode.

### 3.3 What it would take

For W = 0.5 at the first usable bin (k_∥ = 0.157 Mpc⁻¹) you need
σ_r ≤ 7.5 Mpc, i.e. **σ_z ≤ 0.021 (σ_z/(1+z) ≤ 0.0027)**. That is
spectroscopic or narrow-band precision, about 12× better than the adopted
Euclid photo-z. It is not a small tweak.

The other levers act on the wedge side rather than on σ_z: a smaller
buffer, working inside the wedge after foreground removal
(`src/foregrounds.py`), or longer sub-bands to push Δk_∥ down (the
sub-band length is tied to the noise bandwidth, P0.4). These are the
strategy questions left open, and they are recorded in `TODO.md`.

To map the transition on the real spectra (cached, so it takes seconds):

```bash
python run_pipeline.py --sim skip --analysis skip --plots none \
  --noise-model physical --mode-weighted \
  --sweep-sigma-z 0 0.005 0.01 0.02 0.03 0.05 0.1 0.256
# → outputs/sigma_z_sweep.json, one row per σ_z
```

The σ_z → 0 row is the ceiling set by the 21 cm noise and the wedge alone.

---

## 4. Bookkeeping issues found during the check

Neither affects any number above at σ_z = 0.256. Both matter for the σ_z
sweep at small σ_z, and both are filed in `TODO.md` P1.

### 4.1 Galaxy shot noise is counted twice in σ_× — fixed 2026-09-23

> **Fixed** (`TODO.md` P1.5). For a count field the budget now uses
> σ_gal = max(P_gal − 1/n̄, 0) W² + 1/n̄. The production SNR is unchanged at
> the quoted precision, because W ≈ 0 wherever the wedge allows modes. The
> correction matters for small-σ_z sweep rows.

`cross_power_snr` sets σ_gal = |P_gal,obs| + 1/n̄, with P_gal,obs = P_gal W².
With `GALAXY_WEIGHTING = "number"` (since 2026-09-01), the measured P_gal is
a Poisson-sampled field and **already contains** ~1/n̄. At W → 1 the shot
noise therefore enters twice, which overstates σ_gal by up to 2× where the
spectrum is shot-dominated (k ≳ 0.3). The consistent form is
σ_gal = (P_gal − 1/n̄) W² + 1/n̄: smearing damps the clustering, not the
Poisson noise. The previous SFR-weighted all-halo field had negligible
intrinsic shot noise, so this is new with the September switch.

### 4.2 The Kaiser factor is applied to the Poisson noise — fixed 2026-09-23

> **Fixed** (`TODO.md` P1.6). Catalogue fields now use the additive form
> δ_gal + f μ² δ_m, which leaves the Poisson noise at 1/n̄ (`docs/HPC.md`
> §4.7). The numbers in §2 were measured on the 2026-09-01 file, which still
> carries the ×1.111 shot noise. The next `--sim force` removes it.

`run_simulation.py` §5 multiplies the whole stored `galaxy_overdensity` by
(1 + βμ²) in Fourier space. For a Poisson-sampled field that boosts the shot
noise too, by ⟨(1+βμ²)²⟩ = 1.111, so the field's white noise is ~6 050 Mpc³
while `P_N,gal` = 1/n̄ = 5 446 Mpc³. In reality RSD moves galaxies without
amplifying their discreteness. Fixing it needs `--sim force` (the Kaiser step
runs in the simulation stage), or a switch to 21cmFAST's own RSD, which is
the open physics item P1.3.

### 4.3 The photo-z kernel is evaluated at bin centres

W is taken at the log bin centre (0.1573), not averaged over the modes in the
bin (0.160). At W ~ e^−100 that shifts ln W by about 3.4, a factor ~30 in the
SNR. That is irrelevant at 10⁻⁴³, but a mode-averaged kernel would matter
wherever W changes quickly across a bin in the sweep.
