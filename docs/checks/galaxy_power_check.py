"""Independent check of the galaxy auto-power in the 2026-09-01 production run.

1. Linear-theory expectation  b^2 P_lin(k, z) (1 + 2b/3 + b^2/5) + 1/nbar  from CAMB.
2. End-to-end synthetic: a lognormal galaxy field with that power, Poisson
   sampled at the run's nbar on the run's exact grid, pushed through the
   pipeline's own sub-band estimator and spherical average.
3. Compare both to values read off outputs/figures/fig15_power_spectra_1d.pdf.

Runs on a laptop (no simulation data needed), ~1 min:
    conda run -n 21cmfast python docs/checks/galaxy_power_check.py
Results and interpretation: docs/galaxy_power_and_snr.md.
"""
import sys
import numpy as np
import camb
from astropy.cosmology import Planck18, z_at_value
import astropy.units as u

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2]))
from src import analysis

# ── Run parameters (outputs/pipeline_summary.json, runs/sim_20260901_155921) ──
H0, OM = 67.36, 0.315
h = H0 / 100
Z_EFF = 6.977208
B_G = 6.281403
BETA = 0.158829
NBAR = 1.836216e-4          # Mpc^-3, catalogue-derived
N_PERP, BOX = 256, 486.32904710223784
N_Z, L_LOS = 186, 353.34844828521966
RNG = np.random.default_rng(1)

# ── 1. CAMB linear (and halofit) matter power at z_eff ──────────────────────
pars = camb.CAMBparams()
pars.set_cosmology(H0=H0, ombh2=0.02237, omch2=0.1200, mnu=0.06)
pars.InitPower.set_params(As=2.1e-9, ns=0.9649)
pars.set_matter_power(redshifts=[Z_EFF, 0.0], kmax=20.0)
res = camb.get_results(pars)
print(f"sigma8(z=0) = {res.get_sigma8_0():.4f}")
pk_lin = res.get_matter_power_interpolator(nonlinear=False, hubble_units=False, k_hunit=False)
pars.NonLinear = camb.model.NonLinear_both
res_nl = camb.get_results(pars)
pk_nl = res_nl.get_matter_power_interpolator(nonlinear=True, hubble_units=False, k_hunit=False)

kaiser = 1 + 2 * BETA / 3 + BETA ** 2 / 5
P_lin = lambda k: pk_lin.P(Z_EFF, k)
P_nl = lambda k: pk_nl.P(Z_EFF, k)

# Values read from fig15_power_spectra_1d.pdf, galaxy panel, "all modes" (±~10 %).
k_fig = np.array([0.066, 0.090, 0.125, 0.175, 0.24, 0.33, 0.46, 0.63, 0.87, 1.20, 1.65, 2.20])
P_fig = np.array([6.3e4, 3.0e4, 2.95e4, 1.9e4, 1.45e4, 1.22e4, 1.0e4, 8.3e3, 7.1e3, 6.2e3, 5.7e3, 5.5e3])

print("\nk [1/Mpc]  P_lin(z)  b2*P_lin*K  +shot   halofit+shot  | figure  fig/lin_model")
for k, pf in zip(k_fig, P_fig):
    lin = B_G**2 * P_lin(k) * kaiser
    nl = B_G**2 * P_nl(k) * kaiser
    print(f"{k:8.3f} {P_lin(k):9.1f} {lin:10.0f} {lin + 1/NBAR:8.0f} {nl + 1/NBAR:10.0f}"
          f"   | {pf:7.0f}  {pf/(lin + 1/NBAR):5.2f}")

# ── 2. Synthetic end-to-end through the pipeline estimator ─────────────────
dx, dz = BOX / N_PERP, L_LOS / N_Z
kx = np.fft.fftfreq(N_PERP, d=dx) * 2 * np.pi
kz = np.fft.fftfreq(N_Z, d=dz) * 2 * np.pi
KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij")
K = np.sqrt(KX**2 + KY**2 + KZ**2)
MU2 = np.divide(KZ**2, K**2, out=np.zeros_like(K), where=K > 0)
P_target = np.zeros_like(K)
P_target[K > 0] = B_G**2 * P_lin(K[K > 0]) * (1 + BETA * MU2[K > 0]) ** 2

# Lognormal: turn target P into xi, log-transform, back to P_G.
vol = BOX**2 * L_LOS
xi = np.fft.ifftn(P_target).real * K.size / vol
xi_G = np.log1p(np.clip(xi, -0.999, None))
P_G = np.clip(np.fft.fftn(xi_G).real * vol / K.size, 0, None)
noise = np.fft.fftn(RNG.standard_normal(K.shape))
G = np.fft.ifftn(noise * np.sqrt(P_G * K.size / vol)).real
dens = np.exp(G - G.var() / 2)
dens /= dens.mean()
counts = RNG.poisson(NBAR * dx * dx * dz * dens)
print(f"\nsynthetic galaxies: {counts.sum()}  (expected {NBAR*vol:.0f})")
delta_g = counts / counts.mean() - 1

# Lightcone slice geometry (uniform comoving, as LIGHTCONE_SAMPLING='comoving').
d0 = Planck18.comoving_distance(6.5).value
dist = d0 + dz * np.arange(N_Z)
zs = np.array([z_at_value(Planck18.comoving_distance, d * u.Mpc).value for d in dist])
t21 = RNG.standard_normal(K.shape)   # placeholder; only P_gal is checked

bands, geom = analysis.compute_subband_power_spectra(
    t21, delta_g, zs, dist, BOX, bandwidth_hz=8e6,
)
rep = int(np.argmin(np.abs(np.asarray(geom.z_effective) - 7.0)))
sph = analysis.spherically_average_spectra(bands[rep], n_bins=12)
print(f"band z_eff = {geom.z_effective[rep]:.3f}, los = {geom.los_length_mpc[rep]:.1f} Mpc")
print("\nk [1/Mpc]  synthetic P_gal   lin model+shot   figure(interp)")
for k, p in zip(sph.k, sph.P_galaxy_auto):
    if np.isfinite(p):
        fig = np.exp(np.interp(np.log(k), np.log(k_fig), np.log(P_fig)))
        print(f"{k:8.3f} {p:14.0f} {B_G**2*P_lin(k)*kaiser + 1/NBAR:16.0f} {fig:14.0f}")

# Dimensionless power for context.
print("\nDelta^2_gal = k^3 P / 2pi^2 at figure points:")
for k, pf in zip(k_fig, P_fig):
    print(f"  k={k:5.3f}  Delta2={k**3*pf/(2*np.pi**2):8.3f}  Delta2_m(lin)={k**3*P_lin(k)/(2*np.pi**2):.4f}")
print(f"\nGrowth: P_lin(z)/P_lin(0) at k=0.1 = {P_lin(0.1)/pk_lin.P(0.0, 0.1):.4f}")
