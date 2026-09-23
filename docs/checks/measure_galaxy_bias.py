"""Measure the galaxy bias directly from the stored simulation (run on the cluster).

The adopted b_g = 6.28 is a Sheth-Tormen *prediction* from the selected halo
masses.  The measured galaxy power in the 2026-09-01 run sits well above
b_g^2 P_lin (docs/galaxy_power_and_snr.md §2), so this script measures the
bias the field actually has, using the lightcone matter density already in
lightcone_data.h5 and the pipeline's own sub-band estimator:

    b_x(k)    = P_gm / P_mm                     (cross bias, shot-noise free)
    b_auto(k) = sqrt((P_gg - 1/nbar) / P_mm)    (auto bias, shot subtracted)
    r_gm(k)   = P_gm / sqrt(P_gg P_mm)          (stochasticity)

If b_x(k) ≈ 6.3 flat, Sheth-Tormen is right and the excess is stochastic /
shot-like.  If b_x(k) ≈ 10-12, the sample is more biased than its masses
imply.  A b_x that rises with k is scale-dependent (non-linear) bias.
If b_auto > b_x at high k, the shot noise exceeds 1/nbar (see §2.4 on the
Kaiser factor applied to the Poisson noise).

Usage (needs the ~9 GB HDF5 and ~40 GB RAM):
    python docs/checks/measure_galaxy_bias.py [outputs/lightcone_data.h5]
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from src import analysis  # noqa: E402
from src.dataio import load_simulation  # noqa: E402

path = sys.argv[1] if len(sys.argv) > 1 else "outputs/lightcone_data.h5"
data = load_simulation(path, load_halos=True)

nbar = analysis.selected_number_density(
    sfr=data.sfr,
    volume_Mpc3=data.BOX_LEN ** 3,
    M_UV_faint=float(data.get("M_UV_limit", -22.0)),
    M_UV_bright=float(data.get("M_UV_bright", -26.0)),
    sampling_factor=data.halo_sampling_factor,
)
print(f"nbar = {nbar:.4g} Mpc^-3, 1/nbar = {1 / nbar:.4g} Mpc^3")
print(f"stored galaxy_bias = {data.get('galaxy_bias', float('nan')):.3f}, "
      f"beta_rsd = {data.get('beta_rsd', float('nan')):.4f}")

# The density field goes in the "21 cm" slot: the estimator then returns
# P_mm as the 21 cm auto, P_gg as the galaxy auto and P_gm as the cross.
bands, geometry = analysis.compute_subband_power_spectra(
    brightness_temp_field=data.density_field,
    galaxy_overdensity=data.galaxy_overdensity,
    lc_redshifts=data.lc_redshifts,
    lc_dist_Mpc=data.lc_dist_Mpc,
    box_len_perp=data.BOX_LEN,
    bandwidth_hz=data.get("bandwidth", 8e6),
)
rep = int(np.argmin(np.abs(np.asarray(geometry.z_effective) - data.z_obs)))
sph = analysis.spherically_average_spectra(bands[rep], n_bins=12)

rows = []
print(f"\nband {rep}: z_eff = {geometry.z_effective[rep]:.3f}")
print("   k [1/Mpc]     P_mm      P_gg      P_gm     b_x   b_auto   r_gm")
for k, pmm, pgg, pgm in zip(sph.k, sph.P_21cm_auto, sph.P_galaxy_auto, sph.P_cross):
    if not (np.isfinite(pmm) and pmm > 0):
        continue
    b_x = pgm / pmm
    excess = pgg - 1 / nbar
    b_auto = np.sqrt(excess / pmm) if excess > 0 else float("nan")
    r_gm = pgm / np.sqrt(pgg * pmm) if pgg > 0 else float("nan")
    rows.append(dict(k=k, P_mm=pmm, P_gg=pgg, P_gm=pgm,
                     b_cross=b_x, b_auto=b_auto, r_gm=r_gm))
    print(f"{k:10.3f} {pmm:9.2f} {pgg:9.0f} {pgm:9.1f} {b_x:7.2f} {b_auto:7.2f} {r_gm:6.2f}")

out = Path(path).with_name("galaxy_bias_measured.json")
out.write_text(json.dumps(dict(nbar=nbar, z_eff=float(geometry.z_effective[rep]),
                               rows=rows), indent=2, default=float))
print(f"\nwritten -> {out}")
