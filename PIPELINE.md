# HPC Pipeline

Batch-cluster workflow for the 21 cm × Euclid galaxy cross-correlation
lightcone simulation. `run_pipeline.py` drives the whole thing from one
command; the expensive simulation stage is still separable, so it only runs
once per parameter set while the cheap analysis re-runs freely.

## Flowchart

```mermaid
flowchart TD
    A["bash submit_job.sh [args]\n(shell launcher)"] --> B["conda activate 21cmfast"]
    B --> C["python run_pipeline.py [args]"]

    C --> S{"--sim\nauto / force / skip"}
    S -->|run| D["python run_simulation.py\n(subprocess)"]
    S -->|use stored| K

    subgraph P1["Stage 1 — run_simulation.py (compute node)"]
        D --> D1["1. Derived quantities\nLOS geometry, node redshifts"]
        D1 --> D2["2. run_lightcone()\n21cmFASTv4 — brightness_temp,\ndensity, neutral_fraction, halo_sfr\n(z = 6.5–7.5)"]
        D2 --> D3["3a. determine_halo_catalog +\nperturb_halo_catalog\n(halo catalogue @ z_obs)\n+ PerturbedField δ_m @ z_obs"]
        D3 --> D4["3b. Galaxy overdensity field\nGALAXY_WEIGHTING = number:\nδ_gal = N/⟨N⟩ − 1 (Euclid-selected)"]
        D4 --> D5["4. Galaxy bias b_g\n(HMF + Sheth-Tormen, Euclid M_UV cut)"]
        D5 --> D6["5. Kaiser RSD\ncatalogue: δ_gal + fμ²δ_m\nlightcone_sfr: (1+βμ²)δ_gal"]
        D6 --> D7["6. Write HDF5"]
    end

    D7 --> K[("outputs/lightcone_data.h5\nfields + halo catalogue + attrs")]
    D1 -.written before stage 2, updated after each.-> M1[("outputs/runs/sim_<run_id>.json\nparameters, cost estimate,\nstage reached, timings")]

    K --> L["src/dataio.load_simulation\n(optional --max-halos subsampling)"]

    subgraph P2["Stage 2 — src/analysis.py"]
        L --> M{"--analysis\nauto / force / skip"}
        M -->|compute| N["2D cylindrical power spectra\nP_21, P_gal, P_21×gal\n(per sub-band under --estimator lightcone)"]
        N --> O[("outputs/analysis_products.h5\ncached spectra")]
        M -->|load cache| O
        O --> P["Photo-z damping W(k_∥)\nForeground wedge mask\nHERA noise + shot noise\nPer-mode & total SNR"]
        L --> Q["Euclid M_UV selection\nEffective galaxy bias ⟨b_g⟩"]
    end

    subgraph P3["Stage 3 — src/figures.py (Agg, headless)"]
        P --> R["power_spectra_2d, power_spectra_1d,\ngalaxy_wedge, wedge_real_space,\ncross_snr, uncertainty_budget,\nphotoz_suppression"]
        Q --> T["galaxy_bias, number_density"]
        L --> U["lightcone_fields, lightcone_slice,\nhalo_catalogue, sfr_relations,\nuv_luminosity_function,\nstellar_mass_muv, main_sequence,\nuv_selection_maps"]
        L --> Z["euclid_selected_catalogue,\nselected_galaxy_overdensity,\ngalaxy_overdensity_on_21cm\n(post-Euclid-cut δ_gal, rebuilt)"]
    end

    R --> V[("outputs/figures/figNN_*.png")]
    T --> V
    U --> V
    Z --> V

    P --> W[("outputs/pipeline_summary.json\n⟨x_HI⟩, wedge slopes, σ_r,\ntotal SNR, ⟨b_g⟩")]
    Q --> W

    W -.timing / CPU-hours / exit code.-> X["sendmail notification\nto sohinidutta97@gmail.com"]

    K --> Y["notebooks/plot_fields.ipynb\nnotebooks/analysis.ipynb\n(interactive, same results)"]

    style A fill:#2b6cb0,color:#fff
    style C fill:#2b6cb0,color:#fff
    style K fill:#b7791f,color:#fff
    style O fill:#b7791f,color:#fff
    style V fill:#2f855a,color:#fff
    style W fill:#2f855a,color:#fff
    style Y fill:#4a5568,color:#fff
```

## Stages

| # | Stage | Where it runs | Input | Output |
|---|-------|----------------|-------|--------|
| 0 | `submit_job.sh` — shell launcher: activates `21cmfast`, times the run, forwards its arguments to `run_pipeline.py`, emails a report via `sendmail` | HPC login/compute node | CLI arguments | `outputs/<job>_<timestamp>.log` |
| 1 | `run_simulation.py` — 21cmFASTv4 lightcone, halo catalogue, galaxy field, bias estimate, Kaiser RSD (additive for catalogue fields). Invoked as a subprocess (always with `python -u`) when `--sim` says so | HPC compute node (headless, `matplotlib.use("Agg")`) | Config block at top of script | `outputs/lightcone_data.h5`, `outputs/runs/sim_<run_id>.json` |
| 2 | `src/analysis.py` — cylindrical power spectra, then `compute_uncertainty_budget` (photo-$z$ damping, wedge excision, HERA noise, variance, SNR), Euclid selection, effective bias | Anywhere | `lightcone_data.h5` | `outputs/analysis_products.h5` |
| 3 | `src/figures.py` — all 20 figures, `Agg` backend | Anywhere | Loaded data + spectra | `outputs/figures/figNN_*.png` |
| 4 | `run_pipeline.py` summary | Anywhere | All of the above | `outputs/pipeline_summary.json` + console report |
| — | `notebooks/plot_fields.ipynb`, `notebooks/analysis.ipynb` | Local machine or interactive HPC Jupyter session | `lightcone_data.h5` | Inline figures (same content, interactive) |

Stages 2–4 never touch 21cmFAST — they only read the HDF5 file, so they are
fast to re-run after tweaking a plot.

## Why split like this

- **Cost isolation**: the 21cmFAST run is the only step that needs cluster
  CPU/wall-time; plotting and power-spectrum math are cheap and iterate
  quickly without resubmitting a job. `--sim auto` (the default) never
  re-runs it by accident.
- **Reproducibility**: all scalar parameters (grid, cosmology, survey cuts,
  RSD inputs) are stored as HDF5 attributes alongside the fields, so stages
  2–4 are fully self-contained given only the `.h5` file.
- **Headless-safe**: both `run_simulation.py` and `src/figures.py` force the
  `Agg` matplotlib backend, so the pipeline runs under SLURM with no display.
- **Two front-ends, one implementation**: the notebooks remain for interactive
  work, but the science code they used to inline now lives in `src/`, is
  tested, and is what the batch pipeline runs.

## Running it

```bash
# Everything, one command (simulation runs only if the HDF5 is missing)
python run_pipeline.py

# On the cluster, with timing + email notification
bash submit_job.sh --sim force        # force a fresh 21cmFAST run
bash submit_job.sh                    # analyse stored results and re-plot

# Useful variants
python run_pipeline.py --analysis force        # recompute the power spectra
python run_pipeline.py --plots power snr       # only the k-space figures
python run_pipeline.py --plots euclid         # only the post-Euclid-cut figures
python run_pipeline.py --plots none            # numbers only, no figures
python run_pipeline.py --max-halos 5000000     # cap catalogue memory
python run_pipeline.py --format pdf --dpi 300  # publication-ready output
python run_pipeline.py --m-uv-bright -24       # override the bright cut (default: the simulation's own)
python run_pipeline.py --smoke-test            # pre-flight on a tiny box
python run_pipeline.py --help                  # full option list

# Interactive exploration of the same results
jupyter notebook notebooks/plot_fields.ipynb
jupyter notebook notebooks/analysis.ipynb
```

### Stage control

| Flag | `auto` (default) | `force` | `skip` |
|------|------------------|---------|--------|
| `--sim` | run `run_simulation.py` only if `outputs/lightcone_data.h5` is missing | always re-run it | never run it; error if there is no stored output |
| `--analysis` | recompute the power spectra only if the cache is missing or older than the simulation | always recompute | load the cache; error if absent |

All commands must run inside the `21cmfast` conda environment
(`conda activate 21cmfast`, or `conda run -n 21cmfast <command>`).

> **`submit_job.sh` is not a SLURM script.** It contains no `#SBATCH`
> directives and runs in the foreground on whatever node invokes it — hence
> `bash`, not `sbatch`. To submit it as a true batch job, add the `#SBATCH`
> directives your cluster requires (`--partition`, `--time`, `--account`,
> `--cpus-per-task`, …) at the top of the script first.

## Outputs

### `outputs/lightcone_data.h5` (Stage 1)

| Dataset / attrs | Description |
|---|---|
| `brightness_temp_field`, `density_field`, `neutral_fraction`, `galaxy_overdensity` | `(HII_DIM, HII_DIM, N_z)` lightcone fields (gzip-compressed) |
| root attr `galaxy_weighting` | How `galaxy_overdensity` was built: `number` (default, `N/<N> - 1`), `lightcone_sfr`, or `luminosity` (`sum L_UV / <sum L_UV> - 1`) from the Euclid-selected catalogue. Set via `GALAXY_WEIGHTING` in `run_simulation.py`; the three modes are interchangeable downstream |
| root attr `rsd_method` | Which Kaiser form was applied to `galaxy_overdensity`: `kaiser_additive` (`δ_gal + f μ² δ_m`, catalogue fields, since 2026-09-23) or `kaiser_multiplicative` (`(1 + β μ²) δ_gal`, `lightcone_sfr`). Absent from older files, which the pipeline reports as `kaiser_multiplicative` |
| root attrs `estimator`, `lightcone_sampling`, `galaxy_mean_subtraction` | The P0 formalism the run was built for; `--estimator auto` follows `estimator` |
| `lc_redshifts`, `lc_dist_Mpc` | Per-slice redshift and comoving distance |
| `halo_catalog/{halo_masses, halo_coords, stellar_masses, sfr}` | Per-halo catalogue at `z_obs` (SFR in M☉ yr⁻¹) |
| root attrs | Grid/box config, redshift range, galaxy bias, β_rsd, Euclid survey params and footprint provenance, cosmology, HERA instrument params, wedge/binning settings, `run_id`/`run_manifest`. Full list: `docs/HPC.md` §4.8 |

### `outputs/analysis_products.h5` (Stage 2)

| Dataset / attrs | Description |
|---|---|
| `k_perp`, `k_parallel` | Log-spaced bin centres [Mpc⁻¹] |
| `P_21cm_auto`, `P_galaxy_auto`, `P_cross` | 2D cylindrical spectra on that grid |
| `mode_counts` | Fourier modes averaged per bin |
| `uncertainty_budget/` | Group: `photoz_kernel`, `P_cross_observed`, `P_galaxy_observed`, `outside_wedge`, `sigma_21cm`, `sigma_galaxy`, `cosmic_variance_term`, `noise_coupling_term`, `sigma_cross`, `snr_per_mode`; its attrs hold the 21 budget scalars |
| root attrs | `source_path`, `source_mtime` — used to detect a stale cache |

See [`docs/uncertainty_budget.md`](docs/uncertainty_budget.md) for the formulas
behind the `uncertainty_budget` group and the four CLI flags
(`--sigma-z`, `--wedge-buffer`, `--integration-time`, `--bandwidth`) that let
it be recomputed without re-running the simulation.

### `outputs/figures/` (Stage 3)

Written as `figNN_<name>.<format>`, numbered by `FIGURE_ORDER` in
`run_pipeline.py` (the README's figure-group table maps groups to numbers):
`lightcone_fields`, `lightcone_slice`, `halo_catalogue`, `sfr_relations`,
`uv_luminosity_function`, `stellar_mass_muv`, `main_sequence`,
`uv_selection_maps`, `euclid_selected_catalogue`,
`selected_galaxy_overdensity`, `galaxy_overdensity_on_21cm`,
`number_density`, `galaxy_bias`, `power_spectra_2d`, `power_spectra_1d`,
`galaxy_wedge`, `wedge_real_space`, `photoz_suppression`,
`uncertainty_budget`, `cross_snr`.

### `outputs/runs/sim_<run_id>.json` (Stage 1)

One JSON manifest per simulation run, written **before** the expensive stages
and rewritten after each one. It records the full configuration
(`parameters`), the derived geometry (`derived`), the pre-flight halo-catalogue
cost estimate (`cost_estimate`), the code revision and package versions
(`environment`), per-stage timings, peak RSS, and the results.

Its purpose is to survive a run that never finishes. A process killed by a
signal cannot flush stdout or run an exit hook, so a crashed run leaves the
manifest with `"status": "running"` and `"stage"` naming exactly where it died
— which is what the 2026-08-20 SIGSEGV could not tell anyone. `submit_job.sh`
reads the newest manifest into its email report for the same reason.

The HDF5 carries `run_id` and `run_manifest` attributes tying a stored dataset
back to its manifest, and `pipeline_summary.json` echoes them under
`source_run`.

### `outputs/pipeline_summary.json` (Stage 4)

Simulation geometry, ⟨x_HI⟩, `beta_rsd` and `rsd_method`, the large-scale
cross-spectrum sign, photo-$z$ smearing σ_r, both wedge slopes, the fraction
of modes outside the wedge, noise levels, the total SNR, the per-sub-band
results under `subbands` (lightcone estimator), the Euclid selection counts,
⟨b_g⟩, and `source_run`.

`--sweep-sigma-z σ …` additionally writes `outputs/sigma_z_sweep.json`, one
budget row per σ_z.

### Foreground testing (notebook only)

`src/foregrounds.py` is not part of the batch pipeline. It adds a synthetic
foreground to the brightness-temperature field before the spectra are computed
and removes a controllable fraction of it, so `21cmfast_HERAxEuclid_lightcone.ipynb`
§7e can measure how contamination and incomplete removal degrade the
cross-correlation. It consumes `compute_all_power_spectra` and
`compute_uncertainty_budget` without modifying either. The removal step is a
deliberately simple placeholder, not a mitigation algorithm — see the module
docstring.

See `README.md` for the full science background and equation references,
`docs/HPC.md` for the complete parameter-level specification of the run (every
configuration value, evaluated formula, output file, and known
inconsistency; §10.1 has the latest run's numbers), and
`docs/project_update.md` for the project status.

> **The stored HDF5 predates the Kaiser shot-noise fix.** The 2026-09-01
> production file (run `20260901_155921`) was written with the multiplicative
> Kaiser form, which scales the catalogue field's shot noise by ×1.111
> (`TODO.md` P1.6, fixed 2026-09-23). Re-run with `bash submit_job.sh --sim
> force` to pick up the additive form. The default `--sim auto` will not re-run
> while the old file exists. The effect is negligible at σ_z = 0.256.

> **The redshift range is a true lightcone.** `run_simulation.py` spans
> $z = 6.5$–7.5 ($L_\mathrm{LOS} = 353$ Mpc, $N_z = 186$) with
> `ESTIMATOR = "lightcone"` (`TODO.md` P0.5, 2026-09-01). The two must stay
> consistent: the `coeval` estimator is only valid on a thin quasi-coeval
> slab. See `docs/HPC.md` §13.2.
