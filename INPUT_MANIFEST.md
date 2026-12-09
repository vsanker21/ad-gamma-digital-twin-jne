# Input manifest (fresh checkout)

## Layout expected by the scripts

Scripts live under `code/` in the public package and also work from a repository root checkout.

```text
<repo_root>/
  code/
    phase2_virtual_clinical_trial.py
    compute_allen_reference_params.py
    run_brian2_power_sweep.py
    ...
  models/                         # JSON parameters (required for sweeps)
    ad_digital_twin_params.json
    healthy_baseline_model_params.json
    ad_pathology_parameters.json
    allen_reference_provenance.json
  data/                           # regenerated grids / tables
    parameter_sweep_full_grid.csv
    ...
  results/                        # optional mirror of params + score summaries
  brian2/
  datasets/allen_neuropixels/     # required only to regenerate Allen JSON
    units.csv
    probes.csv
    channels.csv
    session_table.csv
    visual-behavior-neuropixels_project_manifest_v0.5.0.json
```

Path resolution: each script searches `<script_dir>`, its parent (repo root when script is in `code/`), and parent.parent for `models/` and `datasets/allen_neuropixels/`. Prefer placing `models/` at the repository root (as in the v3.0.0 release), not under `code/`.

## What is measured vs assumed

| Quantity in JSON / code | Status |
|---|---|
| `n_cortical_neurons`, `n_hippocampal_neurons` | Measured summary: good-quality unit counts from Allen `units.csv` in VIS* / hippocampal structures |
| `n_pv_interneurons` | Putative fast-spiking proxy: hippocampal units with `waveform_duration ≤ 0.4 ms` (not molecular PV identity) |
| `gamma_peak_frequency` | Measured summary: power-weighted **30–80 Hz spectral centroid** of streamed hippocampal probe LFP (not a fitted spectral peak) |
| `hippo_cortex_coherence` | Measured summary: mean gamma-band magnitude-squared coherence between hippo and VIS probes |
| `gamma_power` (healthy = 1.0) | Normalized healthy scale; AD value applies literature reduction factor |
| AD multiplicative shifts (`ad_pathology_parameters.json`) | Literature-curated assumed/group scaling (Iaccarino/Etter-motivated), not Allen LFP fits |
| Generator `RESONANCE_COUPLING_HZ=28`, `RESONANCE_PAC_HZ=42` | Prespecified synthetic kernels (see generator module docstring) |

## Minimal commands (from repo root)

```bash
# optional: regenerate Allen JSON (needs datasets/allen_neuropixels + network for LFP)
python code/compute_allen_reference_params.py

# regenerate synthetic frequency×duty grid (uses models/ad_digital_twin_params.json)
python code/phase2_virtual_clinical_trial.py

# Brian2 exploratory voltage-power sweep
python code/run_brian2_power_sweep.py
```

Allen Neuropixels tables are not redistributed in the small public zip; download the Visual Behavior – Neuropixels project metadata (and use streamed LFP URLs from the project manifest) into `datasets/allen_neuropixels/` before regenerating Allen JSON.
