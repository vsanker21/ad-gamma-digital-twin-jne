# Generator and Allen calibration status

## Synthetic generator (reconstructed, runnable)

`code/phase2_virtual_clinical_trial.py` is a **synthetic signal-level model** with **prespecified** frequency-response kernels:

| Kernel | Center | Width (σ) | Gain | Role |
|---|---:|---:|---:|---|
| Lagged association | 28 Hz | 6.0 Hz | 0.35 | Delayed cortico–hippocampal copy |
| PAC nesting | 42 Hz | 4.5 Hz | 0.55 | Theta-phase × gamma-amplitude structure |
| JSON gamma centroid | from params | 14 Hz | 0.20 | Weak AD-centroid term |

**Claim:** scored preferences near these centers are readouts of the kernels + scoring rule, not independently discovered optima. Reconstruction does **not** establish how any historical table was produced.

### Coupling measure

Softmapped max-|r| **lagged Pearson** scores (legacy CSV columns `gc_*`). **Not** Granger causality; **not** directed information flow.

### Unimplemented components

`gamma_restoration` and `coherence_restoration` are explicitly set to **0** every condition (unimplemented), not measured restoration.

### Regenerated grid (seed 42)

- Equal-weight lagged-corr + PAC: **42 Hz / duty 0.7**
- Lagged-corr only: **30 Hz / duty 0.7**

```bash
python code/phase2_virtual_clinical_trial.py
```

## Allen JSON regeneration

```bash
python code/compute_allen_reference_params.py
```

| Field | Meaning |
|---|---|
| Unit counts | Measured good-unit tallies |
| `n_pv_interneurons` | Narrow-waveform FS **proxy** (not molecular PV) |
| `gamma_peak_frequency` | Power-weighted **30–80 Hz spectral centroid** |
| `hippo_cortex_coherence` | Measured gamma-band MSC (cross-probe) |
| AD shifts | Literature-curated assumptions |

See `INPUT_MANIFEST.md` for fresh-checkout paths (`models/` and `datasets/` at repo root; scripts under `code/`).
