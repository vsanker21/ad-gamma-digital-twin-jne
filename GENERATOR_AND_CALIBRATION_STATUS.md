# Generator and Allen calibration status

## Generator — RESTORED AND RUNNABLE

The historical file `phase2_virtual_clinical_trial.py` was binary-corrupted (not UTF-8 source). It has been replaced with a **reconstructed runnable implementation** that restores the attested API:

```text
VirtualClinicalTrial(ad_params).run_parameter_sweep(frequencies, duty_cycles, targets=["PV"])
```

| Item | Location |
|---|---|
| Project generator | `phase2_virtual_clinical_trial.py` (project root) |
| Review-package copy | `modeling_materials/code/phase2_virtual_clinical_trial.py` |
| Corrupted original (backup) | `phase2_virtual_clinical_trial.py.CORRUPTED_BINARY.bak` |
| Regenerated grid | `phase2_results/parameter_sweep_full_grid.csv` |
| Pre-reconstruction archive | `phase2_results/parameter_sweep_full_grid_ARCHIVED_PRE_RECONSTRUCTION.csv` |

### Pipeline

1. `OptogeneticStimulationSimulator` — pulse train + cortical/hippocampal signal responses using AD JSON scales  
2. `GrangerCausalityAnalyzer` — lagged-correlation GC proxy (both directions)  
3. `PhaseAmplitudeCouplingAnalyzer` — Tort MI (theta phase × gamma amplitude, 20 phase bins)  
4. Restoration score = `0.2 * gc_total + 0.3 * pac_modulation_index` (+ zero gamma/coherence terms), matching the algebraic identity of the archived score column  

### How to regenerate

```bash
python phase2_virtual_clinical_trial.py
```

Uses `models/ad_digital_twin_params.json`, seed 42, frequencies 20–80 Hz step 2, duty cycles 0.3/0.5/0.7.

### Regenerated vs older archived table

The reconstruction is **not a bit-identical replay** of the corrupted source. It is a documented rebuild of the intended signal-level pipeline. After regeneration (seed 42):

- Equal-usable score (½ z(GC)+½ z(PAC)) optimum ≈ **42 Hz**
- GC-only optimum ≈ **28–30 Hz** (adjacent 2 Hz nodes)

Keep `parameter_sweep_full_grid_ARCHIVED_PRE_RECONSTRUCTION.csv` for provenance comparison.

## Allen calibration — regenerated from Neuropixels

Allen JSON fields are **regenerable**, not placeholders:

```bash
python compute_allen_reference_params.py
```

| Output | Contents |
|---|---|
| `models/healthy_baseline_model_params.json` | Unit counts + LFP-derived gamma/coherence scales |
| `models/ad_digital_twin_params.json` | Healthy params after literature AD pathology shifts |
| `models/allen_reference_provenance.json` | Per-session LFP metrics, URLs, method notes |

### Method

1. **Unit tallies** from local `datasets/allen_neuropixels/units.csv` (`quality==good`): visual cortex (`VIS*`), hippocampus (`CA*`, `DG*`, `SUB`, `ProS`), PV proxy (`waveform_duration ≤ 0.4 ms` in hippocampus).
2. **Gamma peak** — power-weighted spectral centroid (30–80 Hz) of streamed hippocampal probe LFP (Allen S3 `probe_*_lfp.nwb` via `remfile`; 60 s mid-recording window).
3. **Hippo–cortex coherence** — mean gamma-band magnitude-squared coherence between a hippocampal probe and a visual-cortical probe in the same session.
4. **Gamma power** — normalized to 1.0 for the healthy reference; AD applies `ad_pathology_parameters.json` reduction factors.
5. Phase-1 (`phase1_digital_twin_construction.py`) calls the same regenerator instead of hardcoded gamma values.

The phase-2 generator **loads** these JSON scales; recompute them with `compute_allen_reference_params.py` whenever the Allen tables/LFPs should be refreshed, then re-run the sweep.
