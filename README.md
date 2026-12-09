# Regenerable cortical–hippocampal gamma-stimulation modeling package (v3.1.0)

Synthetic frequency×duty generator with **prespecified** kernels (lagged-association center 28 Hz; PAC center 42 Hz). Scored preferences are kernel readouts under weighting rules, not independently discovered optima.

## Claim boundary
- Coupling columns `gc_*` are softmapped max |lagged Pearson| scores (**not** Granger causality).
- `gamma_restoration` and `coherence_restoration` are **unimplemented** (identically zero).
- Allen JSON: 30–80 Hz LFP spectral centroid; FS waveform proxy ≠ molecular PV; AD shifts assumed.
- Brian2 sweep is a **separate** exploratory voltage-power analysis, not the synthetic restoration pipeline.

## Layout / paths
See `INPUT_MANIFEST.md`. Scripts under `code/` resolve `models/` and `datasets/` from the **repository root** (not `code/`).

## Minimal commands
```bash
python code/phase2_virtual_clinical_trial.py
python code/compute_allen_reference_params.py   # needs datasets/allen_neuropixels/
python code/run_brian2_power_sweep.py
```

## Release notes
See `RELEASE_NOTES.md`.
