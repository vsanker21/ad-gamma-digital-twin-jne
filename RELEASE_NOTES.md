# v3.1.0 — path fix + INPUT_MANIFEST + scoring-label consistency

Traceable follow-up to v3.0.0 addressing modeling-review inspection.

## Fixes vs v3.0.0
- `code/phase2_virtual_clinical_trial.py` and `code/compute_allen_reference_params.py` resolve `models/` / `datasets/` from the **repository root** when scripts live under `code/` (no longer hard-code `BASE_DIR` to the code directory).
- Adds root-level `INPUT_MANIFEST.md` (inputs, layout, measured-vs-assumed table, commands).
- Scoring sensitivity JSON and Product A reproduction JSON report lagged-association-only maximum at **30 Hz** (equal-weight at **42 Hz**) for the reconstructed seed-42 grid; legacy `gc_*` names documented as lagged Pearson.

## Unchanged scientific design
- Prespecified kernels: coupling 28 Hz / PAC 42 Hz
- Unimplemented γ / coherence restoration terms (= 0)
- Brian2 remains a separate exploratory sweep

## Links
- GitHub: https://github.com/vsanker21/ad-gamma-digital-twin-jne/releases/tag/v3.1.0
- Zenodo concept DOI: https://doi.org/10.5281/zenodo.22746384
