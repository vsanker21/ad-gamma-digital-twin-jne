"""
Regenerate Product A optima and noise-sensitivity summaries from the deposited grid.

This does NOT re-run Brian2. It scores the archived frequency×duty CSV.
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
GRID = ROOT / "data" / "parameter_sweep_full_grid.csv"
OUT = ROOT / "results" / "productA_score_reproduction.json"
SEED = 42


def zscore(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, float)
    return (x - np.nanmean(x)) / (np.nanstd(x) + 1e-12)


def optimum_frequency(score: np.ndarray, freq: np.ndarray) -> float:
    return float(freq[int(np.nanargmax(score))])


def noise_modes(base_score: np.ndarray, freq: np.ndarray, n: int = 500, rel_sd: float = 0.01):
    rng = np.random.default_rng(SEED)
    opts = []
    for _ in range(n):
        pert = base_score * (1.0 + rng.normal(0.0, rel_sd, size=base_score.size))
        opts.append(optimum_frequency(pert, freq))
    c = Counter(opts)
    mode = c.most_common(1)[0][0]
    return {
        "n_bootstrap": n,
        "relative_gaussian_sd": rel_sd,
        "interpretation": (
            "Assumed additive relative perturbation of score components/surface values; "
            "not an empirical estimate of intrinsic simulator run-to-run variability."
        ),
        "optimum_mode_hz": mode,
        "fraction_optimum_equals_28": c.get(28.0, 0) / n,
        "fraction_optimum_equals_42": c.get(42.0, 0) / n,
        "top5": c.most_common(5),
    }


def main() -> dict:
    df = pd.read_csv(GRID)
    freq = df["frequency"].to_numpy(float)
    assert set(df["gamma_restoration"].unique()) == {0}
    assert set(df["coherence_restoration"].unique()) == {0}

    eq = 0.5 * zscore(df["gc_total"].to_numpy()) + 0.5 * zscore(df["pac_modulation_index"].to_numpy())
    gc = zscore(df["gc_total"].to_numpy())

    out = {
        "grid_n_conditions": int(len(df)),
        "frequency_step_hz": 2,
        "duty_cycles": sorted(df["duty_cycle"].unique().tolist()),
        "zero_components": ["gamma_restoration", "coherence_restoration"],
        "zero_component_meaning": (
            "In this simplified sweep those restoration terms did not vary, so they cannot "
            "enter a meaningful composite; the primary score uses only GC and PAC."
        ),
        "equal_usable": {
            "optimum_frequency_hz": optimum_frequency(eq, freq),
            "optimum_duty": float(df.loc[int(np.nanargmax(eq)), "duty_cycle"]),
        },
        "gc_only": {
            "optimum_frequency_hz": optimum_frequency(gc, freq),
            "optimum_duty": float(df.loc[int(np.nanargmax(gc)), "duty_cycle"]),
        },
        "noise_1pct_on_equal_usable": noise_modes(eq, freq),
        "noise_1pct_on_gc_only": noise_modes(gc, freq),
        "scientific_note": (
            "Equal-usable 1% noise concentrates near 42 Hz and rarely/never selects 28 Hz. "
            "That fact does not imply the GC-only 28 Hz optimum is unstable; GC-only under the "
            "same assumed perturbation remains centered near 28 Hz."
        ),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    main()
