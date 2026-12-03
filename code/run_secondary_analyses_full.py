"""
Full secondary-analysis reproduction for the Iaccarino table, plus descriptive Etter summaries.

Etter preferred-frequency vs 40 Hz-ratio correlation is NOT treated as a hypothesis test
because the preferred frequency is chosen using the same 40 Hz measurement that is the outcome.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
SEED = 42
N_PERM = 100_000
N_BOOT = 10_000
RNG = np.random.default_rng(SEED)


def spearman_perm(x, y, n_perm=N_PERM):
    rho, p_asymp = stats.spearmanr(x, y)
    count = 0
    for _ in range(n_perm):
        r, _ = stats.spearmanr(x, RNG.permutation(y))
        if abs(r) >= abs(rho) - 1e-15:
            count += 1
    return float(rho), float(p_asymp), (count + 1) / (n_perm + 1)


def bootstrap_spearman_ci(x, y, n_boot=N_BOOT, alpha=0.05):
    """Percentile bootstrap CI for Spearman rho; animal rows resampled with replacement.

    The Dark 1 h VC baseline mean used to define fractional reduction is a fixed cohort
    constant and is NOT re-estimated within bootstrap resamples.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    rhos = np.empty(n_boot, float)
    for i in range(n_boot):
        idx = RNG.integers(0, n, size=n)
        rhos[i] = stats.spearmanr(x[idx], y[idx])[0]
    lo, hi = np.quantile(rhos, [alpha / 2, 1 - alpha / 2])
    return float(lo), float(hi), {
        "method": "percentile bootstrap of paired animal rows",
        "n_bootstrap": n_boot,
        "alpha": alpha,
        "random_seed": SEED,
        "dark_baseline_handling": (
            "fractional reduction uses a fixed Dark 1 h VC baseline mean; "
            "baseline is not recomputed inside resamples"
        ),
    }


def main() -> dict:
    iacc = pd.read_csv(ROOT / "data" / "iaccarino_2016_ext_data_table1_raw.csv")
    etter = pd.read_csv(ROOT / "data" / "etter_2019_moesm4_fig2n_raw.csv")

    # Fractional reduction uses a fixed Dark 1 h VC baseline mean (constant across animals).
    # Negative reductions are truncated to zero (positive-part operator) so that animals with
    # residual amyloid at or above baseline contribute 0 reduction while retaining distinct raw
    # concentrations for the sensitivity analysis.
    x = iacc["stim_mismatch_from_40hz"].to_numpy(float)
    y_frac = iacc["fractional_ab40_reduction_vs_dark"].to_numpy(float)
    y_raw = iacc["amyloid_ab40_pg_ml"].to_numpy(float)

    rho, p_asymp, p_perm = spearman_perm(x, y_frac)
    ci_lo, ci_hi, ci_meta = bootstrap_spearman_ci(x, y_frac)

    rho_raw, p_asymp_raw, p_perm_raw = spearman_perm(x, y_raw)
    ci_raw = bootstrap_spearman_ci(x, y_raw)

    close = y_frac[iacc["stimulation_frequency_hz"] == 40]
    far = y_frac[iacc["stimulation_frequency_hz"] != 40]
    mw = stats.mannwhitneyu(close, far, alternative="two-sided")

    complete = etter[etter["complete_tri_frequency_10_40_80"]].copy()
    pref = complete["preferred_stim_frequency_hz"].to_numpy(float)
    ratios = {
        "10hz": complete["stim_baseline_ratio_10hz"].tolist(),
        "40hz": complete["stim_baseline_ratio_40hz"].tolist(),
        "80hz": complete["stim_baseline_ratio_80hz"].tolist(),
    }
    etter_desc = {
        "n_complete_10_40_80": int(len(complete)),
        "mouse_ids": complete["mouse_id"].astype(str).tolist(),
        "stimulation_site": "medial septal parvalbumin (MS PV) neurons",
        "recording": "hippocampal local field potential",
        "source": "Etter et al., Nat Commun 10:5322 (2019); PMC6876640",
        "model": "PV-Cre;J20 as in Etter et al., 2019",
        "preferred_frequency_hz_by_mouse": pref.tolist(),
        "stim_baseline_ratios_by_frequency": ratios,
        "n_with_preferred_40hz": int(np.sum(pref == 40)),
        "n_with_preferred_10hz": int(np.sum(pref == 10)),
        "n_with_preferred_80hz": int(np.sum(pref == 80)),
        "note": (
            "Preferred stimulation frequency among {10,40,80} Hz is defined using the same "
            "stim/baseline ratios that include the 40 Hz measurement. That mathematical "
            "dependence precludes treating preferred-frequency mismatch versus the 40 Hz "
            "ratio as an independent test of a frequency-matching hypothesis. Values are "
            "retained for description only; no correlation is reported as a hypothesis test."
        ),
        "relationship_to_modeled_circuit": (
            "Etter stimulates medial septal PV neurons and records hippocampal LFP; the "
            "present model applies pulsed PV drive in a cortical–hippocampal abstraction. "
            "The sites are related at the level of PV-targeted periodic drive but are not "
            "identical circuits."
        ),
    }

    out = {
        "random_seed": SEED,
        "iaccarino": {
            "n": int(len(iacc)),
            "fractional_reduction_definition": (
                "max(0, (dark_baseline_mean - concentration) / dark_baseline_mean); "
                "negative fractional reductions truncated to zero so animals at or above "
                "baseline contribute 0 while retaining distinct raw concentrations"
            ),
            "dark_baseline_handling_in_bootstrap": (
                "Dark 1 h VC baseline mean is a fixed cohort constant and is not "
                "re-estimated within bootstrap resamples of animal rows"
            ),
            "bootstrap": {
                "n_bootstrap": N_BOOT,
                "interval_method": "percentile",
                "alpha": 0.05,
            },
            "permutation": {"n_permutations": N_PERM},
            "spearman_mismatch_vs_fractional_reduction": {
                "rho": rho,
                "p_asymptotic": p_asymp,
                "p_permutation": p_perm,
                "bootstrap_95CI": [ci_lo, ci_hi],
                **ci_meta,
            },
            "spearman_mismatch_vs_raw_concentration": {
                "rho": rho_raw,
                "p_asymptotic": p_asymp_raw,
                "p_permutation": p_perm_raw,
                "bootstrap_95CI": [ci_raw[0], ci_raw[1]],
            },
            "mannwhitney_40_vs_20_80": {
                "U": float(mw.statistic),
                "p": float(mw.pvalue),
                "close_n": int(len(close)),
                "far_n": int(len(far)),
                "close_mean": float(np.mean(close)),
                "far_mean": float(np.mean(far)),
            },
        },
        "etter_descriptive_only": etter_desc,
    }
    out_path = ROOT / "results" / "secondary_analyses_full.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    main()
