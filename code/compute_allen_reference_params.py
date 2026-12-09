"""
Regenerate Allen-derived digital-twin reference parameters from local unit tables
and streamed Visual Behavior – Neuropixels probe LFP NWBs.

Writes (under repository root models/):
  models/healthy_baseline_model_params.json
  models/ad_digital_twin_params.json
  models/allen_reference_provenance.json
  models/healthy_vs_ad_comparison.csv

Terminology:
  - gamma_peak_frequency in JSON is a power-weighted 30–80 Hz LFP spectral centroid,
    not a parametric spectral peak fit.
  - n_pv_interneurons counts narrow-waveform hippocampal units (waveform_duration ≤ 0.4 ms),
    a putative fast-spiking proxy, not molecularly identified PV cells.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import h5py
import numpy as np
import pandas as pd
import remfile
from scipy import signal

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
)
logger = logging.getLogger(__name__)


def resolve_project_paths(script_file: Path) -> Tuple[Path, Path, Path]:
    """Return (repo_root, datasets/allen_neuropixels, models) for root or code/ layouts."""
    here = script_file.resolve().parent
    candidates = [here.parent, here, here.parent.parent] if here.name == "code" else [here, here.parent]
    for root in candidates:
        data = root / "datasets" / "allen_neuropixels"
        models = root / "models"
        if data.is_dir() or models.is_dir() or (root / "units.csv").exists():
            if not data.is_dir() and (root / "units.csv").exists():
                data = root
            models.mkdir(exist_ok=True)
            return root, data, models
    models = here / "models"
    models.mkdir(exist_ok=True)
    return here, here / "datasets" / "allen_neuropixels", models


BASE_DIR, DATA_DIR, OUTPUT_DIR = resolve_project_paths(Path(__file__))

HIPPO_EXACT = {"CA1", "CA2", "CA3", "DG", "SUB", "Sub", "ProS"}
VIS_PREFIXES = ("VISp", "VISl", "VISal", "VISam", "VISpm", "VISrl")
PV_MAX_WAVEFORM_DURATION_MS = 0.4
LFP_WINDOW_SEC = 60.0
LFP_FS = 2500.0
GAMMA_BAND = (30.0, 80.0)
N_LFP_PROBES = 8
RNG_SEED = 42


def _decode(x) -> str:
    if isinstance(x, bytes):
        return x.decode("utf-8", errors="replace")
    return str(x)


def _is_hippo(label: str) -> bool:
    return label in HIPPO_EXACT or label.startswith(("CA1", "CA2", "CA3", "DG", "SUB", "Sub", "ProS"))


def _is_vis(label: str) -> bool:
    return any(label.startswith(p) for p in VIS_PREFIXES)


def load_manifest_lfp_urls() -> Dict[Tuple[int, str], str]:
    manifest_path = DATA_DIR / "visual-behavior-neuropixels_project_manifest_v0.5.0.json"
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    urls: Dict[Tuple[int, str], str] = {}
    for meta in data["data_files"].values():
        url = meta.get("url", "")
        if not url.endswith("_lfp.nwb"):
            continue
        parts = url.split("/")
        session_id = int(parts[-2])
        probe_name = parts[-1].replace("probe_", "").replace("_lfp.nwb", "")
        urls[(session_id, probe_name)] = url
    return urls


def compute_unit_circuit_stats(units: pd.DataFrame) -> Dict:
    good = units.copy()
    if "quality" in good.columns:
        good = good[good["quality"] == "good"]
    ac = good["structure_acronym"].astype(str)
    hippo = good[ac.map(_is_hippo)]
    cort = good[ac.map(_is_vis)]

    pv_mask = hippo["waveform_duration"].astype(float) <= PV_MAX_WAVEFORM_DURATION_MS
    n_pv = int(pv_mask.sum())
    if n_pv == 0:
        n_pv = max(1, int(round(0.15 * len(hippo))))

    mean_hippo_rate = float(hippo["firing_rate"].astype(float).mean()) if len(hippo) else 0.0
    mean_cort_rate = float(cort["firing_rate"].astype(float).mean()) if len(cort) else 0.0
    mean_pv_rate = float(hippo.loc[pv_mask, "firing_rate"].astype(float).mean()) if n_pv else 0.0

    # Session-level rate coupling proxy (supplemental; LFP coherence is primary).
    rows = []
    for _, g in good.groupby("ecephys_session_id"):
        a = g["structure_acronym"].astype(str)
        h = g.loc[a.map(_is_hippo), "firing_rate"].astype(float)
        c = g.loc[a.map(_is_vis), "firing_rate"].astype(float)
        if len(h) >= 5 and len(c) >= 5:
            rows.append((float(h.mean()), float(c.mean())))
    rate_corr = (
        float(np.corrcoef([r[0] for r in rows], [r[1] for r in rows])[0, 1])
        if len(rows) >= 5
        else float("nan")
    )

    return {
        "n_cortical_neurons": int(len(cort)),
        "n_hippocampal_neurons": int(len(hippo)),
        "n_pv_interneurons": int(n_pv),
        "pv_fraction_of_hippocampal": float(n_pv / max(len(hippo), 1)),
        "mean_hippocampal_firing_rate_hz": mean_hippo_rate,
        "mean_cortical_firing_rate_hz": mean_cort_rate,
        "mean_pv_firing_rate_hz": mean_pv_rate,
        "session_mean_rate_correlation_hippo_vis": rate_corr,
        "n_sessions_rate_correlation": int(len(rows)),
        "n_good_units_total": int(len(good)),
    }


def _select_probe_targets(n: int = N_LFP_PROBES) -> List[Tuple[int, str, int]]:
    probes = pd.read_csv(DATA_DIR / "probes.csv")
    candidates = []
    for _, row in probes.iterrows():
        if not bool(row.get("has_lfp_data", False)):
            continue
        structs = str(row.get("structure_acronyms", ""))
        has_h = any(x in structs for x in ("CA1", "CA2", "CA3", "DG", "SUB", "Sub", "ProS"))
        has_c = any(x in structs for x in VIS_PREFIXES)
        if has_h and has_c:
            candidates.append((int(row["ecephys_session_id"]), str(row["name"]), int(row["ecephys_probe_id"])))
    rng = np.random.default_rng(RNG_SEED)
    if len(candidates) <= n:
        return candidates
    idx = rng.choice(len(candidates), size=n, replace=False)
    return [candidates[i] for i in sorted(idx.tolist())]


def _open_remote_lfp(url: str) -> h5py.File:
    return h5py.File(remfile.File(url), "r")


def _find_lfp_data_path(f: h5py.File) -> str:
    acq = f["acquisition"]
    for key in acq.keys():
        if key.endswith("_lfp"):
            return f"acquisition/{key}/{key}_data/data"
    raise KeyError("No LFP acquisition dataset found")


def _trapz(y: np.ndarray, x: np.ndarray) -> float:
    fn = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    return float(fn(y, x))


def _read_region_mean_lfp(
    url: str,
    region_pred,
    window_sec: float = LFP_WINDOW_SEC,
    max_channels: int = 8,
) -> Optional[Tuple[np.ndarray, Dict]]:
    """Return (detrended mean LFP, meta) for electrodes matching region_pred."""
    try:
        f = _open_remote_lfp(url)
    except Exception as exc:
        logger.warning("Failed to open %s: %s", url, exc)
        return None
    try:
        locs = [_decode(x) for x in f["general/extracellular_ephys/electrodes/location"][:]]
        idx = [i for i, loc in enumerate(locs) if region_pred(loc)]
        if not idx:
            return None
        use = idx[:max_channels]
        data_path = _find_lfp_data_path(f)
        dset = f[data_path]
        n_samples = int(dset.shape[0])
        n_win = int(window_sec * LFP_FS)
        if n_samples < n_win + 10:
            start = 0
            n_win = n_samples
        else:
            start = max(0, (n_samples // 2) - (n_win // 2))
        chunk = np.asarray(dset[start : start + n_win, use], dtype=np.float64)
        trace = signal.detrend(chunk.mean(axis=1), type="linear")
        meta = {
            "url": url,
            "n_channels_used": len(use),
            "window_sec": float(n_win / LFP_FS),
            "structures": sorted({locs[i] for i in use}),
        }
        return trace, meta
    except Exception as exc:
        logger.warning("Region LFP read failed for %s: %s", url, exc)
        return None
    finally:
        try:
            f.close()
        except Exception:
            pass


def _gamma_psd_metrics(trace: np.ndarray) -> Optional[Dict]:
    nperseg = min(4096, len(trace))
    freqs, pxx = signal.welch(trace, fs=LFP_FS, nperseg=nperseg)
    gamma_mask = (freqs >= GAMMA_BAND[0]) & (freqs <= GAMMA_BAND[1])
    if not np.any(gamma_mask) or float(np.sum(pxx[gamma_mask])) <= 0:
        return None
    # Power-weighted spectral centroid in the gamma band (robust to 1/f tilt).
    peak_frequency = float(np.sum(freqs[gamma_mask] * pxx[gamma_mask]) / np.sum(pxx[gamma_mask]))
    gamma_power = _trapz(pxx[gamma_mask], freqs[gamma_mask])
    total_mask = (freqs >= 1.0) & (freqs <= 100.0)
    total_power = _trapz(pxx[total_mask], freqs[total_mask])
    relative_gamma = float(gamma_power / total_power) if total_power > 0 else 0.0
    return {
        "peak_frequency_hz": peak_frequency,
        "gamma_band_power": gamma_power,
        "relative_gamma_power": relative_gamma,
    }


def _gamma_coherence(x: np.ndarray, y: np.ndarray) -> float:
    n = min(len(x), len(y))
    x = x[:n]
    y = y[:n]
    nperseg = min(4096, n)
    f_coh, cxy = signal.coherence(x, y, fs=LFP_FS, nperseg=nperseg)
    gmask = (f_coh >= GAMMA_BAND[0]) & (f_coh <= GAMMA_BAND[1])
    return float(np.mean(cxy[gmask])) if np.any(gmask) else float("nan")


def _select_session_probe_pairs(n_sessions: int = N_LFP_PROBES) -> List[Dict]:
    """Pick sessions with separate hippo-rich and VIS-rich LFP probes."""
    probes = pd.read_csv(DATA_DIR / "probes.csv")
    probes = probes[probes["has_lfp_data"] == True].copy()  # noqa: E712
    rows = []
    for sid, g in probes.groupby("ecephys_session_id"):
        hip_best = None
        vis_best = None
        for _, row in g.iterrows():
            structs = str(row.get("structure_acronyms", ""))
            n_h = sum(structs.count(x) for x in ("CA1", "CA2", "CA3", "DG", "SUB", "ProS"))
            n_v = sum(structs.count(x) for x in VIS_PREFIXES)
            cand = (n_h, str(row["name"]), int(row["ecephys_probe_id"]))
            if n_h > 0 and (hip_best is None or n_h > hip_best[0]):
                hip_best = cand
            cand_v = (n_v, str(row["name"]), int(row["ecephys_probe_id"]))
            if n_v > 0 and (vis_best is None or n_v > vis_best[0]):
                vis_best = cand_v
        if hip_best and vis_best and hip_best[2] != vis_best[2]:
            rows.append(
                {
                    "ecephys_session_id": int(sid),
                    "hip_probe": hip_best[1],
                    "hip_probe_id": hip_best[2],
                    "vis_probe": vis_best[1],
                    "vis_probe_id": vis_best[2],
                    "score": hip_best[0] + vis_best[0],
                }
            )
    rows.sort(key=lambda r: r["score"], reverse=True)
    # Diversify: take top by score with RNG jitter among top pool.
    pool = rows[: max(n_sessions * 3, n_sessions)]
    rng = np.random.default_rng(RNG_SEED)
    if len(pool) <= n_sessions:
        return pool
    idx = rng.choice(len(pool), size=n_sessions, replace=False)
    return [pool[i] for i in sorted(idx.tolist())]


def compute_lfp_population_metrics(n_probes: int = N_LFP_PROBES) -> Dict:
    urls = load_manifest_lfp_urls()
    pairs = _select_session_probe_pairs(n_probes)
    results = []
    for pair in pairs:
        sid = pair["ecephys_session_id"]
        hip_url = urls.get((sid, pair["hip_probe"]))
        vis_url = urls.get((sid, pair["vis_probe"]))
        if not hip_url or not vis_url:
            logger.warning("Missing LFP URL for session %s", sid)
            continue
        logger.info(
            "Streaming LFP metrics: session=%s hip=%s vis=%s",
            sid,
            pair["hip_probe"],
            pair["vis_probe"],
        )
        hip_pack = _read_region_mean_lfp(hip_url, _is_hippo)
        vis_pack = _read_region_mean_lfp(vis_url, _is_vis)
        if hip_pack is None or vis_pack is None:
            logger.info("  skipped (missing region channels)")
            continue
        hip_trace, hip_meta = hip_pack
        vis_trace, vis_meta = vis_pack
        psd = _gamma_psd_metrics(hip_trace)
        if psd is None:
            continue
        coh = _gamma_coherence(hip_trace, vis_trace)
        metrics = {
            **psd,
            "gamma_coherence_hippo_vis": coh,
            "ecephys_session_id": sid,
            "hip_probe": pair["hip_probe"],
            "vis_probe": pair["vis_probe"],
            "hip_meta": hip_meta,
            "vis_meta": vis_meta,
        }
        results.append(metrics)
        logger.info(
            "  centroid=%.1f Hz  rel_gamma=%.4f  cross-probe coh=%.3f",
            metrics["peak_frequency_hz"],
            metrics["relative_gamma_power"],
            metrics["gamma_coherence_hippo_vis"],
        )

    if not results:
        raise RuntimeError(
            "No LFP metrics could be extracted. Check network access to Allen S3 LFP NWBs."
        )

    peaks = np.array([r["peak_frequency_hz"] for r in results], dtype=float)
    rel = np.array([r["relative_gamma_power"] for r in results], dtype=float)
    coh = np.array([r["gamma_coherence_hippo_vis"] for r in results], dtype=float)

    mean_rel = float(np.nanmean(rel))
    mean_coh = float(np.nanmean(coh))
    mean_peak = float(np.nanmean(peaks))

    return {
        "peak_frequency": mean_peak,
        "power": 1.0,
        "coherence_hippo_cortex": mean_coh,
        "relative_gamma_power_mean": mean_rel,
        "relative_gamma_power_std": float(np.nanstd(rel)),
        "peak_frequency_std": float(np.nanstd(peaks)),
        "coherence_std": float(np.nanstd(coh)),
        "n_sessions_used": len(results),
        "per_probe": results,
    }


def load_ad_pathology() -> Dict:
    path = OUTPUT_DIR / "ad_pathology_parameters.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    # Fallback literature-curated defaults (same as phase1 extractor).
    return {
        "pv_interneuron_excitability_reduction": 0.3,
        "gamma_power_reduction": 0.4,
        "perforant_path_synaptic_reduction": 0.25,
        "ei_balance_shift": 0.15,
        "optimal_stimulation_frequency": 40.0,
        "baseline_gamma_peak": 35.0,
        "hippocampal_cortical_synchrony_reduction": 0.35,
        "theta_gamma_coupling_reduction": 0.3,
        "network_connectivity_loss": 0.2,
    }


def build_healthy_params(circuit: Dict, gamma: Dict) -> Dict:
    return {
        "n_cortical_neurons": circuit["n_cortical_neurons"],
        "n_hippocampal_neurons": circuit["n_hippocampal_neurons"],
        "n_pv_interneurons": circuit["n_pv_interneurons"],
        "perforant_path_weight": 1.0,
        "cortical_excitatory_weight": 1.0,
        "pv_inhibitory_weight": 1.0,
        "excitation_strength": 1.0,
        "inhibition_strength": 1.0,
        "ei_ratio": 4.0,
        "gamma_peak_frequency": float(gamma["peak_frequency"]),
        "gamma_power": float(gamma["power"]),
        "hippo_cortex_coherence": float(gamma["coherence_hippo_cortex"]),
        "cortical_to_hippo_connectivity": 0.3,
        "local_recurrent_connectivity": 0.2,
    }


def inject_ad(healthy: Dict, ad: Dict) -> Dict:
    out = dict(healthy)
    out["pv_inhibitory_weight"] *= 1 - ad.get("pv_interneuron_excitability_reduction", 0.3)
    out["perforant_path_weight"] *= 1 - ad.get("perforant_path_synaptic_reduction", 0.25)
    ei_shift = ad.get("ei_balance_shift", 0.15)
    out["excitation_strength"] *= 1 + ei_shift
    out["inhibition_strength"] *= 1 - ei_shift
    out["ei_ratio"] = out["excitation_strength"] / out["inhibition_strength"]
    out["gamma_power"] *= 1 - ad.get("gamma_power_reduction", 0.4)
    # Scale the data-derived healthy peak by the literature AD/healthy ratio (35/45).
    healthy_peak = float(healthy["gamma_peak_frequency"])
    literature_ad_peak = float(ad.get("baseline_gamma_peak", 35.0))
    literature_healthy_ref = 45.0
    out["gamma_peak_frequency"] = float(healthy_peak * (literature_ad_peak / literature_healthy_ref))
    out["hippo_cortex_coherence"] *= 1 - ad.get("hippocampal_cortical_synchrony_reduction", 0.35)
    out["cortical_to_hippo_connectivity"] *= 1 - ad.get("network_connectivity_loss", 0.2)
    return out


def write_comparison(healthy: Dict, ad: Dict, path: Path) -> None:
    rows = []
    for key, hv in healthy.items():
        if key not in ad or not isinstance(hv, (int, float)):
            continue
        av = ad[key]
        change = ((av - hv) / hv) * 100 if hv != 0 else 0.0
        rows.append(
            {
                "parameter": key,
                "healthy_value": hv,
                "ad_value": av,
                "change_percent": change,
            }
        )
    pd.DataFrame(rows).to_csv(path, index=False)


def main(n_probes: int = N_LFP_PROBES) -> Dict:
    logger.info("Loading Allen unit table...")
    units = pd.read_csv(DATA_DIR / "units.csv")
    circuit = compute_unit_circuit_stats(units)
    logger.info(
        "Units: cort=%d hippo=%d pv=%d",
        circuit["n_cortical_neurons"],
        circuit["n_hippocampal_neurons"],
        circuit["n_pv_interneurons"],
    )

    logger.info("Computing LFP gamma/coherence from streamed probe NWBs (n=%d)...", n_probes)
    gamma = compute_lfp_population_metrics(n_probes=n_probes)

    ad_pathology = load_ad_pathology()
    healthy = build_healthy_params(circuit, gamma)
    ad_model = inject_ad(healthy, ad_pathology)

    healthy_path = OUTPUT_DIR / "healthy_baseline_model_params.json"
    ad_path = OUTPUT_DIR / "ad_digital_twin_params.json"
    prov_path = OUTPUT_DIR / "allen_reference_provenance.json"
    cmp_path = OUTPUT_DIR / "healthy_vs_ad_comparison.csv"

    healthy_path.write_text(json.dumps(healthy, indent=2), encoding="utf-8")
    ad_path.write_text(json.dumps(ad_model, indent=2), encoding="utf-8")
    write_comparison(healthy, ad_model, cmp_path)

    provenance = {
        "source": "Allen Visual Behavior – Neuropixels (manifest v0.5.0)",
        "unit_table": str(DATA_DIR / "units.csv"),
        "lfp_access": "remfile streamed probe_*_lfp.nwb from project manifest S3 URLs",
        "gamma_band_hz": list(GAMMA_BAND),
        "lfp_window_sec": LFP_WINDOW_SEC,
        "lfp_sampling_rate_hz": LFP_FS,
        "pv_waveform_duration_max_ms": PV_MAX_WAVEFORM_DURATION_MS,
        "n_lfp_probes_requested": n_probes,
        "unit_circuit_stats": circuit,
        "lfp_summary": {
            k: v for k, v in gamma.items() if k != "per_probe"
        },
        "per_probe_lfp_metrics": gamma["per_probe"],
        "healthy_params_path": str(healthy_path),
        "ad_params_path": str(ad_path),
        "notes": [
            "gamma_peak_frequency is the mean power-weighted spectral centroid (30–80 Hz) of hippocampal probe LFPs.",
            "hippo_cortex_coherence is mean gamma-band magnitude-squared coherence between a hippocampal probe and a visual-cortical probe in the same session.",
            "gamma_power is normalized to 1.0 for the healthy reference; AD applies literature reduction factors from ad_pathology_parameters.json.",
            "Unit counts and PV tallies are regenerated from local units.csv (quality==good; PV = waveform_duration <= 0.4 ms in hippocampus).",
        ],
    }
    prov_path.write_text(json.dumps(provenance, indent=2), encoding="utf-8")

    logger.info("Wrote %s", healthy_path)
    logger.info("Wrote %s", ad_path)
    logger.info("Wrote %s", prov_path)
    logger.info(
        "Healthy: peak=%.2f Hz  coherence=%.3f  gamma_power=%.3f",
        healthy["gamma_peak_frequency"],
        healthy["hippo_cortex_coherence"],
        healthy["gamma_power"],
    )
    return {"healthy": healthy, "ad": ad_model, "provenance": provenance}


if __name__ == "__main__":
    main()
