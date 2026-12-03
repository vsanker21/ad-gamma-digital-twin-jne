"""
Brian2 membrane-voltage power sweep driver (reported 20–80 Hz, 5 Hz steps).

This is the driver used for the reported re-run results in
results/productB_brian2_power_sweep_5hz.csv and
results/brian2_power_sweep_config.json.

Scientific scope:
  Cortical and hippocampal spike rates are typically ~0 under the packaged
  network parameters; PV rates are high (~260–282 Hz). “Gamma power” is
  band-limited power of the mean membrane-voltage trace, not restoration of
  a functioning cortical–hippocampal spiking network.
"""
from __future__ import annotations

import json
import importlib.util
import random
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parent.parent
SEED = 42
FREQUENCIES = list(np.arange(20.0, 85.0, 5.0))
DUTY = 0.5
DURATION_MS = 1000.0


def set_seeds(seed: int = SEED) -> None:
    random.seed(seed)
    np.random.seed(seed)


def load_model():
    path = ROOT / "brian2" / "digital_twin_biophysical.py"
    spec = importlib.util.spec_from_file_location("digital_twin_biophysical", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    params = json.loads((PROJECT / "models" / "ad_digital_twin_params.json").read_text(encoding="utf-8"))
    return mod.DigitalTwinBiophysicalModel(params), params


def main() -> dict:
    set_seeds(SEED)
    model, params = load_model()
    rows = []
    for freq in FREQUENCIES:
        set_seeds(SEED)  # identical seed each frequency for comparability of RNG streams start
        result = model.simulate_with_stimulation(float(freq), duty_cycle=DUTY, duration=DURATION_MS)
        rows.append(
            {
                "frequency_hz": float(freq),
                "duty_cycle": DUTY,
                "duration_ms": DURATION_MS,
                "random_seed": SEED,
                "cortical_rate_hz": float(result["cortical_rate"]),
                "hippocampal_rate_hz": float(result["hippocampal_rate"]),
                "pv_rate_hz": float(result["pv_rate"]),
                "cortical_gamma_band_voltage_power": float(result["cortical_gamma_power"]),
                "hippocampal_gamma_band_voltage_power": float(result["hippocampal_gamma_power"]),
            }
        )
        print(
            f"f={freq:.0f} cortex={result['cortical_rate']:.2f} "
            f"hippo={result['hippocampal_rate']:.2f} pv={result['pv_rate']:.2f} "
            f"Vpower_hippo={result['hippocampal_gamma_power']:.6g}"
        )

    df = pd.DataFrame(rows)
    out_dir = ROOT / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / "productB_brian2_power_sweep_5hz.csv"
    df.to_csv(csv_path, index=False)

    best = df.loc[df["hippocampal_gamma_band_voltage_power"].idxmax()]
    # Prefer new column names; fall back if older CSV schema
    power_col = (
        "hippocampal_gamma_band_voltage_power"
        if "hippocampal_gamma_band_voltage_power" in df.columns
        else "hippocampal_gamma_power"
    )
    if power_col not in df.columns:
        power_col = [c for c in df.columns if "hippocampal" in c and "power" in c][0]
    best = df.loc[df[power_col].idxmax()]

    config = {
        "driver": "modeling_materials/code/run_brian2_power_sweep.py",
        "model_source": "modeling_materials/brian2/digital_twin_biophysical.py",
        "params_file": "models/ad_digital_twin_params.json",
        "params_loaded": params,
        "frequencies_hz": FREQUENCIES,
        "duty_cycle": DUTY,
        "duration_ms": DURATION_MS,
        "random_seed": SEED,
        "numpy_seed_policy": "np.random.seed(SEED) and random.seed(SEED) reset before each frequency",
        "metric": (
            "Welch band power (30–80 Hz) of mean membrane voltage across a subset of "
            "recorded neurons; not spike-based LFP and not proof of network restoration"
        ),
        "observed_optimum_frequency_hz": float(best["frequency_hz"] if "frequency_hz" in best else best.get("frequency", np.nan)),
        "observed_optimum_metric_value": float(best[power_col]),
        "biological_claim_boundary": (
            "Under packaged parameters, cortical and hippocampal spike rates remain near zero "
            "while PV rates are high. A peak in voltage-fluctuation band power does not "
            "demonstrate restoration of a functioning cortical–hippocampal spiking network."
        ),
        "note_on_module_main": (
            "digital_twin_biophysical.py __main__ historically tested only [28, 40, 50] Hz; "
            "this driver is the source of the reported 13-frequency 20–80 Hz (5 Hz) sweep."
        ),
        "csv": str(csv_path),
    }
    (out_dir / "brian2_power_sweep_config.json").write_text(json.dumps(config, indent=2), encoding="utf-8")
    print(json.dumps({k: config[k] for k in config if k != "params_loaded"}, indent=2))
    return config


if __name__ == "__main__":
    main()
