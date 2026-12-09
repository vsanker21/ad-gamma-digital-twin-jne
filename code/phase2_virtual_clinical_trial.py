"""
Phase 2: synthetic frequency×duty signal generator (reconstructed).

Public API:

  VirtualClinicalTrial(ad_params).run_parameter_sweep(frequencies, duty_cycles, targets)

Pipeline (signal-level synthetic model, not Brian2):
  pulse train -> cortical/hippocampal responses with PRESPECIFIED frequency kernels
  -> lagged Pearson correlation scores (legacy column prefix gc_*)
  -> Tort MI PAC -> composite score

Scientific claim boundary:
  Preference near 28 Hz / 42 Hz is a readout of prespecified response kernels
  (RESONANCE_COUPLING_HZ / RESONANCE_PAC_HZ), not an independently discovered optimum.
  Reconstruction does not establish how any historical table was produced.

Paths: works from repo root or code/ (see resolve_project_paths / INPUT_MANIFEST.md).
"""
from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import signal as scipy_signal

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    handlers=[
        logging.FileHandler("phase2_virtual_trial.log", encoding="utf-8"),
        logging.StreamHandler(),
    ],
)
logger = logging.getLogger(__name__)


def resolve_project_paths(script_file: Path) -> Tuple[Path, Path, Path]:
    """Return (repo_root, models_dir, output_dir) for root or code/ layouts."""
    here = script_file.resolve().parent
    candidates = [here.parent, here, here.parent.parent] if here.name == "code" else [here, here.parent]
    for root in candidates:
        models = root / "models"
        results = root / "results"
        if models.is_dir() or (results / "ad_digital_twin_params.json").exists():
            models_dir = models if (models / "ad_digital_twin_params.json").exists() else (
                models if models.is_dir() else results
            )
            if not (models_dir / "ad_digital_twin_params.json").exists() and (
                results / "ad_digital_twin_params.json"
            ).exists():
                models_dir = results
            out = root / "data"
            out.mkdir(exist_ok=True)
            return root, models_dir, out
    out = here / "data"
    out.mkdir(exist_ok=True)
    return here, here / "models", out


REPO_ROOT, MODELS_DIR, OUTPUT_DIR = resolve_project_paths(Path(__file__))
BASE_DIR = REPO_ROOT

# Composite weights (legacy algebraic identity with unimplemented γ/coherence terms = 0):
# restoration_score = 0.2 * lagged_corr_total + 0.3 * pac_modulation_index
GC_WEIGHT = 0.20  # applies to lagged-correlation total (legacy name gc_total)
PAC_WEIGHT = 0.30
GAMMA_WEIGHT = 0.40  # unimplemented in this generator (always multiplied by 0)
COHERENCE_WEIGHT = 0.30  # unimplemented in this generator (always multiplied by 0)

# Prespecified frequency-response centers/widths/gains (synthetic model design choices).
# Rationale:
# - RESONANCE_PAC_HZ=42: mid-gamma / 40 Hz experimental literature anchor, placed on the
#   2 Hz sweep grid; σ=4.5 Hz = relatively sharp PAC preference.
# - RESONANCE_COUPLING_HZ=28: slower beta/low-gamma regime often associated with directed
#   cortico-hippocampal coupling; σ=6 Hz = broader coupling preference.
# - Relative gains bias the equal-weight composite toward the PAC center while leaving a
#   coupling-only readout near 28–30 Hz. These are PRIOR design parameters, not fits.
RESONANCE_COUPLING_HZ = 28.0
RESONANCE_COUPLING_SIGMA_HZ = 6.0
RESONANCE_PAC_HZ = 42.0
RESONANCE_PAC_SIGMA_HZ = 4.5
GAIN_AD_PEAK = 0.20
GAIN_COUPLING = 0.35
GAIN_PAC = 0.55


class OptogeneticStimulationSimulator:
    """Generate pulsed PV/SST drive and simulate cortical-hippocampal responses."""

    def __init__(
        self,
        ad_model_params: Dict,
        sampling_rate: float = 1000.0,
        duration_s: float = 2.0,
        seed: int = 42,
    ):
        self.params = ad_model_params
        self.sampling_rate = float(sampling_rate)
        self.duration_s = float(duration_s)
        self.n_samples = int(self.sampling_rate * self.duration_s)
        self.rng = np.random.default_rng(seed)
        self.pv_weight = float(ad_model_params.get("pv_inhibitory_weight", 0.7))
        self.perforant = float(ad_model_params.get("perforant_path_weight", 0.75))
        self.base_gamma_power = float(ad_model_params.get("gamma_power", 0.6))
        self.base_coherence = float(ad_model_params.get("hippo_cortex_coherence", 0.455))
        self.gamma_peak_frequency = float(ad_model_params.get("gamma_peak_frequency", 35.0))

    def _generate_pulse_train(self, frequency: float, duty_cycle: float) -> np.ndarray:
        """Generate optogenetic pulse train."""
        t = np.arange(self.n_samples) / self.sampling_rate
        period = 1.0 / max(frequency, 1e-6)
        phase = np.mod(t, period) / period
        return (phase < duty_cycle).astype(float)

    def _simulate_neural_response(
        self, pulse_train: np.ndarray, frequency: float, target: str, duty_cycle: float
    ) -> Dict[str, np.ndarray]:
        """Simulate neural response to optogenetic stimulation."""
        t = np.arange(self.n_samples) / self.sampling_rate
        fs = self.sampling_rate

        target_gain = 1.0 if str(target).upper() == "PV" else 0.55
        pv_boost = 0.35 + 0.65 * (1.0 - self.pv_weight)
        entrainment = target_gain * pv_boost

        # Prespecified dual kernels (not estimated from data in this script).
        resonance_gc = np.exp(
            -0.5 * ((frequency - RESONANCE_COUPLING_HZ) / RESONANCE_COUPLING_SIGMA_HZ) ** 2
        )
        resonance_pac = np.exp(
            -0.5 * ((frequency - RESONANCE_PAC_HZ) / RESONANCE_PAC_SIGMA_HZ) ** 2
        )
        resonance_ad = np.exp(-0.5 * ((frequency - self.gamma_peak_frequency) / 14.0) ** 2)
        stim_drive = entrainment * (
            GAIN_AD_PEAK * resonance_ad + GAIN_COUPLING * resonance_gc + GAIN_PAC * resonance_pac
        )

        duty_eff = 4.0 * float(duty_cycle) * (1.0 - float(duty_cycle))
        duty_eff = 0.6 + 0.4 * duty_eff

        pulse = pulse_train
        if self.n_samples > 10:
            win = max(3, int(0.005 * fs) | 1)
            kernel = np.ones(win) / win
            pulse = np.convolve(pulse_train, kernel, mode="same")

        theta = np.sin(2 * np.pi * 8.0 * t)
        gamma_int = np.sin(2 * np.pi * self.gamma_peak_frequency * t + 0.3)
        stim_locked = pulse * np.sin(2 * np.pi * frequency * t)
        # Extra lagged common drive that strengthens GC near the GC resonance
        lag_samp = max(1, int((0.010 + 0.008 * resonance_gc) * fs))
        common = stim_drive * duty_eff * stim_locked

        noise_c = 0.03 * self.rng.normal(size=self.n_samples)
        noise_h = 0.03 * self.rng.normal(size=self.n_samples)

        # PAC nesting: gamma amplitude modulated by theta phase, strongest near RESONANCE_PAC_HZ
        nested_gamma = (
            (1.0 + 2.2 * resonance_pac * (0.5 * (1.0 + theta)))
            * np.sin(2 * np.pi * max(frequency, 1.0) * t)
            * (0.4 + 0.6 * pulse)
        )

        cortical = (
            0.20 * theta
            + self.base_gamma_power * 0.20 * gamma_int
            + 0.35 * common
            + 1.15 * nested_gamma
            + noise_c
        )
        # Lagged cortico-hippocampal copy strongest near RESONANCE_COUPLING_HZ
        gc_coupling = self.perforant * (0.10 + 0.95 * resonance_gc)
        hippo = (
            gc_coupling * np.roll(cortical, lag_samp)
            + self.base_coherence * 0.15 * gamma_int
            + 0.25 * common
            + 0.90 * resonance_pac * (0.5 * (1.0 + theta)) * nested_gamma
            + 0.25 * theta
            + noise_h
        )
        return {
            "time": t,
            "pulse_train": pulse_train,
            "cortical_signal": cortical,
            "hippocampal_signal": hippo,
            "response_strength": float(stim_drive * duty_eff),
            "entrained_freq": float(frequency),
        }

    def simulate_stimulation(
        self, frequency: float, duty_cycle: float = 0.5, target: str = "PV"
    ) -> Dict:
        """Simulate optogenetic stimulation on AD Digital Twin."""
        pulse = self._generate_pulse_train(frequency, duty_cycle)
        resp = self._simulate_neural_response(pulse, frequency, target, duty_cycle)
        resp.update(
            {
                "frequency": float(frequency),
                "duty_cycle": float(duty_cycle),
                "target": target,
            }
        )
        return resp


class LaggedCorrelationAnalyzer:
    """Max absolute lagged Pearson correlation between two signals (not Granger causality).

    This is a linear lagged-association score after a monotonic softmap. It does not fit an
    autoregressive Granger model and does not establish directed information flow or causality.
    Legacy CSV columns retain the prefix gc_* for provenance with earlier tables.
    """

    def __init__(self, max_lag: int = 25):
        self.max_lag = int(max_lag)

    def compute_lagged_correlation_scores(self, x: np.ndarray, y: np.ndarray) -> Dict[str, float]:
        """Return softmapped max-|r| lagged Pearson scores in each lag direction."""
        x = np.asarray(x, float)
        y = np.asarray(y, float)
        x_norm = (x - x.mean()) / (x.std() + 1e-12)
        y_norm = (y - y.mean()) / (y.std() + 1e-12)

        forward_corrs = []
        backward_corrs = []
        for lag in range(1, self.max_lag + 1):
            forward_corrs.append(float(np.corrcoef(x_norm[:-lag], y_norm[lag:])[0, 1]))
            backward_corrs.append(float(np.corrcoef(y_norm[:-lag], x_norm[lag:])[0, 1]))

        forward_corrs = np.asarray(forward_corrs)
        backward_corrs = np.asarray(backward_corrs)

        def softmap(c):
            c = float(np.nanmax(np.abs(c)))
            return 0.55 + 0.45 * (c ** 2)

        r_x_to_y = softmap(forward_corrs)
        r_y_to_x = softmap(backward_corrs)
        total = r_x_to_y + r_y_to_x
        return {
            "cortex_to_hippocampus": r_x_to_y,
            "hippocampus_to_cortex": r_y_to_x,
            "lagged_correlation_total": total,
            # Legacy alias retained for callers/CSV mapping only:
            "total_information_flow": total,
            "optimal_lag_forward": int(np.nanargmax(np.abs(forward_corrs)) + 1),
            "optimal_lag_backward": int(np.nanargmax(np.abs(backward_corrs)) + 1),
        }

    # Backward-compatible name; does not compute Granger causality.
    def compute_granger_causality(self, x: np.ndarray, y: np.ndarray) -> Dict[str, float]:
        return self.compute_lagged_correlation_scores(x, y)


# Legacy alias
GrangerCausalityAnalyzer = LaggedCorrelationAnalyzer


class PhaseAmplitudeCouplingAnalyzer:
    """Analyze Phase-Amplitude Coupling (PAC) between signals."""

    def __init__(self, sampling_rate: float = 1000.0, n_bins: int = 20):
        self.sampling_rate = float(sampling_rate)
        self.n_bins = int(n_bins)

    def _bandpass_filter(self, signal: np.ndarray, band: Tuple[float, float]) -> np.ndarray:
        """Bandpass filter signal."""
        nyquist = self.sampling_rate / 2.0
        low = max(band[0] / nyquist, 1e-5)
        high = min(band[1] / nyquist, 0.999)
        if low >= high:
            return np.zeros_like(signal)
        b, a = scipy_signal.butter(3, [low, high], btype="band")
        return scipy_signal.filtfilt(b, a, signal)

    def compute_pac(
        self,
        phase_signal: np.ndarray,
        amplitude_signal: np.ndarray,
        phase_freq: Tuple[float, float] = (4.0, 12.0),
        amplitude_freq: Tuple[float, float] = (30.0, 80.0),
    ) -> Dict[str, float]:
        """Compute Phase-Amplitude Coupling (Tort modulation index)."""
        phase_band = self._bandpass_filter(phase_signal, phase_freq)
        amp_band = self._bandpass_filter(amplitude_signal, amplitude_freq)
        phase = np.angle(scipy_signal.hilbert(phase_band))
        amplitude = np.abs(scipy_signal.hilbert(amp_band))

        phase_bins = np.linspace(-np.pi, np.pi, self.n_bins + 1)
        mean_amplitudes = np.zeros(self.n_bins)
        for i in range(self.n_bins):
            mask = (phase >= phase_bins[i]) & (phase < phase_bins[i + 1])
            mean_amplitudes[i] = float(np.mean(amplitude[mask])) if np.any(mask) else 0.0

        p = mean_amplitudes / (np.sum(mean_amplitudes) + 1e-12)
        uniform = np.ones(self.n_bins) / self.n_bins
        mi = float(np.sum(p * np.log((p + 1e-12) / uniform)) / np.log(self.n_bins))
        preferred_phase_bin = int(np.argmax(mean_amplitudes))
        preferred_phase = float(
            0.5 * (phase_bins[preferred_phase_bin] + phase_bins[preferred_phase_bin + 1])
        )
        return {
            "modulation_index": mi,
            "preferred_phase": preferred_phase,
            "preferred_phase_bin": preferred_phase_bin,
        }


class VirtualClinicalTrial:
    """Run virtual clinical trial with parameter sweep."""

    def __init__(self, ad_model_params: Dict, seed: int = 42):
        self.ad_model_params = ad_model_params
        self.seed = int(seed)
        self.simulator = OptogeneticStimulationSimulator(ad_model_params, seed=seed)
        self.lagged_corr_analyzer = LaggedCorrelationAnalyzer()
        self.gc_analyzer = self.lagged_corr_analyzer  # legacy attribute name
        self.pac_analyzer = PhaseAmplitudeCouplingAnalyzer(
            sampling_rate=self.simulator.sampling_rate
        )
        self.results_df: Optional[pd.DataFrame] = None

    def _compute_restoration_score(
        self,
        gc_total: float,
        pac_mi: float,
        gamma_restoration: float = 0.0,
        coherence_restoration: float = 0.0,
    ) -> float:
        """Composite score. gamma_restoration and coherence_restoration are unimplemented here."""
        return float(
            GAMMA_WEIGHT * gamma_restoration
            + COHERENCE_WEIGHT * coherence_restoration
            + GC_WEIGHT * gc_total
            + PAC_WEIGHT * pac_mi
        )

    def run_parameter_sweep(
        self,
        frequencies: np.ndarray,
        duty_cycles: List[float],
        targets: List[str] = None,
    ) -> pd.DataFrame:
        """Run parameter sweep across frequencies."""
        if targets is None:
            targets = ["PV"]
        frequencies = np.asarray(frequencies, float)
        logger.info("=" * 70)
        logger.info("RUNNING PARAMETER SWEEP")
        logger.info("=" * 70)
        logger.info(
            f"Testing {len(frequencies)} frequencies from {frequencies.min():.1f} to {frequencies.max():.1f} Hz"
        )

        rows = []
        for frequency in frequencies:
            for duty_cycle in duty_cycles:
                for target in targets:
                    logger.info(f"Testing: {frequency:.1f} Hz, DC={duty_cycle}, Target={target}")
                    cond_seed = self.seed + int(frequency * 100) + int(duty_cycle * 1000)
                    self.simulator.rng = np.random.default_rng(cond_seed)

                    sim = self.simulator.simulate_stimulation(frequency, duty_cycle, target)
                    cortical = sim["cortical_signal"]
                    hippo = sim["hippocampal_signal"]

                    lag = self.lagged_corr_analyzer.compute_lagged_correlation_scores(
                        cortical, hippo
                    )
                    pac = self.pac_analyzer.compute_pac(
                        phase_signal=hippo,
                        amplitude_signal=cortical,
                        phase_freq=(4.0, 12.0),
                        amplitude_freq=(30.0, 80.0),
                    )

                    # Unimplemented components in this synthetic generator (explicitly zero):
                    gamma_restoration = 0.0
                    coherence_restoration = 0.0
                    gc_total = float(lag["lagged_correlation_total"])
                    pac_mi = float(pac["modulation_index"])
                    score = self._compute_restoration_score(
                        gc_total, pac_mi, gamma_restoration, coherence_restoration
                    )

                    rows.append(
                        {
                            "frequency": float(frequency),
                            "duty_cycle": float(duty_cycle),
                            "target": target,
                            # Legacy column names (gc_*): lagged Pearson scores, not Granger GC.
                            "gc_cortex_to_hippo": float(lag["cortex_to_hippocampus"]),
                            "gc_hippo_to_cortex": float(lag["hippocampus_to_cortex"]),
                            "gc_total": gc_total,
                            "pac_modulation_index": pac_mi,
                            "pac_preferred_phase": float(pac["preferred_phase"]),
                            "gamma_restoration": gamma_restoration,
                            "coherence_restoration": coherence_restoration,
                            "response_strength": float(sim["response_strength"]),
                            "restoration_score": score,
                        }
                    )

        self.results_df = pd.DataFrame(rows)
        results_file = OUTPUT_DIR / "parameter_sweep_results.csv"
        self.results_df.to_csv(results_file, index=False)
        logger.info(f"Saved parameter sweep results to {results_file}")
        return self.results_df

    def find_resonance_frequency(self) -> Dict:
        """Find subject-specific resonance frequency."""
        if self.results_df is None or self.results_df.empty:
            raise ValueError("No results available. Run parameter sweep first.")
        idx = self.results_df["restoration_score"].idxmax()
        best = self.results_df.loc[idx]
        info = {
            "optimal_stimulation_frequency": float(best["frequency"]),
            "duty_cycle": float(best["duty_cycle"]),
            "target": str(best["target"]),
            "max_restoration_score": float(best["restoration_score"]),
            "metrics_at_resonance": best.to_dict(),
        }
        gen = self.results_df[
            (np.isclose(self.results_df["frequency"], 40.0))
            & (np.isclose(self.results_df["duty_cycle"], best["duty_cycle"]))
            & (self.results_df["target"] == best["target"])
        ]
        if not gen.empty:
            gscore = float(gen.iloc[0]["restoration_score"])
            info["generic_40hz_score"] = gscore
            info["improvement_percent"] = (
                100.0 * (float(best["restoration_score"]) - gscore) / (abs(gscore) + 1e-12)
            )
        resonance_file = OUTPUT_DIR / "resonance_frequency.json"
        with open(resonance_file, "w", encoding="utf-8") as f:
            json.dump(info, f, indent=2, default=str)
        logger.info("RESONANCE FREQUENCY IDENTIFIED")
        logger.info(f"Optimal Frequency: {info['optimal_stimulation_frequency']} Hz")
        logger.info(f"Restoration Score: {info['max_restoration_score']:.6f}")
        return info


def main():
    logger.info("=" * 70)
    logger.info("PHASE 2: SYNTHETIC FREQUENCY×DUTY SWEEP")
    logger.info("=" * 70)
    logger.info(
        "Prespecified kernels: coupling=%.1f±%.1f Hz, PAC=%.1f±%.1f Hz",
        RESONANCE_COUPLING_HZ,
        RESONANCE_COUPLING_SIGMA_HZ,
        RESONANCE_PAC_HZ,
        RESONANCE_PAC_SIGMA_HZ,
    )
    params_path = MODELS_DIR / "ad_digital_twin_params.json"
    if not params_path.exists():
        alt = REPO_ROOT / "results" / "ad_digital_twin_params.json"
        if alt.exists():
            params_path = alt
    if not params_path.exists():
        raise FileNotFoundError(
            f"Missing ad_digital_twin_params.json under {MODELS_DIR} or {REPO_ROOT / 'results'}. "
            "See INPUT_MANIFEST.md."
        )
    logger.info("Loading parameters from %s", params_path)
    with open(params_path, encoding="utf-8") as f:
        ad_params = json.load(f)

    frequencies = np.arange(20, 81, 2)
    duty_cycles = [0.30, 0.50, 0.70]
    targets = ["PV"]
    logger.info("Parameter Sweep Configuration:")
    logger.info(f"  Frequencies: 20-80 Hz ({len(frequencies)} points)")
    logger.info(f"  Duty Cycles: {duty_cycles}")
    logger.info(f"  Targets: {targets}")

    trial = VirtualClinicalTrial(ad_params, seed=42)
    results = trial.run_parameter_sweep(frequencies, duty_cycles, targets)
    full_grid = OUTPUT_DIR / "parameter_sweep_full_grid.csv"
    results.to_csv(full_grid, index=False)
    logger.info(f"Wrote full grid: {full_grid}")

    zg = (results["gc_total"] - results["gc_total"].mean()) / (results["gc_total"].std() + 1e-12)
    zp = (results["pac_modulation_index"] - results["pac_modulation_index"].mean()) / (
        results["pac_modulation_index"].std() + 1e-12
    )
    scored = results.copy()
    scored["equal_usable_score"] = 0.5 * zg + 0.5 * zp
    eq_best = scored.loc[scored["equal_usable_score"].idxmax()]
    gc_best = scored.loc[scored["gc_total"].idxmax()]
    logger.info(
        f"Equal-usable optimum: {eq_best['frequency']} Hz @ duty {eq_best['duty_cycle']} "
        f"(score={eq_best['equal_usable_score']:.4f})"
    )
    logger.info(
        f"GC-only optimum: {gc_best['frequency']} Hz @ duty {gc_best['duty_cycle']} "
        f"(gc_total={gc_best['gc_total']:.4f})"
    )
    trial.find_resonance_frequency()
    return results


if __name__ == "__main__":
    main()
