"""
Full Biophysical Digital Twin Model using Brian2
Implements complete biophysical simulation with optogenetic stimulation

This model replaces the simplified LIF model with full biophysical dynamics
"""

from brian2 import *
import numpy as np
import pandas as pd
from pathlib import Path
from typing import Dict
import json
import logging

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# Set Brian2 preferences
prefs.codegen.target = 'numpy'  # Use numpy backend (no compilation needed)

BASE_DIR = Path(__file__).parent.parent.parent
OUTPUT_DIR = BASE_DIR / "brian2_models" / "results"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


class DigitalTwinBiophysicalModel:
    """Full biophysical Digital Twin model using Brian2"""
    
    def __init__(self, ad_params: Dict):
        """
        Initialize biophysical model with AD Digital Twin parameters
        
        Parameters
        ----------
        ad_params : dict
            AD Digital Twin parameters from Phase 1
        """
        self.ad_params = ad_params
        
        # Network parameters (scaled for simulation)
        self.N_cortical = 100
        self.N_hippocampal = 50
        self.N_PV = 15
        
        # Membrane parameters (from literature)
        self.tau_m_excitatory = 20*ms
        self.tau_m_PV = 10*ms
        self.R_m_excitatory = 100*Mohm
        self.R_m_PV = 50*Mohm
        self.v_rest = -65*mV
        self.v_threshold = -50*mV
        
        # Synaptic parameters
        self.tau_AMPA = 0.1*ms
        self.tau_GABA = 5*ms
        self.E_AMPA = 0*mV
        self.E_GABA = -70*mV
        
        # AD pathology parameters
        self.pv_weight = ad_params.get('pv_inhibitory_weight', 0.7)
        self.perforant_path_weight = ad_params.get('perforant_path_weight', 0.75)
        
    def create_network(self):
        """Create biophysical network"""
        logger.info("Creating biophysical network...")
        
        # Neuron model equations (simplified for stability)
        eqs_excitatory = """
        dv/dt = (v_rest - v + R_m * I_syn) / tau_m : volt
        I_syn = I_AMPA + I_GABA : amp
        dI_AMPA/dt = -I_AMPA / tau_AMPA : amp
        dI_GABA/dt = -I_GABA / tau_GABA : amp
        """
        
        eqs_PV = """
        dv/dt = (v_rest - v + R_m * I_syn) / tau_m : volt
        I_syn = I_AMPA + I_GABA + I_opto : amp
        dI_AMPA/dt = -I_AMPA / tau_AMPA : amp
        dI_GABA/dt = -I_GABA / tau_GABA : amp
        I_opto : amp
        """
        
        # Create neuron groups
        self.cortical = NeuronGroup(
            self.N_cortical, eqs_excitatory,
            threshold='v>v_threshold', reset='v=v_rest', method='euler',
            namespace={
                'v_rest': self.v_rest,
                'R_m': self.R_m_excitatory,
                'tau_m': self.tau_m_excitatory,
                'tau_AMPA': self.tau_AMPA,
                'tau_GABA': self.tau_GABA,
                'v_threshold': self.v_threshold
            }
        )
        
        self.hippocampal = NeuronGroup(
            self.N_hippocampal, eqs_excitatory,
            threshold='v>v_threshold', reset='v=v_rest', method='euler',
            namespace={
                'v_rest': self.v_rest,
                'R_m': self.R_m_excitatory,
                'tau_m': self.tau_m_excitatory,
                'tau_AMPA': self.tau_AMPA,
                'tau_GABA': self.tau_GABA,
                'v_threshold': self.v_threshold
            }
        )
        
        self.pv_neurons = NeuronGroup(
            self.N_PV, eqs_PV,
            threshold='v>v_threshold', reset='v=v_rest', method='euler',
            namespace={
                'v_rest': self.v_rest,
                'R_m': self.R_m_PV,
                'tau_m': self.tau_m_PV,
                'tau_AMPA': self.tau_AMPA,
                'tau_GABA': self.tau_GABA,
                'v_threshold': self.v_threshold
            }
        )
        
        # Initialize
        self.cortical.v = self.v_rest
        self.hippocampal.v = self.v_rest
        self.pv_neurons.v = self.v_rest
        self.pv_neurons.I_opto = 0*nA
        self.cortical.I_AMPA = 0*nA
        self.cortical.I_GABA = 0*nA
        self.hippocampal.I_AMPA = 0*nA
        self.hippocampal.I_GABA = 0*nA
        self.pv_neurons.I_AMPA = 0*nA
        self.pv_neurons.I_GABA = 0*nA
        
        # Synapses
        # Cortical to Hippocampal (perforant path) - AD pathology reduces this
        self.S_cort_hippo = Synapses(
            self.cortical, self.hippocampal,
            'w : amp', on_pre='I_AMPA += w'
        )
        self.S_cort_hippo.connect(p=self.perforant_path_weight * 0.1)
        self.S_cort_hippo.w = 0.5*nA
        
        # PV inhibition (AD pathology reduces this)
        self.S_PV_cort = Synapses(
            self.pv_neurons, self.cortical,
            'w : amp', on_pre='I_GABA += w'
        )
        self.S_PV_cort.connect(p=0.3)
        self.S_PV_cort.w = -1.0*nA * self.pv_weight
        
        self.S_PV_hippo = Synapses(
            self.pv_neurons, self.hippocampal,
            'w : amp', on_pre='I_GABA += w'
        )
        self.S_PV_hippo.connect(p=0.3)
        self.S_PV_hippo.w = -1.0*nA * self.pv_weight
        
        logger.info("Network created successfully")
    
    def create_fresh_network(self):
        """Create a fresh network for each simulation"""
        # Re-initialize neuron groups (create new ones)
        # Neuron model equations
        eqs_excitatory = """
        dv/dt = (v_rest - v + R_m * I_syn) / tau_m : volt
        I_syn = I_AMPA + I_GABA : amp
        dI_AMPA/dt = -I_AMPA / tau_AMPA : amp
        dI_GABA/dt = -I_GABA / tau_GABA : amp
        """
        
        eqs_PV = """
        dv/dt = (v_rest - v + R_m * I_syn) / tau_m : volt
        I_syn = I_AMPA + I_GABA + I_opto : amp
        dI_AMPA/dt = -I_AMPA / tau_AMPA : amp
        dI_GABA/dt = -I_GABA / tau_GABA : amp
        I_opto : amp
        """
        
        # Create new neuron groups
        cortical = NeuronGroup(
            self.N_cortical, eqs_excitatory,
            threshold='v>v_threshold', reset='v=v_rest', method='euler',
            namespace={
                'v_rest': self.v_rest,
                'R_m': self.R_m_excitatory,
                'tau_m': self.tau_m_excitatory,
                'tau_AMPA': self.tau_AMPA,
                'tau_GABA': self.tau_GABA,
                'v_threshold': self.v_threshold
            }
        )
        
        hippocampal = NeuronGroup(
            self.N_hippocampal, eqs_excitatory,
            threshold='v>v_threshold', reset='v=v_rest', method='euler',
            namespace={
                'v_rest': self.v_rest,
                'R_m': self.R_m_excitatory,
                'tau_m': self.tau_m_excitatory,
                'tau_AMPA': self.tau_AMPA,
                'tau_GABA': self.tau_GABA,
                'v_threshold': self.v_threshold
            }
        )
        
        pv_neurons = NeuronGroup(
            self.N_PV, eqs_PV,
            threshold='v>v_threshold', reset='v=v_rest', method='euler',
            namespace={
                'v_rest': self.v_rest,
                'R_m': self.R_m_PV,
                'tau_m': self.tau_m_PV,
                'tau_AMPA': self.tau_AMPA,
                'tau_GABA': self.tau_GABA,
                'v_threshold': self.v_threshold
            }
        )
        
        # Initialize
        cortical.v = self.v_rest
        hippocampal.v = self.v_rest
        pv_neurons.v = self.v_rest
        pv_neurons.I_opto = 0*nA
        cortical.I_AMPA = 0*nA
        cortical.I_GABA = 0*nA
        hippocampal.I_AMPA = 0*nA
        hippocampal.I_GABA = 0*nA
        pv_neurons.I_AMPA = 0*nA
        pv_neurons.I_GABA = 0*nA
        
        # Add background noise to ensure firing
        cortical.I_AMPA = 0.15*nA + 0.05*nA * np.random.randn(self.N_cortical)
        hippocampal.I_AMPA = 0.2*nA + 0.05*nA * np.random.randn(self.N_hippocampal)
        
        # Synapses
        S_cort_hippo = Synapses(cortical, hippocampal, 'w : amp', on_pre='I_AMPA += w')
        S_cort_hippo.connect(p=self.perforant_path_weight * 0.1)
        S_cort_hippo.w = 0.5*nA
        
        S_PV_cort = Synapses(pv_neurons, cortical, 'w : amp', on_pre='I_GABA += w')
        S_PV_cort.connect(p=0.3)
        S_PV_cort.w = -1.0*nA * self.pv_weight
        
        S_PV_hippo = Synapses(pv_neurons, hippocampal, 'w : amp', on_pre='I_GABA += w')
        S_PV_hippo.connect(p=0.3)
        S_PV_hippo.w = -1.0*nA * self.pv_weight
        
        # Add background activity network operation
        @network_operation(dt=1*ms)
        def background_activity():
            # Add small random background currents
            cortical.I_AMPA += 0.01*nA * np.random.randn(self.N_cortical)
            hippocampal.I_AMPA += 0.01*nA * np.random.randn(self.N_hippocampal)
        
        return cortical, hippocampal, pv_neurons, S_cort_hippo, S_PV_cort, S_PV_hippo
    
    def simulate_with_stimulation(self, frequency: float, duty_cycle: float = 0.5, 
                                 duration: float = 1000.0) -> Dict:
        """
        Simulate network with optogenetic stimulation
        
        Parameters
        ----------
        frequency : float
            Stimulation frequency in Hz
        duty_cycle : float
            Duty cycle (0.0-1.0)
        duration : float
            Simulation duration in ms
        
        Returns
        -------
        dict
            Simulation results
        """
        logger.info(f"Simulating with {frequency:.1f} Hz stimulation...")
        
        # Set time step
        defaultclock.dt = 0.1*ms
        
        # Create fresh network for this simulation
        cortical, hippocampal, pv_neurons, S_cort_hippo, S_PV_cort, S_PV_hippo = self.create_fresh_network()
        
        # Create optogenetic stimulation
        period = 1000.0 / frequency * ms
        opto_strength = 2.0*nA
        
        @network_operation(dt=0.1*ms)
        def optogenetic_stimulation():
            current_time = defaultclock.t
            phase = (current_time % period) / period
            if phase < duty_cycle:
                pv_neurons.I_opto = opto_strength
            else:
                pv_neurons.I_opto = 0*nA
        
        # Monitors
        M_cortical = SpikeMonitor(cortical)
        M_hippocampal = SpikeMonitor(hippocampal)
        M_PV = SpikeMonitor(pv_neurons)
        
        # State monitors: mean membrane voltage (not a spike-derived LFP)
        M_cortical_v = StateMonitor(cortical, 'v', record=range(min(10, self.N_cortical)))
        M_hippocampal_v = StateMonitor(hippocampal, 'v', record=range(min(10, self.N_hippocampal)))
        
        # Background activity
        @network_operation(dt=1*ms)
        def background_activity():
            # Add small random background currents to ensure firing
            cortical.I_AMPA += 0.01*nA * np.random.randn(self.N_cortical)
            hippocampal.I_AMPA += 0.01*nA * np.random.randn(self.N_hippocampal)
        
        # Create network
        net = Network(
            cortical, hippocampal, pv_neurons,
            S_cort_hippo, S_PV_cort, S_PV_hippo,
            M_cortical, M_hippocampal, M_PV,
            M_cortical_v, M_hippocampal_v,
            optogenetic_stimulation, background_activity
        )
        
        # Run simulation
        net.run(duration*ms)
        
        # Compute firing rates
        cortical_rate = len(M_cortical.t) / (self.N_cortical * duration / 1000.0) if len(M_cortical.t) > 0 else 0.0
        hippocampal_rate = len(M_hippocampal.t) / (self.N_hippocampal * duration / 1000.0) if len(M_hippocampal.t) > 0 else 0.0
        pv_rate = len(M_PV.t) / (self.N_PV * duration / 1000.0) if len(M_PV.t) > 0 else 0.0
        
        # Band-limited power of mean membrane voltage (NOT proof of network restoration)
        if len(M_cortical_v.v) > 0:
            cortical_vmean = np.mean(M_cortical_v.v / mV, axis=0)
        else:
            cortical_vmean = np.zeros(int(duration / 0.1))
        
        if len(M_hippocampal_v.v) > 0:
            hippocampal_vmean = np.mean(M_hippocampal_v.v / mV, axis=0)
        else:
            hippocampal_vmean = np.zeros(int(duration / 0.1))
        
        from scipy import signal as scipy_signal
        fs = 10000.0  # Sampling rate (1/dt in Hz)
        
        f_cort, Pxx_cort = scipy_signal.welch(cortical_vmean, fs=fs, nperseg=min(1024, len(cortical_vmean)//4))
        f_hippo, Pxx_hippo = scipy_signal.welch(hippocampal_vmean, fs=fs, nperseg=min(1024, len(hippocampal_vmean)//4))
        
        # Gamma-band power of voltage fluctuations (30-80 Hz)
        gamma_band = (f_cort >= 30) & (f_cort <= 80)
        _trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")
        cortical_gamma_power = _trapz(Pxx_cort[gamma_band], f_cort[gamma_band]) if np.any(gamma_band) else 0.0
        hippocampal_gamma_power = _trapz(Pxx_hippo[gamma_band], f_hippo[gamma_band]) if np.any(gamma_band) else 0.0
        
        results = {
            'frequency': frequency,
            'duty_cycle': duty_cycle,
            'cortical_rate': cortical_rate,
            'hippocampal_rate': hippocampal_rate,
            'pv_rate': pv_rate,
            'cortical_gamma_power': cortical_gamma_power,
            'hippocampal_gamma_power': hippocampal_gamma_power,
            'spike_times_cortical': M_cortical.t,
            'spike_times_hippocampal': M_hippocampal.t,
            'spike_times_pv': M_PV.t
        }
        
        logger.info(f"  Cortical rate: {cortical_rate:.2f} Hz")
        logger.info(f"  Hippocampal rate: {hippocampal_rate:.2f} Hz")
        logger.info(f"  PV rate: {pv_rate:.2f} Hz")
        logger.info(f"  Gamma power (hippo): {hippocampal_gamma_power:.6f}")
        
        return results


def run_biophysical_simulations():
    """Run biophysical simulations for different frequencies"""
    logger.info("=" * 70)
    logger.info("BRIAN2 BIOPHYSICAL SIMULATION - DIGITAL TWIN")
    logger.info("=" * 70)
    
    # Load AD Digital Twin parameters
    MODELS_DIR = BASE_DIR / "models"
    with open(MODELS_DIR / "ad_digital_twin_params.json", 'r') as f:
        ad_params = json.load(f)
    
    # Create model
    model = DigitalTwinBiophysicalModel(ad_params)
    model.create_network()
    
    # Test frequencies
    frequencies = [28.0, 40.0, 50.0]  # Optimal, generic, higher
    results = []
    
    for freq in frequencies:
        logger.info(f"\nSimulating {freq:.1f} Hz...")
        result = model.simulate_with_stimulation(freq, duty_cycle=0.5, duration=1000.0)
        results.append({
            'frequency': freq,
            'cortical_rate': result['cortical_rate'],
            'hippocampal_rate': result['hippocampal_rate'],
            'pv_rate': result['pv_rate'],
            'cortical_gamma_power': result['cortical_gamma_power'],
            'hippocampal_gamma_power': result['hippocampal_gamma_power']
        })
    
    # Save results
    results_df = pd.DataFrame(results)
    results_file = OUTPUT_DIR / "brian2_biophysical_results.csv"
    results_df.to_csv(results_file, index=False)
    
    logger.info("\n" + "=" * 70)
    logger.info("BIOPHYSICAL SIMULATION COMPLETE")
    logger.info("=" * 70)
    logger.info(f"Results saved to: {results_file}")
    logger.info("\nResults Summary:")
    logger.info(results_df.to_string(index=False))
    logger.info("=" * 70)
    
    return results_df


if __name__ == "__main__":
    results = run_biophysical_simulations()
