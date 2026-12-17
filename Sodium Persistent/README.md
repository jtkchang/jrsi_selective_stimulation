# Selective Stimulation: Sodium Persistent Case Study

## Overview

This folder investigates selective stimulation of neurons with conductances for a sodium persistent channel embedded into a traditional Hodgkin-Huxley neuron.  

## Folder Structure

* hh_NaL.m			- Implements a 4D Hodgkin-Huxley model with optional Na+ leak and time-polynomial stimulation.
* robustnessAnalysis.m		- Script to plot analysis of how robust efficient stimulation waveforms are to varying levels of noise in terms of how selective the waveform is.
* seedSearch.m			- Searches for polynomial stimulus seeds that reliably elicit a target response
* selectivePDA.m		- Performs selective stimulation search between traditional HH neurons and those with a sodium persistent channel.  
* spatialSim_NaL.m		- Stimulates the response of two neurons to a given stimulus waveform, one traditional Hodgkin-Huxley and one with a persistent sodium channel (conductance passed in as an input).

* strdurAnalysis folder
	* chronaxisCalculator.m	- Binary search for chronaxie of 4D Hodgkin-Huxley model
	* norm_hh_Nal_4d.m	- Implements a 4D Hodgkin-Huxley model with optional Na+ leak and interpolated time-varying stimulation.
	* strDurCurves.m	- Script to plot strength-duration curves for Hodgkin-Huxley model with varying levels of persistent sodium channel conductances.

* 2D HH folder
	* hh_NaL_2d.m		- Implements a 2D Hodgkin–Huxley model with instantaneous sodium activation, h–n coupling, optional Na⁺ leak, and time‑polynomial stimulation.
	* norm_hh_NaL_2d.m	- Implements a 2D Hodgkin–Huxley model with instantaneous sodium activation, h–n coupling, optional Na+ leak, and interpolated time‑varying stimulation.
	* notchAnalysis.m	- Script that sweeps across a stimulus with increasing gap sizes between hyperpolarizing phase and depolarizing phase. This stimulus is applied to a 2D reduced Hodgkin–Huxley model with/without persistent Na⁺ leak.  Resultant trajectories are plotted against a pre-discovered separatrix between quiescence and repetitive firing limit cycle.
	* seedSearch.m		- Searches for polynomial stimulus seeds that reliably elicit a target response (only one selective activation), and saving all seeds that succeed.	
	* selectivePDA.m	- Performs selective stimulation search between reduced 2D HH neurons and those with a sodium persistent current.
	* separatrixSearch.m	- Identifies the separatrix through trial-and-error of a reduced 2D Hodgkin-Huxley model
	* spatialSim_NaL.m	- Stimulates the response of two neurons to a given stimulus waveform, one reduced 2D Hodgkin-Huxley, and one with a persistent sodium channel (conductance passed in as an input).
	* strDurCurves.m	- Evaluates strength-duration curve for the reduced 2D Hodgkin-Huxley model with different persistent sodium leak channels.
	* trimOptimals.m 	- Trims ends of the polynomially-based stimulus to reduce artifacts.

## What to run
1. If interested in running PDA to find efficient selective stimulation, use selectivePDA.m in the home folder.  If interested in running PDA for the reduced 2D Hodgkin-Huxley, use 2D HH/selectivePDA.m
2. Both of these files use seeds obtained through seedSearch.m in their respective folders.  Sample seeds have been included in both folders.  

---

**Last Updated:** February 2026  

