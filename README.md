# Selective Stimulation Project Documentation

## Overview
This project investigates selective stimulation of individual nerve fibers in a nerve bundle using electrical stimulation. The work focuses on understanding how different experimental parameters (activation curve properties, channel conductances, neuron diameter) affect the selectivity of neural stimulation using computational modeling and numerical analysis.

## Built With/Tested On

MATLAB versions 2023b, 2025b

## Top-Level Directories

### 1. **Type 2 vs 3/**

Analysis of how activation curve property differences can allow for selectivity as shown using type 2 versus type 3 (Clay et al. variant) as a case study.

#### **Scripts to Run**

* `seedSearch.m`   - Because finding a selective stimulus to start is not always easy, this is a helper file to simply try and find a few starting seeds where selectivity already occurs.  This is used to kickstart selectivePDA which will then shape that starting seed to an energy efficient form.  Its output is `seeds20.mat`, which `selectivePDA.m` will read.  
* `selectivePDA.m`   - this is the main file to run.  Takes in a jobID as an input to both fix random number seed as well as allow for multiple runs.  

#### **Auxillary Files**

* `spatialSim.m`   - Auxiliary file to support selectivePDA. This script produces the outputs of both type 2 and type 3 neuron given stimulation parameters.
* `phh1.m` - Auxillary file modeling traditional Hodgkin-Huxley model exhibiting type 2 behavior.  This function uses as inputs polynomial coefficients.
* `pph2.m` - Auxillary file Clay et al. variant of Hodgkin-Huxley exhibiting type 3 behavior.  This function uses as inputs polynomial coefficients.

#### **Resonance Analysis**

* `resonanceTest.m` - Script to analyze resonance properties of the stimulus waveforms.  

#### **Strength-Duration Curve Analysis**

* `strengthDurationAnalysis/chronaxisCalculator.m` - Script to run binary search for chronaxie of both type 2 and type 3 neurons.
* `strengthDurationAnalysis/strDurCurves.m` - Script to plot strength-duration curves for both type 2 and type 3 neurons.  
* `strengthDurationAnalysis/hh1.m` - Auxillary function for traditional Hodgkin-Huxley model exhibiting type 2 behavior.  This function uses as inputs rectangular pulse waveforms versus polynomial coefficients.
* `strengthDurationAnalysis/hh2.m` - Auxillary function for Clay et al. variant of Hodgkin-Huxley exhibiting type 3 behavior.  This function uses as inputs rectangular pulse waveforms versus polynomial coefficients.

***

### 2. **Sodium Persistent/**

Analysis of how channel conductance differences can allow for selectivity as shown by adding a persistent sodium leak channel to the Hodgkin-Huxley model as a case study.

#### **Main Scripts to Run**

* `seedSearch.m`			- Searches for polynomial stimulus seeds that reliably elicit a target response
* `selectivePDA.m`		- Performs selective stimulation search between traditional HH neurons and those with a sodium persistent channel.  

#### **Auxillary Files**

* `spatialSim_NaL.m`		- Stimulates the response of two neurons to a given stimulus waveform, one traditional Hodgkin-Huxley and one with a persistent sodium channel (conductance passed in as an input).
* `hh_NaL.m`			- Auxillary function for a 4D Hodgkin-Huxley model with optional Na+ leak and time-polynomial stimulation.
varying levels of noise in terms of how selective the waveform is.

#### **Robustness Analysis**

* `robustnessAnalysis.m`		- Script to plot analysis of how robust efficient stimulation waveforms are to 

#### **Strength-Duration Curve Analysis**

* `strengthDurationAnalysis/chronaxisCalculator.m`	- Binary search for chronaxie of 4D Hodgkin-Huxley model
* `strengthDurationAnalysis/strDurCurves.m`	- Script to plot strength-duration curves for Hodgkin-Huxley model with varying levels of persistent sodium channel conductances.
* `strengthDurationAnalysis/norm_hh_Nal_4d.m`	- Implements a 4D Hodgkin-Huxley model with optional Na+ leak and interpolated time-varying stimulation.
* `reduced2DAnalysis/strDurCurves.m`	- Evaluates strength-duration curve for the reduced 2D Hodgkin-Huxley model with different persistent sodium leak channels.

#### **Reduced 2D Hodgkin-Huxley Selective Stimulation Search**

* `reduced2DAnalysis/seedSearch.m`		- Searches for polynomial stimulus seeds that reliably elicit a target response (only one selective activation), and saving all seeds that succeed.	
* `reduced2DAnalysis/selectivePDA.m`	- Performs selective stimulation search between reduced 2D HH neurons and those with a sodium persistent current.
* `reduced2DAnalysis/hh_NaL_2d.m`		- Implements a 2D Hodgkin–Huxley model with instantaneous sodium activation, h–n coupling, optional Na⁺ leak, and time‑polynomial stimulation.
* `reduced2DAnalysis/spatialSim_NaL.m`	- Stimulates the response of two neurons to a given stimulus waveform, one reduced 2D Hodgkin-Huxley, and one with a persistent sodium channel (conductance passed in as an input).
* `reduced2DAnalysis/trimOptimals.m` 	- Trims ends of the polynomial-based stimulus to reduce artifacts.

#### **Reduced 2D Hodgkin-Huxley Notch Analysis**

* `reduced2DAnalysis/notchAnalysis.m`	- Sweeps across a stimulus with increasing gap sizes between hyperpolarizing phase and depolarizing phase. This stimulus is applied to a 2D reduced Hodgkin–Huxley model with/without persistent Na⁺ leak.  Resultant trajectories are plotted against a pre-discovered separatrix between quiescence and repetitive firing limit cycle.
* `reduced2DAnalysis/norm_hh_NaL_2d.m`	- Implements a 2D Hodgkin–Huxley model with instantaneous sodium activation, h–n coupling, optional Na+ leak, and interpolated time‑varying stimulation.
* `reduced2DAnalysis/separatrixSearch.m`	- Identifies the separatrix through trial-and-error of a reduced 2D Hodgkin-Huxley model

***

### 3. **Size/**

Analysis of how neuronal diameters can allow for selectivity as shown by modeling Chiu-Ritchie-Rogart-Stagg-Sweeney (CRRSS) as a case study.

#### **Main Files to Run**

* `crrssSeedSearch2.m`             - Script to find starting seeds for the CRRSS model that activates one diameter and not a second diameter input.
* `selectivePDA.m`                 - Main script for finding selective stimulation that activates only a specific neuron diameter while not activating second diameter

#### **Auxillary Files**

* `crrss_diameter.m`               - Implements the CRRSS model given diameter and a polynomial-based stimulus
* `crrss_diameter_details.m`       - Implements the CRRSS model given diameter and a polynomial-based stimulus, saves out detailed current outputs for each compartment.
* `responseEval.m`                 - Computation of performance metric given a specific stimulus between two diameter sizes.
* `systemSim.m`                    - Simulation of two neurons with different diameters.

#### **Strength Duration Analysis**

* `strengthDurationAnalysis/chronaxisCalculator.m`      - Binary search for chronaxie
* `strengthDurationAnalysis/crrss_diameter.m`           - Implements the CRRSS model given diameter and a rectangular pulse stimulus
* `strengthDurationAnalysis/strDurCurves.m`             - Script to plot strength-duration curves for neurons of six different diameters.
* `strengthDurationAnalysis/systemSimAll.m`             - Simulation of all six neurons (15um, 17um, 19um, 21um, 23um, and 25um) given a polynomial stimulus waveform

#### **Orderly Recruitment**

* `orderlyRecruitment/crrssSeedSearch4.m`         - Script to find starting seeds for the CRRSS model that activates only diameters less than a certain size 
* `orderlyRecruitment/selectivePDAAll.m`          - Main script for finding selective stimulation that activates only neurons less than a certain diameter, while not activating neurons greater.

* `orderlyRecruitment/crrss_diameter.m`           - Implements the CRRSS model given diameter and a polynomial-based stimulus
* `orderlyRecruitment/responseEvalAll.m`          - Computation of performance metric given a specific stimulus across all diameter sizes
* `orderlyRecruitment/systemSimAll.m`             - Simulation of all six neurons (15um, 17um, 19um, 21um, 23um, and 25um) given a polynomial stimulus waveform

---

**Last Updated:** February 2026  
