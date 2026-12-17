# Selective Stimulation: Diameter Case Study

## Overview

This folder investigates selective stimulation of neurons with different diameters using the CRRSS neuronal model.  

## Folder Structure

* Orderly Recruitment folder

    * crrss_diameter.m           - Implements the CRRSS model given diameter and a polynomial-based stimulus
    * crrssSeedSearch4.m         - Script to find starting seeds for the CRRSS model that activates only diameters less than a certain size 
    * responseEvalAll.m          - Computation of performance metric given a specific stimulus across all diameter sizes
    * selectivePDAAll.m          - Main script for finding selective stimulation that activates only neurons less than a certain diameter, while not activating neurons greater.
    * systemSimAll.m             - Simulation of all six neurons (15um, 17um, 19um, 21um, 23um, and 25um) given a polynomial stimulus waveform

* strCurAnaylsis
    * chronaxisCalculator.m      - Binary search for chronaxie
    * crrss_diameter.m           - Implements the CRRSS model given diameter and a rectangular pulse stimulus
    * strDurCurves.m             - Script to plot strength-duration curves for neurons of six different diameters.
    * systemSimAll.m             - Simulation of all six neurons (15um, 17um, 19um, 21um, 23um, and 25um) given a polynomial stimulus waveform

* crrss_diameter_details.m       - Implements the CRRSS model given diameter and a polynomial-based stimulus, saves out detailed current outputs for each compartment.
* crrss_diameter.m               - Implements the CRRSS model given diameter and a polynomial-based stimulus
* crrssSeedSearch2.m             - Script to find starting seeds for the CRRSS model that activates one diameter and not a second diameter input.
* responseEval.m                 - Computation of performance metric given a specific stimulus between two diameter sizes.
* selectivePDA.m                 - Main script for finding selective stimulation that activates only a specific neuron diameter while not activating second diameter
* systemSim.m                    - Simulation of two neurons with different diameters.

---

**Last Updated:** February 2026  

