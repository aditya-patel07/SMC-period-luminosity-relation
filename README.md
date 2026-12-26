# SMC-period-luminosity-relation
SMC Classical (DCEP-F) Cepheid Period-Luminosity Analysis using Gaia DR3, Astropy, Matplotlib, SciPy, NumPy

<img src="period_luminosity_relation.png" alt="5-Panel SMC Cepheid Analysis" width="800">

## Methodology
Used a 1.5º cone search around the Small Magellanic Cloud centre to find Cepheid Variable stars. Plotted histograms of fractional errors for Parallax, Period, and Apparent Magnitude to aid in cutting stars beyond suitable limits. Filtered data to only contain DCEP & Fundamental Cepheids. 

## Results
Plotted Mean Apparent Magnitude against log10(Period) for the remaining stars, which tallied to 1635 entries from an initial 15000 in the Gaia DR3 Survey. A linear curve fit was applied to give a slope of -2.974 +/- 0.027 mag and a y-intercept of 17.888 +/- 0.012.

## Files
 The script SMC_Period_Luminosity accesses Gaia DR3 data to generate a .ecsv which is read for analysis, although the .ecsv data is uploaded here for ease of convenience. The 5-panel .png displays the following: a 1.5º cone search about the SMC presented as a scatter diagram, histograms of fractional period, magnitude and parallax errors for filtering purposes, and a final fitted period-luminosity scatter diagram with equations.

 ## Setup and Usage
1. Install the required Python libraries:

```bash
pip install numpy scipy matplotlib astropy astroquery
```
2. Clone or download this repository, then run the script:
 
```bash
python SMC_Period_Luminosity.py
```
