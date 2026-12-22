# Biophotonics & Cognitive Assessment Suite (fNIRS + Stroop App)

Optical neuroimaging and behavioural-testing tools in Python (MNE-Python, NumPy) and JavaScript.

## Repository structure
| File | Content |
|---|---|
| `fnirs_pipeline.py` | fNIRS processing of the MNE finger-tapping dataset |
| `light_in_tissue.py` | Monte Carlo photon transport and a two-wavelength Beer-Lambert solver |
| `stroop_test.html` | Browser-based Stroop reaction-time task |
| `analyze_stroop.py` | Statistics and plot for Stroop CSV files |
| `test_synthetic_fnirs.py`, `test_stroop_logic.js` | Tests on synthetic fNIRS data and on the Stroop trial logic (sanity checks, not results) |

## 1. fNIRS finger-tapping pipeline (`fnirs_pipeline.py`)
**Background.** Near-infrared light at two wavelengths (760 and 850 nm) is absorbed differently by oxy- and deoxy-haemoglobin. The modified Beer-Lambert law converts optical-density changes into concentration changes of HbO and HbR. Neural activation usually raises HbO and lowers HbR.

**Data.** MNE `fnirs_motor` dataset (finger tapping left/right and control), participants 1-5.

**Methods.** Raw intensity to optical density; channels with scalp coupling index below 0.5 marked bad; modified Beer-Lambert law (partial pathlength factor 0.1); band-pass 0.05-0.7 Hz; epochs from -5 to 15 s with baseline correction; response amplitude = mean change 5-10 s after onset over good channels; tapping versus control compared per participant with a Welch t-test.

**Outputs.** `fnirs_results_summary.txt` and `fnirs1_hemodynamic_response.png`.

```
python fnirs_pipeline.py --participants 1 2 3 4 5
```

## 2. Light transport in tissue (`light_in_tissue.py`)
A Monte Carlo photon random walk in a homogeneous scattering medium (isotropic scattering with the reduced scattering coefficient, implicit absorption), and a 2x2 modified Beer-Lambert solver for 760 and 850 nm using approximate haemoglobin extinction coefficients. Optical properties are illustrative teaching values, not measured head properties (reduced scattering 1.0 /mm; absorption 0.01 or 0.05 /mm), and the medium has no layers.

**Results** (`light_results_summary.txt`, `light1_depth_vs_separation.png`):
- Low absorption (0.01 /mm): mean maximum depth of detected photons rose from 5.7 mm at 10 mm source-detector separation to 17.5 mm at 40 mm (separations 10, 15, 20, 25, 30, 35, 40 mm: 5.7, 8.1, 9.7, 11.7, 14.1, 15.5, 17.5 mm).
- High absorption (0.05 /mm): 3.9, 5.5, 6.8 and 8.9 mm at 10-25 mm; too few photons were detected at 30 mm and beyond.
- Diffusion-theory penetration depth: 5.7 mm (low absorption) and 2.5 mm (high absorption).
- Solving for planted concentration changes (+1 uM HbO, -0.3 uM HbR) recovered them exactly without noise; with optical-density noise SD 0.002 the estimates varied by 0.16 uM (HbO) and 0.11 uM (HbR). Condition number of the 2x2 extinction matrix: 3.2.

```
python light_in_tissue.py
```

## 3. Stroop reaction-time task (`stroop_test.html`, `analyze_stroop.py`)
A single-file web page: colour words printed in coloured ink; the participant responds to the ink colour with the keys R, G, B, Y or on-screen buttons. 8 practice trials with feedback, then 48 test trials (24 congruent, 24 incongruent, randomised); reaction time from `performance.now()`; 3 s response limit. Nothing is sent over the network; the participant or researcher downloads a CSV (participant, trial, condition, word, ink, response, correct, rt_ms). Open the file in a browser to use it.

`analyze_stroop.py` reads a folder of CSV files and reports per-participant mean reaction time per condition, the Stroop effect, a paired t-test with a paired Cohen's d, accuracy, and a plot.

```
python analyze_stroop.py folder_with_csv_files
node test_stroop_logic.js        # optional, requires Node.js
```
The task is a research demonstration, not a diagnostic test. Data from other people should only be collected with their voluntary consent and the permission of the responsible department, using participant codes instead of names.

## Setup
```
pip install -r requirements.txt
```

## Limitations
fNIRS responses vary strongly between participants and can be contaminated by systemic scalp blood flow; the photon model is homogeneous and unlayered and uses illustrative parameters; the extinction coefficients are approximate; the Stroop task depends on colour vision, device and browser timing, and uses simple response timing without latency correction.

## References
- Scholkmann F, et al. (2014). A review on continuous wave functional near-infrared spectroscopy and imaging instrumentation and methodology. NeuroImage 85:6-27.
- Jacques SL (2013). Optical properties of biological tissues: a review. Phys Med Biol 58:R37-R61.
- Prahl S. Tabulated molar extinction coefficients for haemoglobin (omlc.org).
- Pollonini L, et al. (2014). Auditory cortex activation to natural speech and simulated cochlear implant speech measured with fNIRS. Hear Res 309:84-93.
- Gramfort A, et al. (2013). MEG and EEG data analysis with MNE-Python. Front Neurosci 7:267.
- Stroop JR (1935). Studies of interference in serial verbal reactions. J Exp Psychol 18:643-662.
