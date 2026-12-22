"""Sanity test on SYNTHETIC fNIRS data with a planted haemodynamic response. Not a result."""
import numpy as np, mne
from fnirs_pipeline import to_haemoglobin, make_epochs, analyse
rng = np.random.default_rng(0)
sfreq, dur = 5.0, 900; n = int(sfreq * dur); t = np.arange(n) / sfreq
pairs = [(f"S{s}_D{d}", np.array([0.0, 0.0, 0.0]) + 0.01 * s, np.array([0.03, 0.0, 0.0]) + 0.01 * s) for s in (1, 2, 3) for d in (1,)]
wl = (760, 850); names = [f"{p[0]} {w}" for p in pairs for w in wl]
info = mne.create_info(names, sfreq, ch_types="fnirs_cw_amplitude")
k = 0
for p in pairs:
    for w in wl:
        loc = np.zeros(12); loc[3:6] = p[1]; loc[6:9] = p[2]; loc[0:3] = (p[1] + p[2]) / 2; loc[9] = w
        info["chs"][k]["loc"] = loc; k += 1
onsets = np.arange(30, dur - 30, 30.0)
cond = np.array(["Tapping/Left", "Control", "Tapping/Right"])[np.arange(len(onsets)) % 3]
# haemodynamic response: gamma-like bump after onset (10 s task)
hrf = np.zeros(n)
for o, c in zip(onsets, cond):
    if c.startswith("Tapping"):
        tt = t - o; hrf += np.where(tt > 0, (tt / 6) ** 3 * np.exp(-(tt - 6) / 2.0 * 1) * np.exp(-3) , 0) * 0
        hrf += np.where(tt > 0, np.sin(np.pi * np.clip(tt / 14, 0, 1)), 0)
dHbO, dHbR = 1.0e-6 * hrf, -0.3e-6 * hrf                         # molar
eps = {760: (586.0, 1548.52), 850: (1058.0, 691.32)}               # cm^-1/M (HbO2, Hb), approx. Prahl values
d_cm, ppf = 3.0, 0.1
data = []
for p in pairs:
    for w in wl:
        e_o, e_r = eps[w]
        dOD = (e_o * dHbO + e_r * dHbR) * d_cm * ppf / 1.0       # approx; only sign and shape matter here
        pulse = 0.002 * np.sin(2 * np.pi * 1.1 * t + rng.uniform(0, 1))
        noise = 0.0005 * rng.standard_normal(n)
        data.append(1.0 * 10 ** (-(dOD + pulse + noise)))
raw = mne.io.RawArray(np.array(data), info)
raw.set_annotations(mne.Annotations(onsets, [10.0] * len(onsets), cond))
raw_h, n_bad, n_ch = to_haemoglobin(raw)
print(f"{n_bad} of {n_ch} channels bad")
ep = make_epochs(raw_h, ["Tapping/Left", "Tapping/Right", "Control"])
for l in analyse([ep], tag="synth_fnirs_"): print(l)
