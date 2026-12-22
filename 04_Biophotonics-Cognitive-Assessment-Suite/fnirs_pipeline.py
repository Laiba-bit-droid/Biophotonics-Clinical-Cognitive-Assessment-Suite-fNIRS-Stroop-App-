"""
Project 6, part A: Finger-tapping fNIRS (MNE "fnirs_motor" dataset)

Physics: near-infrared light at two wavelengths is absorbed differently by oxy- and deoxy-haemoglobin.
The modified Beer-Lambert law converts optical-density changes at both wavelengths into concentration
changes of HbO and HbR. Brain activation typically gives HbO up and HbR down.

  H1: during tapping, HbO rises and HbR falls relative to the pre-task baseline (5-10 s after onset).
  H2: this response is larger in tapping than in control (rest) epochs.

Run:  python fnirs_pipeline.py --participants 1 2 3 4 5     (downloads the dataset on first run; internet needed)
"""
import argparse, os
from itertools import compress
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import mne
from mne.preprocessing.nirs import optical_density, scalp_coupling_index, beer_lambert_law

mne.set_log_level("ERROR")
WIN = (5.0, 10.0)        # seconds after onset used for the response amplitude
TMIN, TMAX = -5.0, 15.0


# ---------------------------------------------------------------- loading (needs internet)
def load_participant(p):
    from mne.datasets import fnirs_motor
    folder = os.path.join(fnirs_motor.data_path(), f"Participant-{p}")
    raw = mne.io.read_raw_nirx(folder).load_data()
    raw.annotations.rename({"1.0": "Control", "2.0": "Tapping/Left", "3.0": "Tapping/Right"})
    raw.annotations.delete(raw.annotations.description == "15.0")
    return raw


# ---------------------------------------------------------------- processing (also used by the synthetic test)
def to_haemoglobin(raw_intensity, ppf=0.1, sci_threshold=0.5):
    raw_od = optical_density(raw_intensity)
    sci = scalp_coupling_index(raw_od)
    raw_od.info["bads"] = list(compress(raw_od.ch_names, sci < sci_threshold))
    n_bad = len(raw_od.info["bads"])
    raw_h = beer_lambert_law(raw_od, ppf=ppf)
    raw_h.filter(0.05, 0.7, h_trans_bandwidth=0.2, l_trans_bandwidth=0.02)
    return raw_h, n_bad, len(raw_od.ch_names)

def make_epochs(raw_h, conditions):
    events, event_id = mne.events_from_annotations(raw_h)
    event_id = {k: v for k, v in event_id.items() if k in conditions}
    return mne.Epochs(raw_h, events, event_id, tmin=TMIN, tmax=TMAX, baseline=(None, 0), preload=True,
                      picks="fnirs", reject_by_annotation=True)

def response_amplitudes(epochs, chromophore, cond_prefix):
    """Mean change (uM) in WIN across good channels of that chromophore, one number per epoch."""
    sel = epochs[[k for k in epochs.event_id if k.startswith(cond_prefix)]].copy().pick(chromophore)
    data = sel.get_data() * 1e6                              # molar -> micromolar
    t = sel.times
    w = (t >= WIN[0]) & (t <= WIN[1])
    return data[:, :, w].mean(axis=(1, 2))

def analyse(epochs_list, tag="fnirs"):
    """epochs_list: list of Epochs (one per participant) with conditions Tapping/* and Control."""
    out, curves = [], {c: {"hbo": [], "hbr": []} for c in ("Tapping", "Control")}
    t = None
    for k, ep in enumerate(epochs_list, 1):
        res = {}
        for cond in ("Tapping", "Control"):
            for chrom in ("hbo", "hbr"):
                res[(cond, chrom)] = response_amplitudes(ep, chrom, cond)
                sel = ep[[n for n in ep.event_id if n.startswith(cond)]].copy().pick(chrom)
                curves[cond][chrom].append(sel.average().data.mean(0) * 1e6); t = sel.times
        line = f"Participant {k}: "
        for chrom in ("hbo", "hbr"):
            a, b = res[("Tapping", chrom)], res[("Control", chrom)]
            tt, p = stats.ttest_ind(a, b, equal_var=False)
            line += f"{chrom.upper()} tapping {a.mean():+.3f} uM vs control {b.mean():+.3f} uM (Welch p={p:.3g}); "
        out.append(line)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), sharey=False)
    for a, chrom, title in zip(ax, ("hbo", "hbr"), ("HbO", "HbR")):
        for cond, col in (("Tapping", "C3"), ("Control", "C0")):
            arr = np.array(curves[cond][chrom]); m = arr.mean(0)
            a.plot(t, m, c=col, label=cond)
            if len(arr) > 1: a.fill_between(t, m - arr.std(0) / np.sqrt(len(arr)), m + arr.std(0) / np.sqrt(len(arr)), color=col, alpha=0.2)
        a.axvline(0, c="k", lw=0.5); a.axvspan(*WIN, color="gold", alpha=0.15)
        a.set_title(f"{title} (mean over channels and participants)", fontsize=9); a.set_xlabel("Time from onset (s)"); a.set_ylabel("Concentration change (uM)")
    ax[0].legend(); plt.tight_layout(); plt.savefig(f"{tag}1_hemodynamic_response.png", dpi=200); plt.close()
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--participants", type=int, nargs="+", default=[1, 2, 3, 4, 5])
    eps = []
    for p in ap.parse_args().participants:
        raw_h, n_bad, n_ch = to_haemoglobin(load_participant(p))
        print(f"Participant {p}: {n_bad} of {n_ch} optical channels marked bad (scalp coupling index < 0.5)")
        eps.append(make_epochs(raw_h, ["Tapping/Left", "Tapping/Right", "Control"]))
    lines = analyse(eps)
    open("fnirs_results_summary.txt", "w").write("\n".join(lines)); print("\n".join(lines))
