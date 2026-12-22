"""Analyse Stroop CSV files downloaded from stroop_test.html (one file per participant).
Run:  python analyze_stroop.py data_folder"""
import glob, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

def analyse(folder, tag="stroop"):
    df = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(folder, "*.csv")))], ignore_index=True)
    ok = df[df.correct == 1]
    rt = ok.groupby(["participant", "condition"]).rt_ms.mean().unstack()
    acc = df.groupby(["participant", "condition"]).correct.mean().unstack()
    rt["stroop_effect_ms"] = rt["incongruent"] - rt["congruent"]
    t, p = stats.ttest_rel(rt["incongruent"], rt["congruent"])
    d = rt["stroop_effect_ms"].mean() / rt["stroop_effect_ms"].std(ddof=1)
    lines = [f"{len(rt)} participants, {len(df)} trials",
             f"Mean RT congruent {rt['congruent'].mean():.0f} ms, incongruent {rt['incongruent'].mean():.0f} ms; "
             f"Stroop effect {rt['stroop_effect_ms'].mean():.0f} ms (SD {rt['stroop_effect_ms'].std(ddof=1):.0f})",
             f"Paired t({len(rt)-1}) = {t:.2f}, p = {p:.4g}, Cohen's d (paired) = {d:.2f}",
             f"Accuracy congruent {acc['congruent'].mean():.2f}, incongruent {acc['incongruent'].mean():.2f}"]
    fig, a = plt.subplots(figsize=(4, 3.5))
    for _, r in rt.iterrows(): a.plot([0, 1], [r["congruent"], r["incongruent"]], "o-", c="0.6", lw=0.8)
    a.plot([0, 1], [rt["congruent"].mean(), rt["incongruent"].mean()], "o-", c="C3", lw=2)
    a.set_xticks([0, 1]); a.set_xticklabels(["congruent", "incongruent"]); a.set_ylabel("Mean RT (ms)")
    plt.tight_layout(); plt.savefig(f"{tag}1_rt_by_condition.png", dpi=200); plt.close()
    return lines

if __name__ == "__main__":
    out = analyse(sys.argv[1]); open("stroop_results_summary.txt", "w").write("\n".join(out)); print("\n".join(out))
