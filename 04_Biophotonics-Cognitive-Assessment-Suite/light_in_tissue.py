"""
Project 6, part B: How far does near-infrared light go in tissue, and how do two wavelengths give HbO and HbR?

1. Monte Carlo photon random walk in a homogeneous semi-infinite scattering medium (illustrative optical
   properties, NOT measured head values). Question: how does the typical maximum depth of detected photons
   depend on source-detector separation and on absorption?
2. Modified Beer-Lambert law: solve a 2x2 system for change in HbO and HbR from optical-density changes at 760 and 850 nm.

Run:  python light_in_tissue.py
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------- 1. Monte Carlo
def photon_walk(mu_a, mu_s_prime, n=30000, max_steps=4000, seed=0):
    """Isotropic scattering with the reduced scattering coefficient (a standard simplification).
    Units: mm and 1/mm. Returns exit radius (mm), exit weight and maximum depth (mm) of photons that leave the surface."""
    rng = np.random.default_rng(seed)
    mu_t = mu_a + mu_s_prime; albedo = mu_s_prime / mu_t
    pos = np.zeros((n, 3)); d = np.tile([0.0, 0.0, 1.0], (n, 1))
    w = np.ones(n); alive = np.ones(n, bool); zmax = np.zeros(n)
    exit_r = np.full(n, np.nan); exit_w = np.zeros(n)
    for _ in range(max_steps):
        idx = np.where(alive)[0]
        if idx.size == 0: break
        step = -np.log(rng.random(idx.size)) / mu_t
        pos[idx] += d[idx] * step[:, None]
        z = pos[idx, 2]
        left = z < 0                                           # crossed the surface: photon exits
        li = idx[left]
        exit_r[li] = np.hypot(pos[li, 0], pos[li, 1]); exit_w[li] = w[li]; alive[li] = False
        stay = idx[~left]
        zmax[stay] = np.maximum(zmax[stay], pos[stay, 2])
        w[stay] *= albedo                                      # absorption (implicit capture)
        alive[stay[w[stay] < 1e-4]] = False
        cos = 2 * rng.random(stay.size) - 1; phi = 2 * np.pi * rng.random(stay.size); sin = np.sqrt(1 - cos ** 2)
        d[stay] = np.c_[sin * np.cos(phi), sin * np.sin(phi), cos]
    return exit_r, exit_w, zmax

def depth_vs_separation(mu_a, mu_s_prime, seps, half_width=2.5, **kw):
    r, wt, zm = photon_walk(mu_a, mu_s_prime, **kw)
    depth, signal = [], []
    for s in seps:
        m = (r >= s - half_width) & (r < s + half_width) & (wt > 0)
        depth.append(np.average(zm[m], weights=wt[m]) if m.sum() > 20 else np.nan)
        signal.append(wt[m].sum())
    return np.array(depth), np.array(signal)

def run_monte_carlo():
    seps = np.arange(10, 41, 5)
    cases = [("low absorption (mu_a = 0.01 /mm)", 0.01), ("high absorption (mu_a = 0.05 /mm)", 0.05)]
    mu_s_prime = 1.0                                           # /mm, illustrative
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8)); lines = []
    for label, mu_a in cases:
        depth, sig = depth_vs_separation(mu_a, mu_s_prime, seps)
        ax[0].plot(seps, depth, "o-", label=label); ax[1].semilogy(seps, sig / sig[0], "o-", label=label)
        lines.append(f"{label}: mean maximum depth (mm) at separations {list(map(int, seps))} = " + ", ".join(f"{x:.1f}" for x in depth))
        delta = 1 / np.sqrt(3 * mu_a * (mu_a + mu_s_prime))
        lines.append(f"  diffusion-theory penetration depth 1/sqrt(3 mu_a (mu_a + mu_s')) = {delta:.1f} mm")
    ax[0].set_xlabel("Source-detector separation (mm)"); ax[0].set_ylabel("Mean maximum depth of detected photons (mm)"); ax[0].legend(fontsize=7)
    ax[1].set_xlabel("Source-detector separation (mm)"); ax[1].set_ylabel("Detected signal relative to 10 mm"); ax[1].legend(fontsize=7)
    plt.tight_layout(); plt.savefig("light1_depth_vs_separation.png", dpi=200); plt.close()
    return lines

# ---------------------------------------------------------------- 2. Modified Beer-Lambert (two wavelengths)
# Approximate molar extinction coefficients (cm^-1 / (mol/L)) from the Prahl tabulation; verify before citing.
EPS = {760: (586.0, 1548.52), 850: (1058.0, 691.32)}          # (HbO2, Hb)

def solve_hb(d_od, distance_cm=3.0, dpf=6.0):
    """d_od = [dOD_760, dOD_850]. Returns (dHbO, dHbR) in mol/L."""
    A = np.array([[EPS[w][0], EPS[w][1]] for w in (760, 850)]) * distance_cm * dpf
    return np.linalg.solve(A, np.asarray(d_od))

def run_mbll(seed=0):
    rng = np.random.default_rng(seed)
    true = np.array([1.0e-6, -0.3e-6])                         # +1 uM HbO, -0.3 uM HbR (planted)
    A = np.array([[EPS[w][0], EPS[w][1]] for w in (760, 850)]) * 3.0 * 6.0
    dod = A @ true
    rows = []
    for noise in (0, 1e-4, 5e-4, 2e-3):
        est = np.array([solve_hb(dod + noise * rng.standard_normal(2)) for _ in range(500)])
        rows.append(f"OD noise SD {noise:g}: estimated dHbO {est[:,0].mean()*1e6:+.2f} +/- {est[:,0].std()*1e6:.2f} uM, "
                    f"dHbR {est[:,1].mean()*1e6:+.2f} +/- {est[:,1].std()*1e6:.2f} uM (planted +1.00 and -0.30)")
    rows.append(f"Condition number of the 2x2 extinction matrix (760/850 nm): {np.linalg.cond(A):.1f}")
    return rows

if __name__ == "__main__":
    lines = ["MONTE CARLO (illustrative optical properties; mu_s' = 1.0 /mm)"] + run_monte_carlo() + ["", "MODIFIED BEER-LAMBERT"] + run_mbll()
    open("light_results_summary.txt", "w").write("\n".join(lines)); print("\n".join(lines))
