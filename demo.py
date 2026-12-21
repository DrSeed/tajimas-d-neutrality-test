"""Simulate neutral and non-neutral histories, compute Tajima's D, and ask how
well it tells them apart. Writes figures/demo.png and results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from tajima import (coalescent_haplotypes, tajimas_d, theta_pi,
                    theta_watterson, site_frequency_spectrum, _segregating)

SEED = 17
N_SAMPLES = 20
THETA = 10.0
N_SIM = 1500
SCENARIOS = ["neutral", "expansion", "bottleneck", "sweep", "structure"]


def simulate(rng, model, n_sim):
    rows = []
    for _ in range(n_sim):
        hap = coalescent_haplotypes(rng, N_SAMPLES, THETA, model)
        rows.append(dict(model=model, D=tajimas_d(hap), S=_segregating(hap),
                         pi=theta_pi(hap), theta_w=theta_watterson(hap)))
    return rows


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    rows = []
    for model in SCENARIOS:
        rows += simulate(rng, model, N_SIM)
    df = pd.DataFrame(rows)
    usable = df.dropna(subset=["D"])

    null = usable.loc[usable.model == "neutral", "D"].to_numpy()
    lo, hi = np.quantile(null, [0.025, 0.975])

    summary = (usable.groupby("model", as_index=False)
                 .agg(mean_D=("D", "mean"), sd_D=("D", "std"),
                      mean_S=("S", "mean"), mean_pi=("pi", "mean"),
                      mean_theta_w=("theta_w", "mean"))
                 .set_index("model"))
    summary["pct_rejected"] = usable.groupby("model").D.apply(
        lambda v: float(((v < lo) | (v > hi)).mean() * 100))
    summary["pct_untestable"] = (df.groupby("model").D.apply(
        lambda v: float(v.isna().mean() * 100)))
    summary = summary.reindex(SCENARIOS).reset_index()
    summary.to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    ax = axes[0]
    ax.hist(null, bins=40, color="#4C72B0", alpha=0.8)
    ax.axvline(lo, color="k", ls="--", lw=1)
    ax.axvline(hi, color="k", ls="--", lw=1)
    ax.text(lo, ax.get_ylim()[1] * 0.95, f" 2.5% = {lo:.2f}", fontsize=8, ha="right")
    ax.text(hi, ax.get_ylim()[1] * 0.95, f"97.5% = {hi:.2f} ", fontsize=8, ha="left")
    ax.set_xlabel("Tajima's D under neutrality")
    ax.set_ylabel("Simulations")
    ax.set_title(f"The null distribution ({N_SIM} neutral runs)")
    ax.grid(alpha=0.3, axis="y")

    ax = axes[1]
    data = [usable.loc[usable.model == m, "D"].to_numpy() for m in SCENARIOS]
    parts = ax.violinplot(data, showmedians=True, widths=0.8)
    for pc in parts["bodies"]:
        pc.set_alpha(0.65)
    ax.axhspan(lo, hi, color="grey", alpha=0.18)
    ax.set_xticks(range(1, len(SCENARIOS) + 1),
                  [m.replace("structure", "structure /\nbalancing") for m in SCENARIOS],
                  fontsize=8)
    ax.set_ylabel("Tajima's D")
    ax.set_title("Grey band = neutral 95% interval")
    ax.grid(alpha=0.3, axis="y")

    ax = axes[2]
    for model, style in (("neutral", "o-"), ("sweep", "s-"), ("structure", "^-")):
        spectra = []
        for _ in range(300):
            sfs = site_frequency_spectrum(
                coalescent_haplotypes(rng, N_SAMPLES, THETA, model))
            if sfs.sum():
                spectra.append(sfs / sfs.sum())
        mean_sfs = np.mean(spectra, axis=0)
        ax.plot(np.arange(1, N_SAMPLES), mean_sfs, style, ms=4, label=model)
    ax.set_xlabel("Derived allele count in the sample")
    ax.set_ylabel("Share of segregating sites")
    ax.set_title("Why D moves: the frequency spectrum")
    ax.legend()
    ax.grid(alpha=0.3)

    fig.suptitle("Tajima's D detects that something happened, not what",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(f"\nneutral 95% interval: [{lo:.3f}, {hi:.3f}]")
    swp = usable.loc[usable.model == "sweep", "D"]
    bot = usable.loc[usable.model == "bottleneck", "D"]
    overlap = float(((bot >= swp.quantile(0.025)) & (bot <= swp.quantile(0.975))).mean())
    print(f"bottleneck runs falling inside the sweep's own 95% range: {overlap*100:.1f}%")


if __name__ == "__main__":
    main()
