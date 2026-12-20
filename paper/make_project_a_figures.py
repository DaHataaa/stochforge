"""Generate deterministic figures for the Project A article from JSON artefacts."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "paper" / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def visibility_figure():
    data = json.loads((ROOT / "results" / "project_a" / "visibility_scan.json").read_text(encoding="utf-8"))
    recs = [r for r in data["records"] if "error" not in r]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), constrained_layout=True)

    # Panel (a): kappa by block-size profile.
    profiles = []
    for r in recs:
        key = tuple(r["sizes"])
        if key not in profiles:
            profiles.append(key)
    xs, ys, colors = [], [], []
    for pi, prof in enumerate(profiles):
        group = [r for r in recs if tuple(r["sizes"]) == prof]
        offset = np.linspace(-0.22, 0.22, len(group))
        for j, r in enumerate(group):
            xs.append(pi + offset[j])
            ys.append(r["kappa"] if r["kappa"] is not None else np.nan)
            colors.append("#1f77b4" if len(prof) == 2 else "#d62728")
    ax = axes[0]
    ax.axhline(0.75, color="0.45", lw=1, ls="--", label=r"canonical lower bound $3/4$")
    ax.scatter(xs, ys, c=colors, s=36, alpha=0.9, edgecolor="white", linewidth=0.4, zorder=3)
    ax.set_xticks(range(len(profiles)))
    ax.set_xticklabels([str(list(p)) for p in profiles], rotation=45, ha="right", fontsize=8)
    ax.set_ylabel(r"visibility $\kappa=R_{\mathrm{obs}}/\sigma_{\mathrm{hidden}}$")
    ax.set_title("(a) Visibility scan: 36 rank-one models")
    ax.set_ylim(-0.04, 1.04)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="lower right", fontsize=8, frameon=True)
    # custom legend for block count
    ax.scatter([], [], c="#1f77b4", s=30, label="2 blocks")
    ax.scatter([], [], c="#d62728", s=30, label=r"$\geq 3$ blocks")
    ax.legend(loc="center right", fontsize=8, frameon=True)

    # Panel (b): timing fraction vs R_obs for multi-block models.
    multi = [r for r in recs if r["n_blocks"] >= 3 and r.get("timing_fraction") is not None]
    ax = axes[1]
    ax.scatter(
        [r["R_obs"] for r in multi],
        [r["timing_fraction"] for r in multi],
        c="#2ca02c",
        s=40,
        alpha=0.9,
        edgecolor="white",
        linewidth=0.4,
    )
    ax.set_xscale("log")
    ax.set_xlabel(r"$R_{\mathrm{obs}}$ (log scale)")
    ax.set_ylabel(r"timing fraction $R_{\mathrm{time}}/R_{\mathrm{obs}}$")
    ax.set_title(r"(b) Timing contribution for $\geq 3$ blocks")
    ax.set_ylim(-0.02, 1.02)
    ax.grid(alpha=0.25)
    fig.savefig(FIG / "project_a_visibility_scan.png", dpi=220)
    plt.close(fig)


def hidden_spectrum_figure():
    data = json.loads(
        (ROOT / "results" / "project_a" / "hidden_dissipation_scan.json").read_text(encoding="utf-8")
    )
    recs = data["records"]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), constrained_layout=True)

    # Panel (a): A11 families, hidden sigma vs alpha for k=2..5.
    ax = axes[0]
    colors = {2: "#1f77b4", 3: "#ff7f0e", 4: "#2ca02c", 5: "#d62728"}
    for k in (2, 3, 4, 5):
        sub = sorted(
            [r for r in recs if r["k"] == k and r["kind"] == "non_reversible"],
            key=lambda r: r["alpha"],
        )
        ax.plot(
            [r["alpha"] for r in sub],
            [r["sigma_hidden"] for r in sub],
            marker="o",
            ms=3.5,
            lw=1.4,
            color=colors[k],
            label=f"k={k}",
        )
    ax.set_xscale("log")
    ax.set_xlabel(r"internal rate $\alpha$ (log scale)")
    ax.set_ylabel(r"$\sigma_{\mathrm{hidden}}$ at fixed observed law")
    ax.set_title(r"(a) Theorem A11: same reversible observed law, $R_{\mathrm{obs}}=0$")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, frameon=True)

    # Panel (b): A14 full spectrum.
    spec = sorted(data["full_spectrum_records"], key=lambda r: r["alpha"])
    alphas = np.array([r["alpha"] for r in spec])
    sig = np.array([r["sigma_hidden"] for r in spec])
    kap = np.array([r["kappa"] for r in spec])
    R0 = data["full_spectrum_summary"]["R_obs_theory"]
    astar = data["full_spectrum_summary"]["alpha_star"]
    ax = axes[1]
    ax.plot(alphas, sig, "o-", color="#1f77b4", ms=4, lw=1.5, label=r"$\sigma_{\mathrm{hidden}}$")
    ax.axhline(R0, color="0.35", ls="--", lw=1.1, label=r"$R_{\mathrm{obs}}=\log 2$")
    ax.axvline(astar, color="#d62728", ls=":", lw=1.1, label=r"$\alpha_*=\beta v_2/v_1$")
    ax.set_xscale("log")
    ax.set_xlabel(r"$\alpha$ (log scale)")
    ax.set_ylabel(r"$\sigma_{\mathrm{hidden}}$")
    ax.set_title(r"(b) Theorem A14: fixed irreversible law, $R_{\mathrm{obs}}=\log 2$")
    ax.grid(alpha=0.25)
    ax2 = ax.twinx()
    ax2.plot(
        alphas, kap, "s--", color="#9467bd", ms=3.5, lw=1.2, alpha=0.85, label=r"$\kappa$"
    )
    ax2.set_ylabel(r"$\kappa=R_{\mathrm{obs}}/\sigma_{\mathrm{hidden}}$", color="#9467bd")
    ax2.set_ylim(-0.02, 1.05)
    ax2.tick_params(axis="y", colors="#9467bd")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7.5, frameon=True)
    fig.savefig(FIG / "project_a_full_spectrum.png", dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    visibility_figure()
    hidden_spectrum_figure()
    print("wrote figures to", FIG)
