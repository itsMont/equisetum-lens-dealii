#!/usr/bin/env python3
"""Turn the CSV output of step 1 into the figures used in the README
(docs/figures/*.png).

Run from the repository root after the simulations:

    python3 scripts/make_figures.py

Requires numpy, pandas and matplotlib.
"""
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "docs", "figures")

# ---------------------------------------------------------------------------
# Style: validated categorical order, single-hue sequential ramp, text in
# text inks, recessive grid. One y-axis per panel.
# ---------------------------------------------------------------------------
C = ["#257de0", "#f47230", "#00b894", "#f2a600"]  # blue, orange, aqua, yellow
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
SEQ = ["#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd", "#1b64be",
       "#1757ac", "#0f4a96", "#0e3d7e"]

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 150, "savefig.bbox": "tight",
    "font.size": 9.5, "axes.titlesize": 10, "axes.labelsize": 9.5,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.6, "lines.markersize": 5,
    "legend.frameon": False, "legend.fontsize": 8.5,
})


def ramp(n):
    """n ordinal steps of the sequential ramp, light -> dark."""
    idx = np.linspace(0, len(SEQ) - 1, n).round().astype(int)
    return [SEQ[i] for i in idx]


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name))
    plt.close(fig)
    print("  wrote docs/figures/" + name)


def slope_guide(ax, x0, y0, slope, xspan=4.0, label=None, below=True):
    """Dashed reference line y ~ x^slope starting at (x0, y0)."""
    x = np.array([x0, x0 * xspan])
    y = y0 * (x / x0) ** slope
    ax.plot(x, y, ls="--", color=INK2, lw=1)
    if label:
        ax.text(x[1], y[1] * (0.7 if below else 1.3), label, color=INK2, fontsize=8, ha="right")


def read_convergence_table(path):
    rows = []
    for line in open(path):
        tok = line.split()
        if not tok or not re.match(r"^\d+$", tok[0]):
            continue
        rows.append(tok)
    return rows


# ===========================================================================
# STEP 1
# ===========================================================================
def step1():
    d = os.path.join(RES, "step-01")
    # -- profiles vs exact -----------------------------------------------
    p = pd.read_csv(os.path.join(d, "profiles-1d.csv"))
    times = sorted(p.time.unique())
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    early = [T for T in times if p[np.isclose(p.time, T)].Phi.iloc[0] > 1.36]
    levels = dict(zip(early, np.linspace(1.37, 1.25, len(early))))
    for col, T in zip(ramp(len(times)), times):
        s = p[np.isclose(p.time, T)]
        ax.plot(s.Z, s.Phi, color=col)
        ax.plot(s.Z[::8], s.Phi_exact[::8], "o", ms=3, mfc="none", mec=INK, mew=0.7)
        if T in levels:  # early times: label just left of where the curve crosses a staggered level
            lev = levels[T]
            z_lab = np.interp(lev, s.Phi.values[::-1], s.Z.values[::-1])
            ax.text(z_lab - 0.012, lev, f"T = {T:g}", color=INK2, fontsize=7.5, ha="right", va="center",
                    bbox=dict(fc="white", ec="none", pad=0.5))
        else:
            ax.text(0.02, s.Phi.iloc[0] + 0.004, f"T = {T:g}", color=INK2, fontsize=7.5, va="bottom")
    ax.plot([], [], color=SEQ[5], label="deal.II, Q1, Crank-Nicolson")
    ax.plot([], [], "o", ms=3, mfc="none", mec=INK, label="exact Fourier series")
    ax.set_xlabel("Z = z / H   (0: inner layer, 1: exposed surface)")
    ax.set_ylabel(r"$\Phi = \phi/\phi_0$")
    ax.set_title("Step 1: linear swelling profiles after a humidity jump")
    ax.legend(loc="lower left")
    save(fig, "step01-profiles.png")

    # -- spatial convergence -----------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1))
    for k, q in enumerate([1, 2]):
        rows = read_convergence_table(os.path.join(d, f"convergence-space-Q{q}.txt"))
        h = np.array([float(r[1]) for r in rows])
        L2 = np.array([float(r[3]) for r in rows])
        H1 = np.array([float(r[5]) for r in rows])
        axs[0].loglog(h, L2, "o-", color=C[k], label=f"Q{q}")
        axs[1].loglog(h, H1, "o-", color=C[k], label=f"Q{q}")
    for ax, name in zip(axs, ["L2 error", "H1-seminorm error"]):
        ax.set_xlabel("mesh size h")
        ax.set_title(name)
        ax.legend(loc="lower right")
        ax.invert_xaxis()
    slope_guide(axs[0], 0.25, 3e-3, 2, xspan=1 / 16, label="slope 2")
    slope_guide(axs[0], 0.25, 6e-5, 3, xspan=1 / 16, label="slope 3")
    slope_guide(axs[1], 0.25, 3e-2, 1, xspan=1 / 16, label="slope 1")
    slope_guide(axs[1], 0.25, 1.5e-3, 2, xspan=1 / 16, label="slope 2")
    fig.suptitle("Step 1: spatial convergence at T = 0.5", y=1.02, color=INK)
    save(fig, "step01-convergence-space.png")

    # -- temporal convergence ----------------------------------------------
    t = pd.read_csv(os.path.join(d, "convergence-time.csv"))
    names = ["implicit Euler", "Crank-Nicolson", "Crank-Nicolson + Rannacher start"]
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    for s in range(3):
        u = t[t.scheme_id == s]
        ax.loglog(u.dt, u.L2, "o-", color=C[s], label=names[s])
    slope_guide(ax, 0.1, 3e-2, 1, xspan=1 / 32, label="slope 1", below=False)
    slope_guide(ax, 0.1, 1.2e-3, 2, xspan=1 / 32, label="slope 2")
    ax.invert_xaxis()
    ax.set_xlabel(r"time step $\Delta T$")
    ax.set_ylabel("L2 error at T = 0.5")
    ax.set_title("Step 1: temporal convergence (Q2, 1025 cells)")
    ax.legend(loc="lower left")
    save(fig, "step01-convergence-time.png")


if __name__ == "__main__":
    print("== step 1")
    step1()
