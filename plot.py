"""Illustrate Theorems A and B without interpolating the two limits."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import erfcx

navy, teal, rust, gray = "#162f4c", "#056457", "#ad4418", "#465f71"
fig = plt.figure(figsize=(10, 5.4))


def label(x, y, s, size=11, color=navy, weight="normal"):
    fig.text(x, y, s, fontsize=size, color=color, fontweight=weight, va="top")


label(
    0.06, 0.956, "Can a higher cutoff reverse magnitude clustering?", 18, navy, "bold"
)
label(
    0.06,
    0.878,
    "Top fifth of each retained catalog   /   n = q = 1/2,   μ = 1,   s = 8",
    11,
    gray,
)
ax = fig.add_axes([0.092, 0.23, 0.455, 0.53])
d = np.linspace(0, np.log(10), 601)
r = np.exp(-d)
neg = (1 - np.sqrt(np.pi * r) * erfcx(np.sqrt(r))) / 5
lo, hi = [1.28 * r * S - neg for S in (1 / 12, 2 * np.log(2) - 1.25)]
ax.axhline(0, c=navy, lw=0.9)
ax.fill_between(d, lo, hi, color="#9ad7cc", alpha=0.7)
for x in (lo, hi):
    ax.plot(d, x, c=teal, lw=1.3)
for j, c in [(0, teal), (-1, rust)]:
    ax.plot([d[j]] * 2, [lo[j], hi[j]], lw=4, color=c, solid_capstyle="round")
ax.set_xticks(np.log([1, 2, 4, 10]), ["100%", "50%", "25%", "10%"])
ax.set_xlabel("Fraction retained   /   increasing cutoff →", labelpad=8, color=gray)
ax.set_ylabel("Limit of rescaled covariance", color=navy)
ax.set_yticks([-0.1, -0.05, 0, 0.05, 0.1])
ax.tick_params(colors=gray)
ax.spines[:].set_visible(False)
ax.grid(axis="y", alpha=0.23)
ax.set_ylim(-0.122, 0.137)
label(0.60, 0.762, "A    Fix the cutoff", 13, navy, "bold")
label(0.60, 0.693, "The band bounds the limit in (3)\nas ε tends to zero.", 11, gray)
label(0.60, 0.575, "All events:   positive", 11, teal, "bold")
label(0.60, 0.513, "Top 10%:    negative", 11, rust, "bold")
label(0.60, 0.40, "B    Fix the model", 13, navy, "bold")
label(
    0.60,
    0.334,
    "Now raise the cutoff far enough.\nThe covariance becomes positive\nagain by (4).",
    11,
    gray,
)
label(
    0.06,
    0.073,
    "The limits use different scales. The band does not predict the final crossing for a fixed model.",
    10,
    gray,
)
fig.savefig("thresholds.png", dpi=190)
