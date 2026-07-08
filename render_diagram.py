#!/usr/bin/env python3
"""Renders a schematic diagram: a mass distribution, the region where
the Ricci scalar is nonzero (strictly inside the mass), and the vacuum
region outside it where the curvature-coupling term in both field
equations vanishes.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

fig, ax = plt.subplots(figsize=(7, 7))

theta = np.linspace(0, 2 * np.pi, 200)
mass_r = 1.0

# Vacuum region (R = 0)
for r in [2.2, 3.0, 3.8]:
    ax.plot(r * np.cos(theta), r * np.sin(theta), color="0.75", lw=1, linestyle="--")

# The mass (R != 0 only here)
ax.fill(mass_r * np.cos(theta), mass_r * np.sin(theta), color="#c0392b", alpha=0.85, zorder=3)
ax.plot(mass_r * np.cos(theta), mass_r * np.sin(theta), color="#7b241c", lw=2, zorder=3)

ax.text(0, 0, "mass\n(R > 0)", ha="center", va="center", color="white",
         fontsize=12, fontweight="bold", zorder=4)

ax.annotate(
    "vacuum: R = 0 exactly\n(any test point out here\nsees zero curvature coupling)",
    xy=(2.6 * np.cos(np.pi / 4), 2.6 * np.sin(np.pi / 4)),
    xytext=(1.6, 3.3),
    fontsize=11,
    ha="left",
    arrowprops=dict(arrowstyle="->", color="0.3"),
)

ax.set_xlim(-4, 4)
ax.set_ylim(-4, 4)
ax.set_aspect("equal")
ax.axis("off")
ax.set_title(
    "Curvature coupling is confined to the mass\n"
    "(schematic cross-section; see ricci_scalar_vs_radius.png for the simulated result)",
    fontsize=11,
)

fig.tight_layout()
fig.savefig("corrected_model_diagram.png", dpi=160)
print("wrote corrected_model_diagram.png")
