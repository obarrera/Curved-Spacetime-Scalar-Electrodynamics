#!/usr/bin/env python3
"""One-off script to render the corrected equations as PNGs for the
README, using matplotlib's built-in mathtext (no LaTeX install
required). Not part of the simulation; run once when the README's
equations change.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def render(tex: str, filename: str, fontsize: int = 20, figsize=(8, 1.4)) -> None:
    fig = plt.figure(figsize=figsize)
    fig.text(0.02, 0.5, f"${tex}$", fontsize=fontsize, va="center", ha="left")
    fig.savefig(filename, dpi=200, bbox_inches="tight", pad_inches=0.15, transparent=False)
    plt.close(fig)
    print(f"wrote {filename}")


if __name__ == "__main__":
    render(
        r"S = \int d^4x\,\sqrt{-g}\,\left(\frac{1}{2\kappa}(R-2\Lambda) "
        r"- \frac{1}{4\mu_0}F_{\mu\nu}F^{\mu\nu} "
        r"+ (D_\mu\phi)^*(D^\mu\phi) - \frac{m^2c^2}{\hbar^2}|\phi|^2 - \xi R\,\phi^*\phi\right)",
        "unified_action.png",
        fontsize=15,
        figsize=(12, 1.6),
    )
    render(
        r"g^{\alpha\beta}\nabla_\alpha\nabla_\beta A^\mu - R^\mu_{\ \nu} A^\nu = -\mu_0 J^\mu",
        "maxwell_curved_equation.png",
        figsize=(8, 1.2),
    )
    render(
        r"g^{\alpha\beta}D_\alpha D_\beta \phi - \frac{m^2c^2}{\hbar^2}\phi - \xi R\,\phi = 0,"
        r"\quad D_\mu = \nabla_\mu - \frac{iqA_\mu}{\hbar}",
        "klein_gordon_equation.png",
        figsize=(10, 1.4),
    )
    render(
        r"R = -\frac{8\pi G}{c^4}\,T,\qquad R \approx \frac{8\pi G}{c^2}\rho \ \mathrm{(dust,\ weak\ field)}",
        "ricci_scalar_density.png",
        figsize=(9, 1.2),
    )
    render(
        r"R^{\mu}_{\ \nu} = 0 \ \mathrm{and} \ R = 0 \ \mathrm{exactly,\ everywhere\ outside\ the\ source\ (vacuum)}",
        "vacuum_ricci_zero.png",
        figsize=(11, 1.2),
        fontsize=15,
    )
