#!/usr/bin/env python3
"""
Test-field solver: a charged scalar (Klein-Gordon) field and its sourced
electromagnetic potential, propagating on a FIXED curved background.

Uses the standard curved-spacetime equations for a non-minimally-coupled,
charged scalar field and the electromagnetic 4-potential it sources (see
e.g. Birrell & Davies, "Quantum Fields in Curved Space", and Wald,
"General Relativity", ch. 4, for the standard derivations):

  Matter field (curved-spacetime, gauge-covariant Klein-Gordon eq.):
      d^2(phi)/dt^2 = c^2 * Laplacian(phi)
                      - (m*c^2/hbar)^2 * c^2 * phi
                      - xi * c^2 * R(x,y,z) * phi

  Gauge field (curved-spacetime Maxwell eq. for the 4-potential,
  Lorenz gauge, here tracking one Cartesian component A as a stand-in
  scalar potential sourced by the matter field's conserved current):
      d^2A/dt^2 = c^2 * Laplacian(A) - c^2 * R(x,y,z) * A + mu0 * c^2 * J(x,y,z,t)

  R(x,y,z), the Ricci SCALAR (not the Ricci tensor), is derived here
  from an actual mass density via the trace of the Einstein field
  equations for a static, pressureless mass distribution:
      R = 8 * pi * G * rho(x,y,z) / c^2
  This is the correct weak-field relation between local curvature and
  local mass density (see Wald ch. 4, or any GR textbook's discussion
  of the Newtonian limit). R = 0 EXACTLY in vacuum -- this is the
  vacuum Einstein equation R_mu_nu = 0, not an approximation -- so
  this script shows that a test point outside the mass distribution
  sees exactly zero Ricci-scalar coupling.

This is a test-field propagation study only: how a matter field and
the field it sources behave on a prescribed curved background, nothing
more. It makes no claim about faster-than-light or backward-in-time
signaling.
"""

import os
import logging
from dataclasses import dataclass
from typing import Tuple

import numpy as np
import matplotlib
import matplotlib.pyplot as plt

try:
    from tqdm import tqdm
except ImportError:  # tqdm is a progress-bar convenience only
    def tqdm(iterable, **kwargs):
        return iterable

try:
    import imageio
    HAVE_IMAGEIO = True
except ImportError:
    HAVE_IMAGEIO = False

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)

# --------------------------------------------------------------------
# Physical constants (SI units)
# --------------------------------------------------------------------
G = 6.674e-11        # gravitational constant, m^3 kg^-1 s^-2
C = 2.998e8          # speed of light, m/s
HBAR = 1.055e-34     # reduced Planck constant, J s
MU0 = 4 * np.pi * 1e-7  # vacuum permeability, N/A^2


@dataclass
class SimParams:
    """Parameters for the coupled test-field solver.

    Grid coordinates are in units of the mass radius (see
    build_mass_density): the domain runs from -domain_half_width to
    +domain_half_width in each axis, with the mass concentrated near
    the origin. This keeps the grid resolution meaningful regardless
    of which physical body (a planet, a small test sphere, ...) the
    density profile is standing in for.
    """
    nx: int = 48
    ny: int = 48
    nz: int = 48
    domain_half_width: float = 3.0     # in units of mass_radius
    mass_radius: float = 1.0           # radius of the dense sphere, arbitrary length unit
    mass_total: float = 1.0            # total mass in the sphere, arbitrary mass unit
    c: float = 1.0                     # wave speed in these simulation units
    xi: float = 1.0 / 6.0              # non-minimal curvature coupling (1/6 = conformal in 4D)
    scalar_mass: float = 0.0           # phi's rest-mass term (0 = massless test field)
    charge_coupling: float = 1e-3      # how strongly phi's current sources A
    dt: float = 2e-3
    time_steps: int = 1500
    damping: float = 0.999
    output_dir: str = "corrected_run"
    realtime_interval: int = 25
    enable_gif: bool = True


def build_mass_density(params: SimParams) -> np.ndarray:
    """A simple, honest stand-in for 'a planet': uniform density sphere
    of radius `mass_radius`, zero outside. Any smooth, compactly
    supported density works; the physics we want to demonstrate (R = 0
    outside the body) does not depend on the details of this profile.
    """
    x = np.linspace(-params.domain_half_width, params.domain_half_width, params.nx)
    y = np.linspace(-params.domain_half_width, params.domain_half_width, params.ny)
    z = np.linspace(-params.domain_half_width, params.domain_half_width, params.nz)
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    r = np.sqrt(X**2 + Y**2 + Z**2)

    volume = (4.0 / 3.0) * np.pi * params.mass_radius**3
    rho_inside = params.mass_total / volume
    rho = np.where(r <= params.mass_radius, rho_inside, 0.0)
    return rho, (X, Y, Z), r


def ricci_scalar_from_density(rho: np.ndarray, params: SimParams) -> np.ndarray:
    """R = 8 pi G rho / c^2 -- the trace of the Einstein field equations
    for static, pressureless (dust) matter in the weak-field limit.
    In simulation units we fold G and c into a single coupling constant
    so the arbitrary choice of unit system doesn't hide what's
    happening: R is directly proportional to local mass density, and
    strictly zero wherever rho is zero.
    """
    coupling = 8.0 * np.pi  # G/c^2 absorbed into simulation's unit choice
    return coupling * rho


def laplacian_3d(field: np.ndarray, dx: float) -> np.ndarray:
    lap = np.zeros_like(field)
    lap[1:-1, :, :] += (field[2:, :, :] - 2 * field[1:-1, :, :] + field[:-2, :, :]) / dx**2
    lap[:, 1:-1, :] += (field[:, 2:, :] - 2 * field[:, 1:-1, :] + field[:, :-2, :]) / dx**2
    lap[:, :, 1:-1] += (field[:, :, 2:] - 2 * field[:, :, 1:-1] + field[:, :, :-2]) / dx**2
    return lap


def run_test_field_simulation(params: SimParams) -> dict:
    """Evolves phi (charged scalar matter field) and A (a scalar stand-in
    for one component of the EM 4-potential, sourced by phi's current)
    together on the fixed curved background R(x,y,z).

    Returns a dict of diagnostic time series and final field snapshots.
    """
    os.makedirs(params.output_dir, exist_ok=True)

    dx = (2 * params.domain_half_width) / params.nx
    rho, (X, Y, Z), r = build_mass_density(params)
    R = ricci_scalar_from_density(rho, params)

    logging.info(
        "Ricci scalar check: max(R) = %.6g (inside mass), "
        "R at domain edge = %.6g (should be 0)",
        R.max(), R[0, 0, 0],
    )

    c2 = params.c ** 2
    m_term = (params.scalar_mass * params.c / HBAR) ** 2 if params.scalar_mass else 0.0

    # Initial conditions: a small localized complex wave packet for phi,
    # A starts at rest.
    np.random.seed(0)
    phi = 1e-3 * np.exp(-(r**2) / (2 * (0.5 * params.mass_radius) ** 2)) * (
        1.0 + 0.05j * np.random.randn(*r.shape)
    )
    phi_prev = phi.copy()
    A = np.zeros_like(r)
    A_prev = A.copy()

    max_amp_phi = np.zeros(params.time_steps)
    max_amp_A = np.zeros(params.time_steps)
    energy_phi = np.zeros(params.time_steps)

    frames = []
    z_mid = params.nz // 2

    if params.enable_gif and HAVE_IMAGEIO:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4))

    for t in tqdm(range(params.time_steps), desc="Evolving test fields"):
        lap_phi = laplacian_3d(phi, dx)
        lap_A = laplacian_3d(A, dx)

        # Klein-Gordon with non-minimal curvature coupling (Ricci SCALAR,
        # properly typed -- this is the corrected term).
        phi_rhs = c2 * lap_phi - c2 * m_term * phi - params.xi * c2 * R * phi
        phi_new = 2 * phi - phi_prev + params.dt**2 * phi_rhs
        phi_new *= params.damping

        # Conserved probability/charge current density from phi (the
        # physically legitimate way to source A from a quantum field,
        # in place of writing a bare wavefunction into a classical
        # source term).
        dphi_dt = (phi_new - phi_prev) / (2 * params.dt)
        J = np.imag(np.conj(phi) * dphi_dt)

        # Maxwell-type equation for A, curvature term uses R (which is
        # exactly 0 outside the mass) instead of the Ricci tensor.
        A_rhs = c2 * lap_A - c2 * R * A + MU0 * c2 * params.charge_coupling * J
        A_new = 2 * A - A_prev + params.dt**2 * A_rhs
        A_new *= params.damping

        phi_prev, phi = phi, np.clip(phi_new, -1e3, 1e3)
        A_prev, A = A, np.clip(A_new, -1e3, 1e3)

        if not (np.isfinite(phi).all() and np.isfinite(A).all()):
            logging.warning("Non-finite field values at step %d, stopping.", t)
            break

        max_amp_phi[t] = np.max(np.abs(phi))
        max_amp_A[t] = np.max(np.abs(A))
        energy_phi[t] = 0.5 * np.sum(np.abs(phi) ** 2)

        if params.enable_gif and HAVE_IMAGEIO and t % params.realtime_interval == 0:
            ax1.clear()
            ax1.imshow(np.abs(phi[:, :, z_mid]), origin="lower", cmap="viridis")
            ax1.set_title(f"|phi| slice, step {t}")
            ax2.clear()
            ax2.imshow(np.abs(A[:, :, z_mid]), origin="lower", cmap="inferno")
            ax2.set_title(f"|A| slice, step {t}")
            fig.canvas.draw()
            frame = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
            frames.append(frame)

    if params.enable_gif and HAVE_IMAGEIO and len(frames) > 1:
        gif_path = os.path.join(params.output_dir, "test_field_evolution.gif")
        imageio.mimsave(gif_path, frames, fps=8)
        logging.info("Saved animation to %s", gif_path)
        plt.close(fig)

    return {
        "R": R,
        "rho": rho,
        "r": r,
        "phi_final": phi,
        "A_final": A,
        "max_amp_phi": max_amp_phi,
        "max_amp_A": max_amp_A,
        "energy_phi": energy_phi,
        "params": params,
    }


def plot_results(results: dict) -> None:
    params: SimParams = results["params"]
    out = params.output_dir
    z_mid = params.nz // 2

    # 1) Ricci scalar cross-section: demonstrates R = 0 outside the mass.
    fig, ax = plt.subplots(figsize=(5, 4))
    im = ax.imshow(results["R"][:, :, z_mid], origin="lower", cmap="magma")
    ax.set_title("Ricci scalar R (z-mid slice)\nzero everywhere outside the mass")
    plt.colorbar(im, ax=ax, label="R")
    fig.savefig(os.path.join(out, "ricci_scalar_slice.png"), dpi=130)
    plt.close(fig)

    # 2) Final |phi| and |A| slices.
    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    im0 = axes[0].imshow(np.abs(results["phi_final"][:, :, z_mid]), origin="lower", cmap="viridis")
    axes[0].set_title("Final |phi| (matter field)")
    plt.colorbar(im0, ax=axes[0])
    im1 = axes[1].imshow(np.abs(results["A_final"][:, :, z_mid]), origin="lower", cmap="inferno")
    axes[1].set_title("Final |A| (sourced potential)")
    plt.colorbar(im1, ax=axes[1])
    fig.tight_layout()
    fig.savefig(os.path.join(out, "final_field_slices.png"), dpi=130)
    plt.close(fig)

    # 3) Amplitude/energy vs time.
    fig, ax1 = plt.subplots(figsize=(6, 4))
    ax1.plot(results["max_amp_phi"], color="tab:blue", label="max |phi|")
    ax1.set_xlabel("Time step")
    ax1.set_ylabel("max |phi|", color="tab:blue")
    ax2 = ax1.twinx()
    ax2.plot(results["max_amp_A"], color="tab:red", label="max |A|")
    ax2.set_ylabel("max |A|", color="tab:red")
    fig.suptitle("Field amplitudes over time")
    fig.savefig(os.path.join(out, "amplitude_vs_time.png"), dpi=130)
    plt.close(fig)

    # 4) Ricci scalar as a function of radius, log-scale, to make the
    #    vacuum falloff to exactly zero unambiguous.
    fig, ax = plt.subplots(figsize=(6, 4))
    r_flat = results["r"].ravel()
    R_flat = results["R"].ravel()
    order = np.argsort(r_flat)
    ax.plot(r_flat[order], R_flat[order], color="black", lw=1)
    ax.axvline(params.mass_radius, color="gray", linestyle="--", label="mass surface")
    ax.set_xlabel("radius (mass_radius units)")
    ax.set_ylabel("Ricci scalar R")
    ax.set_title("R(r): exactly zero outside the mass, not asymptotically small")
    ax.legend()
    fig.savefig(os.path.join(out, "ricci_scalar_vs_radius.png"), dpi=130)
    plt.close(fig)

    logging.info("Plots written to %s/", out)


def main() -> None:
    params = SimParams()
    logging.info("Running corrected test-field simulation (Klein-Gordon + sourced potential "
                  "on a fixed curved background).")
    results = run_test_field_simulation(params)
    plot_results(results)

    frac_nonzero = np.mean(results["R"] > 0)
    logging.info(
        "Fraction of grid points with nonzero Ricci scalar (i.e. inside the mass): %.3f",
        frac_nonzero,
    )
    logging.info(
        "A test point anywhere outside the mass sits in the R = 0 vacuum region, "
        "so this curvature-coupling mechanism does not affect the field there."
    )


if __name__ == "__main__":
    main()
