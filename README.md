# Curved-Spacetime Scalar Electrodynamics

A test-field simulation of a charged scalar matter field and the electromagnetic potential it
sources, evolving on a fixed curved-spacetime background, using the standard formalism of quantum
field theory in curved spacetime.

---

## Abstract

This project studies a **charged quantum scalar field and the electromagnetic potential it
sources, evolving on a fixed curved spacetime background**. A single action combining gravity,
electromagnetism, and the matter field generates three coupled, properly-typed field equations
(below); the Ricci scalar driving the curvature coupling is derived from an actual mass density
via the trace of Einstein's field equations, rather than assumed. One consequence of doing this
correctly falls out immediately: curvature coupling of this kind is exactly zero outside a mass
distribution — not approximately small, exactly zero, by the vacuum Einstein field equation
itself. The simulation in this repo demonstrates that directly.

---

## Theoretical Framework

### A single action generating three consistent field equations

The model starts from one action combining gravity, the electromagnetic field, and a charged
scalar matter field `φ`, and derives everything else from it — which is what guarantees the
tensor bookkeeping comes out consistent, rather than being assembled by hand term-by-term:

![Unified action](unified_action.png)

Varying this action with respect to each field gives three coupled, individually well-formed
equations:

**1. Gravity, sourced by the fields' actual energy** (the standard Einstein field equations,
shown here for completeness):

![Einstein field equation](einstein_equation.png)

**2. Electromagnetism**, for the vector potential `A^μ` in Lorenz gauge. `R^μ_ν`, with one index
up and one down, is a genuine linear map on vectors, so `R^μ_ν A^ν` is a well-formed curvature
coupling term:

![Maxwell equation in curved spacetime](maxwell_curved_equation.png)

**3. The quantum matter field**, coupled to curvature through the Ricci **scalar** `R` and to the
electromagnetic field through the gauge-covariant derivative `D_μ`:

![Klein-Gordon equation in curved spacetime](klein_gordon_equation.png)

This is standard curved-spacetime scalar electrodynamics — see Birrell & Davies (1982) or Wald
(1984) in [References](#references) for the general formalism.

### Where curvature comes from — and where it vanishes

The Ricci scalar is derived from an actual mass density, using the trace of the Einstein field
equations for static, pressureless matter, rather than an arbitrary formula:

![Ricci scalar from mass density](ricci_scalar_density.png)

This relation has an immediate consequence: in vacuum, `T = 0`, so `R = 0` — **exactly**, not
approximately, everywhere outside the mass distribution:

![Vacuum Ricci is zero](vacuum_ricci_zero.png)

![Corrected model diagram](corrected_model_diagram.png)

Any gravitational effect between distant masses (e.g. tidal effects) is governed by the Weyl
tensor, not the Ricci tensor/scalar, and is not what either field equation above couples to.

---

## What the Simulation Shows

[`coupling_simulation.py`](coupling_simulation.py) numerically evolves the matter field `φ` and
the sourced potential `A` (equations 2 and 3 above) on a **fixed** background — the density of a
uniform sphere, with `R` computed from that density via the relation above, rather than assumed.
It does not solve equation 1 (Einstein's equations) dynamically; the background curvature is
fixed for tractability, which is the standard "test field" approximation used when the matter/EM
fields' own energy is too small to noticeably curve spacetime themselves.

Running it produces:

**The Ricci scalar is exactly zero outside the mass — not asymptotically small, exactly zero:**

![Ricci scalar vs radius](corrected_run/ricci_scalar_vs_radius.png)

In the run saved in this repo, only **1.8%** of the simulation grid (the interior of the modeled
mass) has nonzero curvature coupling; the rest has none.

**Cross-section of the Ricci scalar field:**

![Ricci scalar slice](corrected_run/ricci_scalar_slice.png)

**The matter field and the potential it sources, evolving on that background:**

![Final field slices](corrected_run/final_field_slices.png)

**Field amplitudes over time** (both fields oscillate and decay under the damping term; there is
no growing resonance driven by the curvature term, because that term is zero almost everywhere in
the simulated volume):

![Amplitude vs time](corrected_run/amplitude_vs_time.png)

An animated view of both fields evolving is saved to
[`corrected_run/test_field_evolution.gif`](corrected_run/test_field_evolution.gif).

---

## Limitations

This is a well-posed simulation, not a validated physical theory. To be clear about its scope:

- **No backreaction.** The background is fixed; the matter and EM fields don't curve spacetime
  themselves, which is only a good approximation when their energy is small relative to the
  background mass.
- **A toy density profile.** The uniform-sphere mass model is chosen for clarity, not to
  represent any specific real body's actual density structure.
- **One scalar component standing in for the 4-potential.** A full implementation would evolve
  all four components of `A^μ` with a proper gauge-fixing scheme; this version tracks one
  component as a simplified illustration.
- **The coupling constants (`ξ`, the charge coupling) are illustrative, not measured.** This
  demonstrates that the equations are simulate-able and behave sensibly, not that any specific
  coupling strength is physically realized in nature.
- **Not experimentally tested.** This is a numerical study of a well-posed theoretical model, not
  a measurement of anything.

---

## How to Run

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python3 coupling_simulation.py
```

Output plots and an animation are written to `corrected_run/`. To regenerate the equation images
after editing them, run `python3 render_equations.py` (requires the same environment).

---

## References

1. Wald, R. M. (1984). *General Relativity*. University of Chicago Press.
2. Birrell, N. D., & Davies, P. C. W. (1982). *Quantum Fields in Curved Space*. Cambridge
   University Press.
3. Misner, C. W., Thorne, K. S., & Wheeler, J. A. (1973). *Gravitation*. W. H. Freeman.
4. Nielsen, M. A., & Chuang, I. L. (2010). *Quantum Computation and Quantum Information*.
   Cambridge University Press.
