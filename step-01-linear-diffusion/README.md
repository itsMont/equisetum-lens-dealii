# Step 1: linear swelling of the outer layer

**deal.II tutorials:** step-3, step-4, step-7, **step-26** · **Code:** [`step-01.cc`](step-01.cc) · **Parameters:** [`params/`](params/)

## 1. The question

An elater sits in air at one humidity, and the humidity suddenly changes. The
surface of the outer layer reacts at once. How long does the *inside* take to
follow, and what does the water profile look like on the way?

This step solves the simplest version, with a constant diffusivity. That is
not the full LENS model. It is a problem with an **exact solution**, so it is
the right place to learn the time-stepping machinery of step-26 and to *prove*
that the code is correct.

## 2. Physics in plain words

The outer layer is a thin sheet of thickness H (1.5 µm in a real elater). Its
bottom is glued to the dense inner layer, which lets no water through. Its top
touches the air. Water moves through the gel by **poroelastic diffusion**
(see the [glossary](../docs/00-overview.md#3-glossary)): wet regions lose water
to dry regions, just as heat spreads from hot to cold. Since the layer is much
thinner (1.5 µm) than it is wide (7 µm) or long (160 µm), water moves almost
only *across* the thickness, so a 1d model in the coordinate z is enough.

## 3. Model

Unknown: the polymer fraction relative to the swollen state, Φ(z,t) = φ/φ₀.
Linearising the LENS equation (eq. 4.17 of Webber & Worster) around a state
with diffusivity D₀ = k₀K₀/μ_l gives the heat equation

$$\frac{\partial \phi}{\partial t} = D_0 \frac{\partial^2 \phi}{\partial z^2}, \qquad 0<z<H .$$

**Non-dimensionalisation.** With Z = z/H and T = t/τ, τ = H²/D₀ = H²μ_l/(k₀K₀):

$$\frac{\partial \Phi}{\partial T} = D\,\frac{\partial^2 \Phi}{\partial Z^2},\qquad D = 1 .$$

One unit of T is the time water needs to cross the layer. For a natural elater
(H = 1.5 µm, k₀ = 10⁻²⁰ m², K₀ = 300 MPa) τ ≈ 0.75 ms. For a 1 mm synthetic gel
with k₀ = 10⁻¹⁸ m² and K₀ = 0.1 MPa, τ ≈ 3 hours.

**Boundary and initial conditions.**

| where | condition | meaning |
|---|---|---|
| Z = 0 | ∂Φ/∂Z = 0 (Neumann) | inner layer is impermeable: no water flux |
| Z = 1 | Φ = Φ₁ (Dirichlet) | the surface is instantly in equilibrium with the new humidity |
| T = 0 | Φ = Φ* | uniform state, in equilibrium with the old humidity |

We use Φ* = 1.4 and Φ₁ = 1.1: a partly dried gel suddenly exposed to wetter air.

**Exact solution** (separation of variables; one cosine "mode" per k):

$$\Phi(Z,T) = \Phi_1 + (\Phi^*-\Phi_1)\sum_{k\ge0}\frac{4(-1)^k}{(2k+1)\pi}\cos\!\Big(\tfrac{(2k+1)\pi Z}{2}\Big)\,e^{-((2k+1)\pi/2)^2 D T}.$$

Mode k decays on the time scale 4/((2k+1)²π²). The fine wiggles disappear
first, and at late times only the slowest mode is left, with decay time
4/π² ≈ 0.4τ.

## 4. Weak formulation

Multiply the PDE by a test function v that vanishes where Φ is prescribed
(Z = 1), integrate over Ω = (0,1), and integrate the second derivative by parts:

$$\int_\Omega \frac{\partial\Phi}{\partial T} v\,dZ + D\int_\Omega \nabla\Phi\cdot\nabla v\,dZ - D\int_{\partial\Omega}\frac{\partial\Phi}{\partial n} v\,ds = 0 .$$

The boundary term vanishes: at Z = 0 because ∂Φ/∂n = 0 (that is how the
Neumann condition enters, "for free"), and at Z = 1 because v = 0. In 2d the
side faces of the slab also carry ∂Φ/∂n = 0.

**Space discretisation.** Write Φ_h = Σⱼ Uⱼ(T) ψⱼ(Z) with Lagrange basis
functions ψⱼ (Q1 or Q2), and take v = ψᵢ:

$$M\,\dot U + D\,A\,U = 0,\qquad M_{ij} = \int\psi_i\psi_j,\quad A_{ij}=\int\nabla\psi_i\cdot\nabla\psi_j .$$

**Time discretisation (θ-scheme of step-26).** With time step k:

$$(M + \theta k D A)\,U^n = (M - (1-\theta) k D A)\,U^{n-1}.$$

θ = 1 is implicit Euler (first order, very robust), θ = ½ is Crank–Nicolson
(second order, but it does not damp fast modes).

**Rannacher start-up.** At T = 0 the data are *incompatible*: the initial
value Φ* and the boundary value Φ₁ disagree at the surface. This jump contains
all the fast modes. Crank–Nicolson multiplies mode λ by
(1 − kλ/2)/(1 + kλ/2) → −1 per step, so these modes flip sign instead of
dying out and pollute the solution for a long time. The cure (Rannacher 1984)
is to take the first two steps with implicit Euler, which damps them, and then
switch to Crank–Nicolson.

## 5. Numerics and the deal.II mapping

| Piece | Implementation | Tutorial |
|---|---|---|
| Mesh: interval (1d) or slab [0,3]×[0,1] (2d), boundary ids via `colorize` | `make_grid()` | step-3, step-4 (dimension-independent `template <int dim>`) |
| Mass and Laplace matrices, assembled once | `MatrixCreator::create_mass_matrix`, `create_laplace_matrix` | step-26 |
| θ-scheme right-hand side and matrix | `run()`, inside the time loop | step-26 |
| Dirichlet condition | `MatrixTools::apply_boundary_values` | step-26 |
| Linear solver | CG + SSOR (the matrix is symmetric positive definite) | step-26 |
| Errors | `VectorTools::integrate_difference`, `compute_global_error`, `ConvergenceTable` | step-7 |
| Output | `DataOut` + `.pvd` collection (`common/output_tools.h`) | step-26 |

**What changed with respect to step-26:**
* no source term; Dirichlet on one face only, homogeneous Neumann elsewhere;
* an exact solution, so the program writes `Phi_exact` and `error` fields and computes norms;
* Rannacher start-up (`rannacher steps` in the `.prm` file);
* no mesh adaptivity, so no `SolutionTransfer`;
* three run modes: `run`, `convergence-space`, `convergence-time`.

## 6. How to run

```bash
./build/step-01-linear-diffusion/step-01 step-01-linear-diffusion/params/run-1d.prm              # 1d, ParaView output
./build/step-01-linear-diffusion/step-01 step-01-linear-diffusion/params/run-2d.prm              # 2d slab
./build/step-01-linear-diffusion/step-01 step-01-linear-diffusion/params/convergence-space-Q1.prm
./build/step-01-linear-diffusion/step-01 step-01-linear-diffusion/params/convergence-space-Q2.prm
./build/step-01-linear-diffusion/step-01 step-01-linear-diffusion/params/convergence-time.prm   # ~1.5 min
```

Output in `results/step-01/`: `solution-1d.pvd` and `solution-2d.pvd` for
ParaView, `profiles-*.csv`, `timeseries-*.csv`, and the convergence tables.

## 7. What to look at in ParaView

Open `results/step-01/solution-2d.pvd`, press *Apply*, colour by **Phi**, and
press *Play*. The colour change enters from the top face and spreads
downwards. It slows down as it goes: the front moves like √T, not like T.
Colour by **error** to see that the numerical error lives near the exposed
surface at early times. For the 1d file use *Filters → Data Analysis → Plot
Data* to get the Φ(Z) curve animated in time. See
[docs/paraview-guide.md](../docs/paraview-guide.md) for more.

## 8. Verification and results

**Profiles.** The finite element profiles lie on top of the exact series at
every time:

![profiles](../docs/figures/step01-profiles.png)

**Spatial convergence** at T = 0.5 (Crank–Nicolson + Rannacher with a tiny
time step, so the time error is negligible):

| element | L2 error rate | H1-seminorm rate | theory (smooth solution) |
|---|---|---|---|
| Q1 | 2.00 | 1.00 | p+1 = 2, p = 1 |
| Q2 | 3.00 | 2.00 | p+1 = 3, p = 2 |

![space convergence](../docs/figures/step01-convergence-space.png)

**Temporal convergence** at T = 0.5 on a very fine Q2 mesh:

| scheme | observed rate | error at Δt = 7.8·10⁻⁴ |
|---|---|---|
| implicit Euler | 1.00 | 9.3·10⁻⁵ |
| Crank–Nicolson | **1.00** (expected 2!) | 7.6·10⁻⁵ |
| Crank–Nicolson + 2 Rannacher steps | 2.00 | 2.6·10⁻⁷ |

![time convergence](../docs/figures/step01-convergence-time.png)

**Interpretation.** Plain Crank–Nicolson loses its second order because of the
incompatible initial data, exactly as the theory predicts. Two damping steps
fix it and give 300 times smaller errors at the same cost. A humidity *jump* is
precisely this kind of non-smooth data, so Rannacher start-up (or implicit
Euler) is the right default for humidity changes. The 2d slab gives the same answer as the 1d
model (L2 error 1.9·10⁻⁵ per unit width with 32 cells across), which confirms
that the 2d set-up and boundary ids are right.

## 9. Limitations

* D is constant, but in the LENS theory it depends strongly on Φ.
* The thickness is fixed, although a swelling layer gets thicker.
* Only the layer is modelled, not the bending it causes.
