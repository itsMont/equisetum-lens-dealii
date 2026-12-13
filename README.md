# Equisetum elaters in deal.II: swelling of the outer layer

Finite-element model of a **synthetic *Equisetum* spore elater**, built with
[deal.II](https://www.dealii.org). Spores of the horsetail *Equisetum* carry
four ribbon-like *elaters* (160 µm long, 7 µm wide, 3 µm thick). Each elater is
a **bilayer**: a dense inner layer that ignores humidity and a porous outer
layer that swells when the air is humid and shrinks when it is dry. The
mismatch curls the elater. Repeated curling makes the spore walk, and a sudden
release of a stuck elater makes it jump (Marmottant *et al.*, *Proc. R. Soc. B*
2013).

The outer layer is a hydrogel, described by the **linear-elastic-nonlinear-swelling
(LENS)** theory of Webber & Worster (*J. Fluid Mech.* 960:A37, 2023). This
repository contains the first building block: how water diffuses through that
layer after a change in humidity.

## Step 1 – linear swelling

| Question | Numerics | deal.II tutorials | Verification |
|---|---|---|---|
| How fast does water diffuse through the layer? | θ-scheme, Rannacher start-up, error norms | step-3, 4, 7, **26** | exact Fourier series; rates 2/3 in space, 1/2 in time |

The [step README](step-01-linear-diffusion/) explains the physics in plain
words, derives the weak form, lists what was taken from which tutorial and what
was changed, shows the results, and ends with exercises ("Your turn"). See
[docs/00-overview.md](docs/00-overview.md) for the big picture and a glossary,
and [docs/paraview-guide.md](docs/paraview-guide.md) for visualisation.

## Requirements

* deal.II ≥ 9.4 with UMFPACK (tested with 9.5.1). On Ubuntu 24.04:
  `sudo apt install libdeal.ii-dev`. Alternatively the official Docker image
  `dealii/dealii` works.
* CMake ≥ 3.13, a C++17 compiler
* Python 3 with `numpy pandas matplotlib` (figures only)
* [ParaView](https://www.paraview.org/download/) ≥ 5.9 to look at the `.pvd` files

## Build and reproduce

```bash
git clone https://github.com/itsMont/equisetum-lens-dealii.git && cd equisetum-lens-dealii
./run_all.sh            # build, run step 1, make the figures (a few minutes)
```

Or by hand (always from the repository root):

```bash
mkdir build && cd build && cmake .. && make -j2 && cd ..
./build/step-01-linear-diffusion/step-01 step-01-linear-diffusion/params/run-1d.prm              # 1d, ParaView output
./build/step-01-linear-diffusion/step-01 step-01-linear-diffusion/params/run-2d.prm              # 2d slab
./build/step-01-linear-diffusion/step-01 step-01-linear-diffusion/params/convergence-space-Q1.prm
./build/step-01-linear-diffusion/step-01 step-01-linear-diffusion/params/convergence-space-Q2.prm
./build/step-01-linear-diffusion/step-01 step-01-linear-diffusion/params/convergence-time.prm   # ~1.5 min
python3 scripts/make_figures.py
```

`build/` and `results/` are in `.gitignore`. The figures in `docs/figures/` are
committed so the READMEs render on GitHub.

## ParaView animation

The folder [`paraview animations/`](paraview%20animations/) holds the 51 frames
of the 2d slab run (`run-2d.prm`), rendered in ParaView from
`results/step-01/solution-2d.pvd` and coloured by Φ. Frame *n* is at time
T = 0.01·*n*, from T = 0 to T = 0.5. The top face is exposed to the new
humidity (Φ₁ = 1.1, blue), and the change spreads down towards the impermeable
inner layer (initial state Φ* = 1.4, red):

| T = 0.01 (frame 1) | T = 0.25 (frame 25) | T = 0.5 (frame 50) |
|---|---|---|
| ![T = 0.01](paraview%20animations/step-01_Animacion.0001.png) | ![T = 0.25](paraview%20animations/step-01_Animacion.0025.png) | ![T = 0.5](paraview%20animations/step-01_Animacion.0050.png) |

To make the animation again, follow [docs/paraview-guide.md](docs/paraview-guide.md)
and use *File → Save Animation* with the PNG frame format.

## Repository layout

```
common/
  output_tools.h          ParaView .pvd collections, CSV writer
step-01-linear-diffusion/ the deal.II program: step-01.cc, params/*.prm, README.md
scripts/
  lens_analytic.py        independent reference solution (Fourier series)
  make_figures.py         figures in docs/figures/
docs/                     overview, ParaView guide, figures
paraview animations/      PNG frames of the 2d slab run, rendered in ParaView
results/                  created by the runs (ParaView files, CSV tables); not version-controlled
run_all.sh                reproduces everything
```

## Units and scales

The problem is solved in non-dimensional form: lengths in units of the layer
thickness H, polymer fraction relative to the fully swollen state (Φ = φ/φ₀),
and time in units of the poroelastic time scale

  τ = H² μ_l / (k₀ K₀).

For the outer layer of a natural elater (H = 1.5 µm, K₀ = 300 MPa,
k₀ = 10⁻²⁰ m²) τ ≈ 0.75 ms. All parameters are in the `.prm` files and are
documented there.

## Main findings

* The solver reproduces the exact Fourier-series solution at the theoretical
  convergence rates: 2 (Q1) and 3 (Q2) in L2, 1 and 2 in the H1 seminorm.
* Plain Crank–Nicolson drops to first order with the non-smooth initial data of
  a humidity jump; two implicit-Euler start-up steps (Rannacher) restore second
  order and give errors about 300 times smaller at the same cost.
* The 2d slab reproduces the 1d result, which confirms the boundary set-up.

## References

* J. J. Webber & M. G. Worster (2023). A linear-elastic-nonlinear-swelling theory for hydrogels. Part 1. *J. Fluid Mech.* 960, A37. doi:10.1017/jfm.2023.200
* P. Marmottant, A. Ponomarenko & D. Bienaimé (2013). The walk and jump of *Equisetum* spores. *Proc. R. Soc. B* 280, 20131465. doi:10.1098/rspb.2013.1465
* R. Rannacher (1984). Finite element solution of diffusion problems with irregular data. *Numer. Math.* 43, 309–327.
* The deal.II tutorial programs step-3, 4, 7, 26: <https://www.dealii.org/current/doxygen/deal.II/Tutorial.html>
* D. Arndt *et al.* (2023). The deal.II library, version 9.5. *J. Numer. Math.* 31, 231–246.
