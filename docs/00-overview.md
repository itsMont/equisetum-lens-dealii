# Overview: the physics in plain words

This page is for readers who are not physicists. It explains *what* the
project computes and *why*, and defines every physical word used in the
READMEs. If you only have five minutes, read section 1 and the glossary.

## 1. The story in one paragraph

A horsetail spore is a 40 µm ball with four flexible ribbons (elaters). Each
ribbon has two glued layers. The inner one is dense, like paper. The outer one
is spongy and soaks up water vapour from the air. When the air gets humid, the
outer layer **swells** and gets longer. Because it is glued to an inner layer
that does not grow, the ribbon has to **curl**, like a bimetal strip in an old
thermostat. When the air dries, the outer layer shrinks and the ribbon
uncurls. A spore lying on the ground uncurls and recurls with every humidity
cycle. Friction with the ground makes these motions slightly irreversible, so
the spore takes a small random step each cycle: it **walks**. If an elater
gets stuck while it wants to change shape, it stores elastic energy like a
bent ruler. When it slips free, the spore is flung up to a centimetre high: it
**jumps**.

Our goal is to reproduce this chain with mathematical models and the finite
element method, so that the same tools can later help design a **synthetic**
spore made of a hydrogel.

## 2. What is modelled here

| Physical link | Model | Where |
|---|---|---|
| Surface → inside of the layer | linear diffusion of the polymer fraction | [step 1](../step-01-linear-diffusion/) |

## 3. Glossary

**Hydrogel.** A network of long polymer chains, cross-linked into a sponge,
with water in the pores. It can be more than 90 % water and still be a solid.
Examples: contact lenses, Orbeez™ beads, jelly.

**Polymer fraction φ.** The fraction of the volume taken by the polymer (the
rest is water). Large φ means dry. φ₀ is the value in the "fully swollen"
state, a gel sitting in pure water. We mostly use **Φ = φ/φ₀**: Φ = 1 is fully
swollen, Φ = 2 means the gel holds half the water of the swollen state (per
unit polymer).

**Osmotic pressure Π(φ).** How strongly the gel "wants" to change its water
content. Π > 0 means the gel is drier than it would like (it would suck in
water); Π = 0 at φ = φ₀. The **osmotic modulus** K = φ dΠ/dφ measures how
quickly Π grows as the gel dries. It plays the role of a bulk stiffness.

**Shear modulus μ_s.** Resistance to changes of *shape* at constant volume,
like the wobble of jelly. In LENS it may depend on φ (dry gels are stiffer).

**Permeability k(φ).** How easily water flows through the pores. It depends on
pore size, so on φ.

**Darcy's law.** Water flows from high to low *pore pressure* p, at a rate
proportional to k/μ_l (μ_l = viscosity of water): **u = −(k/μ_l)∇p**. Same idea
as heat flowing from hot to cold.

**Poroelastic diffusion.** Putting Darcy's law and mass conservation together
gives a **diffusion equation** for φ, with diffusivity D = kK/μ_l (plus a shear
term in LENS). Water content spreads like heat in a metal bar. This is the PDE
of step 1.

**Poroelastic time scale τ = H²μ_l/(k₀K₀).** The time water needs to diffuse
across a layer of thickness H. It grows with the *square* of the thickness:
twice as thick means four times slower.

**LENS theory.** "Linear-elastic, nonlinear swelling" (Webber & Worster 2023).
Swelling can be huge (volume ×100), but it is *isotropic* (the same in all
directions), and the remaining shape-changing strains stay small. The theory
therefore treats shape changes with simple linear elasticity, and swelling
with fully nonlinear functions Π(φ), μ_s(φ), k(φ).

**Relative humidity RH and the Kelvin equation.** Air at RH < 100 % pulls water
out of a porous material. The pull is a negative pressure (suction)
Λ = −(RT/v_w) ln RH. It is enormous: 94 MPa at RH = 50 %, 14 MPa at 90 %. The
surface of the gel dries until its osmotic pressure balances this suction,
Π(φ₁) = Λ. This relation (a *sorption isotherm*) is the boundary condition of
the diffusion problem.
