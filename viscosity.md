# Viscous stress tensor in `src/fluid/viscosity.cpp` — review vs. theory and vs. PLUTO 4.4

Date: 2026-11-24
Compared files:

- Idefix: `src/fluid/viscosity.cpp` (commit `b32a1075`, identical to upstream master)
- PLUTO 4.4: `/Users/lesurg/Documents/src/pluto-4.4/Src/Viscosity/viscous_flux.c`

## 1. Reference: isotropic Newtonian stress tensor

Both codes use the isotropic (Newtonian) stress tensor

$$\tau_{ij} = 2\eta_1 S_{ij} + \left(\eta_2 - \tfrac{2}{3}\eta_1\right)(\nabla\cdot\vec v)\,\delta_{ij},
\qquad S_{ij} = \tfrac12\left(\nabla_i v_j + \nabla_j v_i\right),$$

with $\eta_1=\mu$ the shear viscosity and $\eta_2$ the bulk viscosity
(Stokes relation $\lambda = \eta_2 - \tfrac23\eta_1$). In the code this appears as
`tau_ii = 2*eta1*dVii + (eta2 - 2/3*eta1)*divV`, `tau_ij = eta1*(dV_j + dV_i)`.

In **spherical coordinates** (x1 = r, x2 = θ, x3 = φ; physical components;
note that in Idefix `dx[2] = Δθ` and `dx[3] = Δφ` are *coordinate* spacings,
see `src/dataBlock/makeGeometry.cpp`, so physical derivatives need the
explicit factors $1/r$ and $1/\sin\theta$):

$$\nabla\cdot\vec v = \partial_r v_r + \frac{2v_r}{r}
+ \frac{1}{r}\partial_\theta v_\theta + \frac{\cot\theta}{r}v_\theta
+ \frac{1}{r\sin\theta}\partial_\phi v_\phi$$

$$\tau_{rr} = 2\mu\,\partial_r v_r + \lambda\,\nabla\cdot\vec v$$

$$\tau_{\theta\theta} = 2\mu\left(\frac{1}{r}\partial_\theta v_\theta + \frac{v_r}{r}\right) + \lambda\,\nabla\cdot\vec v$$

$$\tau_{\phi\phi} = 2\mu\left(\frac{1}{r\sin\theta}\partial_\phi v_\phi + \frac{v_r}{r} + \frac{\cot\theta}{r}v_\theta\right) + \lambda\,\nabla\cdot\vec v$$

$$\tau_{r\theta} = \mu\left(\frac{1}{r}\partial_\theta v_r + \partial_r v_\theta - \frac{v_\theta}{r}\right)$$

$$\tau_{r\phi} = \mu\left(\frac{1}{r\sin\theta}\partial_\phi v_r + \partial_r v_\phi - \frac{v_\phi}{r}\right)$$

$$\tau_{\theta\phi} = \mu\left(\frac{1}{r}\partial_\theta v_\phi - \frac{\cot\theta}{r}v_\phi + \frac{1}{r\sin\theta}\partial_\phi v_\theta\right)$$

Geometric source terms (the parts of $\nabla\cdot\tau$ not captured by the
flux differences):

$$S_r = -\frac{\tau_{\theta\theta}+\tau_{\phi\phi}}{r}, \qquad
S_\theta = \frac{\tau_{r\theta} - \tau_{\phi\phi}\cot\theta}{r}, \qquad
S_\phi = \frac{\tau_{r\phi} + \tau_{\theta\phi}\cot\theta}{r}.$$

In Idefix, $S_\phi$ is **not** put in `viscSrc(KDIR)` (it is zero there); the
$\tau_{r\phi}/r$ and $\tau_{\theta\phi}\cot\theta/r$ terms are instead produced by
the area corrections `Ax[iMPHI] *= x1m(i)` (IDIR) and `Ax[iMPHI] *= sinx2m(j)`
(JDIR) together with `rhs[iMPHI] /= x1(i)` and `rhs[iMPHI] /= sinx2(j)` in
`src/fluid/calcRightHandSide.hpp` (lines 182, 191, 357, 372). Verified:
$\frac{1}{r^3}\partial_r(r^3 F) = \frac{1}{r^2}\partial_r(r^2F) + \frac{F}{r}$ and
$\frac{1}{r\sin^2\theta}\partial_\theta(\sin^2\theta F) = \frac{1}{r\sin\theta}\partial_\theta(\sin\theta F) + \frac{F\cot\theta}{r}$.

## 2. Spherical geometry: component-by-component check

Index convention: Idefix face `i` lies between cells `i-1` and `i`
(`x1l(i)` = face radius); PLUTO face `i` lies between `i` and `i+1`
(`x1r[i]`). Quantities are otherwise identical.

### IDIR sweep (r-faces) — Idefix lines 327–392 vs PLUTO lines 352–375

| Quantity | Idefix (`viscosity.cpp`) | Theory / PLUTO | OK |
|---|---|---|---|
| divV | `2*vx1i/x1l(i) + dVxi + dVyj/x1l(i) + tan_1*vx2i/x1l(i) + dVzk/x1l(i)*s_1` (348–350) | $=\nabla\cdot\vec v$ at face; PLUTO 358–360 identical | ✓ |
| $\tau_{rr}$ | `2*eta1*dVxi + (eta2-2/3*eta1)*divV` (352) | PLUTO 362 | ✓ |
| $\tau_{r\theta}$ | `eta1*(dVxj/x1l(i) + dVyi - vx2i/x1l(i))` (354–358) | PLUTO 363: `nu1*(r_1*dyVx + dxVy - r_1*vi[VX2])` | ✓ |
| $\tau_{r\phi}$ | `eta1*(dVxk*s_1/x1l(i) + dVzi - vphi_face/x1l(i))` (360–364) | PLUTO 364 | ✓ |
| $\tau_{\theta\theta},\tau_{\phi\phi}$ for source | computed at cell center (368–386) | PLUTO 366–369 computes at faces, then averages: `ViS[MX1] = -0.5*(tau_yy[i-1]+tau_yy[i]+tau_zz[i-1]+tau_zz[i])/r_i` (371–373) | ✓ (both 2nd order) |
| `viscSrc(IDIR)` | `-(tau_yy+tau_zz)/x1(i)` (388) | $S_r$ | ✓ |

### JDIR sweep (θ-faces) — Idefix lines 547–628 vs PLUTO lines 492–547

| Quantity | Idefix | PLUTO | OK |
|---|---|---|---|
| divV θ-term | `(sinx2(j)*VX2(k,j,i) - FABS(sinx2(j-1))*VX2(k,j-1,i))/x1(i)*one_dmu(j)` (569–570) | `(sin(th[j+1])*Vy[j+1] - |sin(th[j])|*Vy[j])*r_1*one_dmu[j]` (518); `one_dmu = 1/Δ(1-cosθ)` ≈ `1/(sinθ_f Δθ)` in both (`InitArrays` line 64; PLUTO line 204) | ✓ |
| divV | (568–571) | PLUTO 517–519 | ✓ |
| $\tau_{\theta\theta}$ (face) | `2*eta1*(dVyj/x1(i) + vx1i/x1(i)) + λ*divV` (577) | PLUTO 525 | ✓ |
| $\tau_{\theta\phi}$ (face) | `eta1*(dVzj/x1(i) - tan_1*vphi_face/x1(i) + s_1/x1(i)*dVyk)` (579–586) | PLUTO 530 | ✓ |
| cell-centered $\tau_{r\theta}$, $\tau_{\phi\phi}$ | (574–576, 610–617) | PLUTO averages face values into `ViS[MX2]` (545–546) | ✓ |
| `viscSrc(JDIR)` | `(tau_xy - tau_zz*tan_1)/x1(i)` (620) | $S_\theta$; PLUTO 545–546 | ✓ |
| face $\tau_{r\theta}$ for flux | `eta1*(dVxj/x1(i) + dVyi - vx2i/x1(i))` (625) | PLUTO 523 | ✓ |

### KDIR sweep (φ-faces) — Idefix lines 761–794 vs PLUTO lines 649–666

divV (783↔654–655), $\tau_{r\phi}$ (785↔657), $\tau_{\theta\phi}$ (786↔658),
$\tau_{\phi\phi}$ (787–788↔661–662): **all identical**. `viscSrc(KDIR)=0` (790–792)
is correct — see §1.

Energy flux `Flux(ENG) -= vx1*tau_xx + vx2*tau_xy + vx3*tau_xz` matches
PLUTO's `ViF[ENG] = vi·τ` (PLUTO 388, 560, 679). The axis hotfix
(`tan_1 = s_1 = 0` when `|tanθ|,|sinθ| < SMALL_NUMBER`, Idefix 332–342 etc.)
mirrors PLUTO's hotfix (lines 510–513).

**Conclusion: the spherical implementation is correct and faithful to PLUTO.**
The only differences are cosmetic: face indexing (left vs right face) and
cell-center evaluation of source-term stresses instead of face averages.
(Evaluating η at cell centers `etaC1` vs face-averaged `eta1` for those
source terms is *not* an error — PLUTO uses face ν averaged, both are
2nd-order consistent.)

## 3. Deviations from PLUTO found elsewhere

### 3.1 Cylindrical, IDIR sweep — radial divergence (lines 269–273)

PLUTO (`viscous_flux.c` 200–201, 293):

```c
one_dVr[i] = r[i+1]*fabs(r[i+1]) - r[i]*fabs(r[i]);
one_dVr[i] = 2.0/one_dVr[i];                    /* reciprocal, times 2 */
divV = (Vx[i+1]*r[i+1] - Vx[i]*fabs(r[i]))*one_dVr[i] + dyVy;  /* ≈ (1/r)∂(r v_r)/∂r */
```

Idefix lines 269–271:

```cpp
real one_dVr = x1(i)*FABS(x1(i))-x1(i-1)*FABS(x1(i-1));          // raw Δ(r²), NOT the reciprocal
real drrVr = (Vc(VX1,k,j,i)*x1(i)- Vc(VX1,k,j,i-1)*FABS(x1(i-1)))*one_dVr;  // multiplies instead of divides
divV = D_EXPAND( drrVr, + dVyj, +ZERO_F);
```

**Bug:** `drrVr` is multiplied by `Δ(r²)` instead of `2/Δ(r²)` — wrong
dimensions (v·r³ instead of v/r). Should be
`drrVr = (v_r(i)*x1(i) - v_r(i-1)*FABS(x1(i-1))) * (2.0/one_dVr)`.

### 3.2 Cylindrical, IDIR sweep — τ_rr (line 273)

PLUTO line 296: `tau_xx = 2.0*nu1*dxVx + (nu2 - 2/3*nu1)*divV` — uses
$\partial v_r/\partial r$ (`dxVx`). Idefix uses `2.0*eta1*drrVr + ...`, i.e. the
divergence-like term where $\partial_r v_r$ (`dVxi`) belongs. **Bug.**

### 3.3 Cylindrical, IDIR sweep — τ_rφ overwritten (lines 275–280)

The `SELECT( , , tau_xz = eta1*0.5*(x1(i)+x1(i-1))/dx1*(VX3/x1(i) - VX3/x1(i-1)) )`
branch is exactly PLUTO's `tau_xz = nu1*0.5*(r[i]+r[i+1])*inv_dx1*(Vz[i+1]/r[i+1] - Vz[i]/r[i])`
= $\mu\, r\,\partial_r(v_\phi/r)$ (PLUTO 298–299). But line 280 then
**unconditionally overwrites** it with `tau_xz = eta1*(dVxk + dVzi)`, dropping
the $-v_\phi/r$ term (and adding a vanishing $\partial_\phi v_r$ in 2D).
**Bug:** delete line 280 so the `SELECT` value survives.

### 3.4 Polar, KDIR sweep — τ_φz missing 1/r (line 752)

PLUTO line 640: `tau_yz = nu1*(r_1*dyVz + dzVy)`. Idefix line 752:
`tau_yz = eta1*(dVyk+dVzj)` — `dVzj = ∂v_z/∂φ` (dx2 = dφ) is missing the
`1/x1(i)` factor. **Bug:** should be `eta1*(dVyk + dVzj/x1(i))`.

## 4. Summary

- **Spherical (`GEOMETRY == SPHERICAL`): no bug.** All six stress components,
  divV, the r/θ source terms, and the energy flux match both the isotropic
  Newtonian tensor and PLUTO 4.4 term-for-term. `viscSrc(KDIR)=0` is correct
  because the φ geometric terms are handled by the area/rhs corrections in
  `calcRightHandSide.hpp`.
- **Cylindrical:** three bugs in the IDIR sweep (§3.1–3.3): the
  `*one_dVr` should be a division by `Δ(r²)/2`; `tau_xx` should use `dVxi`,
  not `drrVr`; the `tau_xz` computed by `SELECT` is clobbered by line 280.
- **Polar KDIR:** `tau_yz` missing `1/x1(i)` on the `∂v_z/∂φ` term (§3.4).

### Proposed fixes (not yet applied)

```cpp
// viscosity.cpp, CYLINDRICAL IDIR block:
real one_dVr = TWO_F/(x1(i)*FABS(x1(i)) - x1(i-1)*FABS(x1(i-1)));   // reciprocal × 2 (PLUTO 200-201)
real drrVr   = (Vc(VX1,k,j,i)*x1(i) - Vc(VX1,k,j,i-1)*FABS(x1(i-1)))*one_dVr;  // ≈ (1/r)∂(r v_r)/∂r
divV = D_EXPAND( drrVr, + dVyj, +ZERO_F);
tau_xx = 2.0*eta1*dVxi + (eta2 - (2.0/3.0)*eta1)*divV;               // dVxi, not drrVr (PLUTO 296)
// keep only the SELECT(...) for tau_xz; delete the overwriting line 280

// viscosity.cpp, POLAR KDIR block (line 752):
tau_yz = eta1*(dVyk + dVzj/x1(i));                                  // PLUTO 640
```
