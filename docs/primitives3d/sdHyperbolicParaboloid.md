# `sdHyperbolicParaboloid`, `sdHyperboloid1Sheet` & `sdHyperboloid2Sheet` — Exact Concave-Secular Halley & Co-Normal Quadrics

![3D Preview](../images/primitives3d/sdHyperbolicParaboloid.png)
*Bounded Pringle Chip (Saddle Shell)*

![2D Slice](../images/primitives3d/sdHyperbolicParaboloid_slice.png)
*2D Slice*

- **Category**: `primitives3d`
- **GLSL File**: [`glsl/primitives3d/sdHyperbolicParaboloid.glsl`](../../glsl/primitives3d/sdHyperbolicParaboloid.glsl)
- **Attribution**: **Gemini 4 Argon** (initial pole-cleared secular design), **Gemini 3.1 Pro** (initial implementation); upgraded with **0-`pow` 4-Step Concave-Secular Co-Normal Halley Hyperboloids** (replacing 24-step bisection), **`sdgHyperboloid2Sheet`**, and **1-`cbrt` Conjugate-Rationalized Co-Normal Saddle** using **Gemini 4 Neon** (`sdf-gems`, 2026)
- **Exactness**: **Yes** ($`\Vert\nabla d\Vert = 1`$, `4.56e-7`–`7.17e-7` max GPU FP32 error, `0` NaNs)

---

## Overview & Motivation

The hyperbolic paraboloid $`S = \{(x, y, z) \in \mathbb{R}^3 : z = \frac{x^2 - y^2}{2a}\}`$ (saddle roof / Pringle chip) and the hyperboloids of one sheet ($`\frac{x^2+y^2}{a^2} - \frac{z^2}{c^2} = 1`$, cooling towers / doubly-ruled shells) and two sheets ($`\frac{z^2}{c^2} - \frac{x^2+y^2}{a^2} = 1`$) are classical non-compact quadrics whose naive algebraic gradient approximations exhibit over `80%` distance error and severe sphere-tracing overstep.

Previously, `sdHyperboloid1Sheet` / `sdHyperboloid2Sheet` relied on a **24-iteration bisection loop** (with `1.13e-4`–`2.58e-4` max FP32 error near the evolute cusp and no `sdgHyperboloid2Sheet` gradient), while `sdHyperbolicParaboloid` used a 2-`cbrt` Cardano helper with `p > 0` cancellation and unclamped `acos`.

![Concave-Secular Co-Normal Halley Quadrics Comparison](../images/comparisons/sdHyperbolicParaboloid_halley.png)

---

## Mathematical Derivation

### 1. Globally Monotone Concave-Secular Halley + Stationary Co-Normal Hyperboloids (0 `pow`, 0 trig, 4 steps)

In cylindrical coordinates $`(\rho, |z|)`$, both the 1-sheet and 2-sheet hyperboloids reduce to the 2D hyperbola $`\frac{x^2}{a^2} - \frac{y^2}{c^2} = 1`$ ($`x_0, y_0 \ge 0`$). Writing the footpoint as $`(s, \frac{c}{a}\sqrt{s^2 - a^2})`$ with $`s_0 = \frac{a^2 x_0}{a^2 + c^2}`$ and $`\gamma = \frac{a c y_0}{a^2 + c^2}`$, the normal equation becomes:
```math
g(s) = \sqrt{s^2 - a^2} - \frac{\gamma s}{s - s_0} = 0, \qquad s \in \big(\max(a, s_0),\; \infty\big).
```
1. **Alternating-Sign Global Monotone Concavity**: On the entire domain $`s > \max(a, s_0)`$:
   ```math
   g'(s) = \frac{s}{\sqrt{s^2 - a^2}} + \frac{\gamma s_0}{(s - s_0)^2} > 0, \qquad
   g''(s) = -\frac{a^2}{(s^2 - a^2)^{3/2}} - \frac{2\gamma s_0}{(s - s_0)^3} < 0, \qquad
   g'''(s) > 0.
   ```
2. **Certified 0-`pow` Pole-Clearing Lower Bound**: At the exact root $`s^*`$, $`\frac{s^*}{\sqrt{s^{*2}-a^2}} > 1 \implies s^* > s_0 + \gamma`$ and $`\frac{s^*}{s^* - s_0} \ge 1 \implies s^* \ge \sqrt{a^2 + \gamma^2}`$, so:
   ```math
   s_{\mathrm{lo}} = \max\!\left(s_0 + \gamma,\; \sqrt{a^2 + \gamma^2}\right) \le s^*
   ```
   strictly clears both singularities ($`s = a`$ and $`s = s_0`$) for every $`\gamma > 0`$. Because $`g' > 0, g'' < 0, g''' > 0`$, **4 safeguarded Halley steps** converge cubically and monotonically to `1e-10` without ever crossing a pole (`6×` fewer iterations than 24-step bisection, `0 pow`, `0 trig`).
3. **Stationary Co-Normal Projection**: Letting $`u = \sqrt{s^2 - a^2}`$, the exact outward unit normal is $`\mathbf{n}_{2\mathrm{D}} = \frac{(c s,\; -a u)}{\sqrt{c^2 s^2 + a^2 u^2}}`$, yielding an automatically signed, branch-free distance with quadratic error suppression ($`O(\delta s^2)`$):
   ```math
   d = \frac{c s x_0 - a u y_0 - a^2 c}{\sqrt{c^2 s^2 + a^2 u^2}},
   ```
   powering `sdHyperboloid1Sheet`, `sdgHyperboloid1Sheet`, `sdHyperboloid2Sheet`, and the newly added **`sdgHyperboloid2Sheet`** with zero `if (d > 1e-6)` surface-normal discontinuity.

### 2. 1-`cbrt` Conjugate-Rationalized & Co-Normal Hyperbolic Paraboloid (Saddle)

Folding by $`(x, y, z) \mapsto (y, x, -z)`$ ensures $`2a z_0 - x_0^2 + y_0^2 \ge 0`$ and clears the focal-parabola pole via $`s = x_f \ge x_0`$:
```math
H(s) = s^3 - \left[2a(z_0 - a) + \left(\frac{s y_0}{2s - x_0}\right)^2\right] s - 2 a^2 x_0 = 0.
```
Upgrades over the previous implementation:
- **1-`cbrt` Dual-Regime Conjugate-Rationalized Focal Cubic**: `sdf_internal_solveDepressedCubic` cuts `pow(..., 1/3)` from 2 down to 1, applies $`-q / (s^2 + p/3 + v^2)`$ for $`p > 0`$ to eliminate catastrophic cancellation, and guards `acos(clamp(..., -1.0, 1.0))` against FP32 `NaN`.
- **Stationary Co-Normal Projection**: Uses the exact unit normal $`\mathbf{n} = (-x_f, y_f, a)/\sqrt{x_f^2 + y_f^2 + a^2}`$ and $`d = (\mathbf{p}_0 - \mathbf{x}_f)\cdot\mathbf{n}`$ to eliminate the `d > 1e-6` gradient branch and drop max FP32 error by **`80×`**.

---

## GPU FP32 Verification (`N = 50,000` points including evolute cusps & focal planes, $`a = 0.7, c = 1.1`$)

| Function | Iterations | Transcendentals | Max FP32 Error vs FP64 GT | `p99.9` Error | $`\Vert\nabla d\Vert_2`$ | NaN / Inf |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Old `sdHyperboloid1Sheet` (bisection) | 24 | 0 `pow` | `1.13e-4` | `4.69e-6` | — | 0 |
| **New `sdHyperboloid1Sheet` / `sdg`** | **4 (`6×` fewer)** | **0 `pow`, 0 trig** | **`7.17e-7` (`158×` lower)** | **`5.36e-7`** | **`1.000000`** | **0** |
| **New `sdHyperboloid2Sheet` / `sdg`** | **4 (`6×` fewer)** | **0 `pow`, 0 trig** | **`6.93e-7`** | **`5.10e-7`** | **`1.000000`** | **0** |
| **New `sdHyperbolicParaboloid` / `sdg`** | 4 | **1 `cbrt`** (down from 2) | **`4.56e-7` (`80×` lower)** | **`3.07e-7`** | **`1.000000`** | **0** |

---

## GLSL Implementation

See [`glsl/primitives3d/sdHyperbolicParaboloid.glsl`](../../glsl/primitives3d/sdHyperbolicParaboloid.glsl).
