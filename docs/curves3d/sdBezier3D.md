# `sdBezier3D`, `udBezier3D`, `sdgBezier3D`, `sdBezierTapered3D` & `sdgBezierTapered3D` — Exact 3D Quadratic Bézier Capsule & Tapered Cone-Envelope SDF

![sdBezier3D Preview](../images/curves3d/sdBezier3D.png)

- **GLSL Implementation**: [`glsl/curves3d/sdBezier3D.glsl`](../../glsl/curves3d/sdBezier3D.glsl)
- **Author / Discoverer**: Constant-radius `sdBezier3D` / `sdgBezier3D` discovered using **Gemini 4 Argon**; exact Euclidean tapered variable-radius cone-envelope `sdBezierTapered3D`, `sdgBezierTapered3D`, `sdBezierTapered2D` & `sdgBezierTapered2D` discovered using **Gemini 4 Neon** (`sdf-gems`, 2026)

## Overview

Any three control points $`A, B, C \in \mathbb{R}^3`$ define a 3D Quadratic Bézier curve:
```math
P(t) = (1 - t)^2 A + 2(1 - t)t B + t^2 C = A + 2at + bt^2, \qquad t \in [0, 1],
```
where $`a = B - A \in \mathbb{R}^3`$ and $`b = A - 2B + C \in \mathbb{R}^3`$. Because the squared 3D Euclidean distance $`D(t) = \|P(t) - \text{pos}\|_2^2 = \|d + 2at + bt^2\|_2^2`$ ($`d = A - \text{pos}`$) decomposes orthogonally into the affine plane spanned by $`a`$ and $`b`$ plus the constant perpendicular distance squared $`\|\text{pos}_\perp\|_2^2`$, its stationarity condition in $`\mathbb{R}^3`$:
```math
\frac{1}{4} D'(t) = (a + bt) \cdot (d + 2at + bt^2) = 0
```
has the **exact same depressed cubic structure** as in 2D, using 3D dot products $`\langle b, b \rangle, \langle a, b \rangle, \langle a, a \rangle, \langle d, b \rangle, \langle d, a \rangle`$ without ever constructing an explicit 3D orthonormal frame!

Furthermore, in the 3-real-root regime ($`h = q^2 + 4p^3 < 0`$), the middle root $`t_z = (n - m)z - k_x`$ remains a local maximum of $`D(t)`$ in $`\mathbb{R}^3`$ and can never be the closest point, so only the two outer roots $`t_x, t_y`$ need to be tested.

---

## Key Properties

![Quadratic Bezier Comparison](../images/comparisons/bezier_comparison.png)

1. **Exact 3D Euclidean Distance & Analytical Unit Gradient (`sdgBezier3D`)**:
   Once the optimal parameter $`t^* \in [0, 1]`$ is found, the closest point on the 3D spine is $`P(t^*) = A + (2a + bt^*)t^*`$, the offset vector is $`\mathbf{q} = \text{pos} - P(t^*) = -(d + (2a + bt^*)t^*)`$, and the exact 3D capsule SDF and unit normal are:
   $`\displaystyle d_{\text{3D}}(\text{pos}) = \|\mathbf{q}\|_2 - r, \qquad \nabla d_{\text{3D}}(\text{pos}) = \frac{\mathbf{q}}{\|\mathbf{q}\|_2},`$
   requiring **zero extra cube roots or `sqrt`s** beyond `length(q)`.
2. **Collinear-Safe & Dual-Regime Cancellation-Free 1-`cbrt` Solver**:
   Inherits both the unscaled cubic Newton solver for collinear/near-collinear 3D segments ($`\|b\|_2^2 \le 10^{-3}\|a\|_2^2`$, smoothly reducing to an exact 3D capsule `sdCapsule(pos, A, C, r)` when $`B = \frac{1}{2}(A + C)`$) and the dual-regime cancellation-free 1-`cbrt` Cardano formula for $`h \ge 0`$.

---

## Exact Euclidean Tapered / Variable-Radius Quadratic Bézier (`sdBezierTapered3D` & `sdgBezierTapered3D`)

![Tapered Quadratic Bezier Comparison](../images/comparisons/sdBezier3D_tapered.png)

A linearly tapered quadratic Bézier stroke (used for hair, tendrils, branches, horns, calligraphy, and variable-width vector paths) is the swept union of balls $`\bigcup_{t \in [0, 1]} \overline{B}(P(t), r(t))`$ with $`r(t) = r_0 + \Delta r \, t`$ ($`\Delta r = r_1 - r_0`$). Its **exact Euclidean SDF** is:
```math
d(\mathbf{p}) = \min_{t \in [0, 1]} f(t), \qquad f(t) = \Vert P(t) - \mathbf{p}\Vert_2 - (r_0 + \Delta r \, t).
```

The common Shadertoy shortcut — projecting onto the centerline $`t_c = \arg\min_t \Vert P(t) - \mathbf{p}\Vert_2`$ and returning $`\Vert P(t_c) - \mathbf{p}\Vert_2 - \mathrm{mix}(r_0, r_1, t_c)`$ — fails in two severe ways:
1. It **strictly overestimates** $`d(\mathbf{p})`$ across `71%` of space (since $`t_c`$ ignores the cone tilt $`\sin\theta = \Delta r / \Vert P'(t)\Vert_2`$).
2. Across the parabola's medial cut-locus, $`t_c`$ jumps discontinuously while $`r(t_c)`$ jumps by $`\Delta r\,\Delta t_c`$, tearing the distance field open with a massive gradient spike ($`\Vert\nabla d\Vert > 100`$).

### Theorem: Symmetry-Vertex Unimodal Splitting, Curvature-Sign Oracle & Smooth-Cone Newton

Let $`\mathbf{q}(t) = P(t) - \mathbf{p} = \mathbf{d} + 2\mathbf{a} t + \mathbf{b} t^2`$, $`D(t) = \Vert\mathbf{q}(t)\Vert_2`$, and $`t_{\mathrm{sym}} = -\frac{\mathbf{a}\cdot\mathbf{b}}{\Vert\mathbf{b}\Vert_2^2}`$ be the parabola's symmetry vertex.

1. **Taper-Invariant Curvature**: Because $`r(t)`$ is linear, $`f''(t) \equiv D''(t)`$ is completely independent of $`r_0, r_1`$.
2. **At Most Two Valleys**: Every level-set equation $`\Vert P(t) - \mathbf{p}\Vert_2^2 = (r(t) + c)^2`$ is a **quartic** in $`t`$, so $`f(t)`$ has at most **2** local minima on $`\mathbb{R}`$.
3. **Symmetry-Vertex Separation**: In canonical parabola coordinates $`P(u) = (u, u^2, 0)`$, the vertex curvature numerator is $`N(0) = (1 - 2y)(y^2 + z^2) - 2y x^2`$. Whenever a concave hump ($`D''(t) < 0`$) exists anywhere on $`\mathbb{R}`$, it strictly contains $`t_{\mathrm{sym}}`$. Splitting $`[0, 1]`$ at $`t_{\mathrm{mid}} = \mathrm{clamp}(t_{\mathrm{sym}}, 0, 1)`$ yields two halves $`I_L = [0, t_{\mathrm{mid}}]`$ and $`I_R = [t_{\mathrm{mid}}, 1]`$, each having at most **one** local minimum and a **100% exact Curvature-Sign Oracle** (using $`g(t) = \mathbf{q}\cdot\mathbf{q}' - \Delta r\, D`$ and $`c(t) = \Vert\mathbf{q}'\Vert^2 + 2\mathbf{q}\cdot\mathbf{b} - (\mathbf{q}\cdot\mathbf{q}')^2/\Vert\mathbf{q}\Vert^2`$):
   - **Left half $`[0, t_{\mathrm{mid}}]`$**: $`(g(t) < 0 \land c(t) > 0) \implies t < t_L^*`$, else $`t > t_L^*`$.
   - **Right half $`[t_{\mathrm{mid}}, 1]`$**: $`(g(t) > 0 \land c(t) > 0) \implies t > t_R^*`$, else $`t < t_R^*`$.
4. **V-Cusp-Regularized Smooth-Cone Newton (0 `cbrt`, 0 `acos`, 0 coarse grid)**:
   Solving the smooth cone residual $`g(t) = D(t)\,f'(t) = \mathbf{q}\cdot\mathbf{q}' - \Delta r\, D = 0`$ with derivative $`g'(t) = \Vert\mathbf{q}'\Vert^2 + 2\mathbf{q}\cdot\mathbf{b} - \Delta r\,(\mathbf{q}\cdot\mathbf{q}')/D`$ eliminates the $`0/0`$ V-cusp singularity of $`f'/f''`$ when $`\mathbf{p}`$ lies near the curve spine. By the Envelope Theorem, the exact unit 3D gradient at the winning $`t^* \in [0, 1]`$ is simply $`\nabla d = -\mathbf{q}(t^*)/\Vert\mathbf{q}(t^*)\Vert_2`$ (`0` extra cost).

### GPU FP32 Verification (`N = 50,000` random 3D points, curved tapered horn $`r_0 = 0.04 \to r_1 = 0.42`$)

| Method | Max Error vs Brute-Force FP64 | Mean Error | Overstep Rate ($`> 10^{-4}`$) | $`\Vert\nabla d\Vert_2`$ Range |
| :--- | :---: | :---: | :---: | :---: |
| **Naive Centerline Hack (`mix(r0, r1, t*)`)** | `3.80e-1` | `1.40e-2` | **71.08% FAIL** | `[0.13, 115.11]` (medial tear!) |
| **`sdBezierTapered3D` / `sdgBezierTapered3D` (New)** | **`4.09e-7`** (`930,000×` lower!) | **`5.13e-8`** | **`0.0000%`** | **`[1.000000, 1.000000]`** |

---

## GLSL Implementation

See [`glsl/curves3d/sdBezier3D.glsl`](../../glsl/curves3d/sdBezier3D.glsl) (includes both 3D `sdBezierTapered3D` / `sdgBezierTapered3D` and 2D `sdBezierTapered2D` / `sdgBezierTapered2D`).
