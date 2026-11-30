# `sminCubicGeom`, `sminCatalan2` & `sminCatalan3` — Corner-Local $`C^2`$ & $`C^3`$ Smooth Minimums

![2D SDF Preview](../images/booleans/sminCubicGeom.png)

- **GLSL Implementation**: [`sminCubicGeom.glsl`](../../glsl/booleans/sminCubicGeom.glsl)
- **Category**: `booleans`
- **Status**: **Corner-Local, Strictly 1-Lipschitz ($`\perp`$), $`C^2`$ & $`C^3`$ Smooth Minimums** (`sminCubicGeom` $`\ell_3`$ Lamé fillet discovered using **Gemini 4 Argon**; 0-`sqrt`, 0-`pow`, branchless Catalan rational corner-local fillets `sminCatalan2`, `sminCatalan3`, blends & Binomial-Catalan 3D gradients discovered using **Gemini 4 Neon**, `sdf-gems`, 2026)

---

## 1. Summary & The 5-Property Smooth-Minimum Problem

In his classification of smooth-minimum functions ([`smin`](https://iquilezles.org/articles/smin/)), Inigo Quilez evaluates operators by **Rigidity**, **Locality**, **Conservativeness**, **Associativity**, and **$`C^2`$ / $`G^2`$ Curvature Continuity**:

1. **CD Polynomial Smooth Minimums (`sminCubic`, `sminQuartic`)**: Achieve $`C^2`$ ($`G^2`$ curvature continuity, preventing specular reflection seams), but **fail Locality**—their blend zone $`|a - b| < 6k`$ extends to $`\pm\infty`$ along the Voronoi medial bisector $`a = b`$, underestimating distance by $`1 - 1/\sqrt{2} = 29.3\%`$ infinitely far from the surface—and **fail Associativity**.
2. **Geometrical Circular Smooth Minimum (`sminCircularGeom`, $`\ell_2`$ quarter-circle)**: Achieves Rigidity, strict Corner-Locality ($`a < R, b < R`$), Conservativeness ($`\perp`$), and Associativity, but **fails $`C^2`$ / $`G^2`$ Curvature Continuity**: because $`\sqrt{u_x^2 + u_y^2} = u_y + \frac{u_x^2}{2u_y} + O(u_x^4)`$ near $`u_x = 0`$, the second derivative $`\frac{\partial^2 f}{\partial a^2}`$ jumps discontinuously from $`0`$ to $`-1/u_y`$ across the seam $`a = R`$ and $`b = R`$, producing visible Mach-band creases in specular reflections.

![sminCubicGeom Comparison](../images/comparisons/smin_cubic_geom_comparison.png)

---

## 2. Mathematical Derivation ($`\ell_3`$ Lamé Corner Fillet)

Set the corner support radius $`R = \frac{k}{1 - 2^{-1/3}} \approx 4.84732210\,k`$ (normalized so that at $`a = b = k`$, the zero-level surface passes through $`(k, k)`$), and define $`u = \max(R - (a, b), 0)`$:
```math
\mathrm{sminCubicGeom}(a, b, k) = \max\big(R, \min(a, b)\big) - \big(u_x^3 + u_y^3\big)^{1/3}.
```

### Proof of the 5 Simultaneous Properties
1. **Strict Corner-Locality & Rigidity (`1.11e-16` error)**:
   Whenever $`a \ge R`$ or $`b \ge R`$, at least one component of $`u`$ is $`0`$, so $`(u_x^3 + u_y^3)^{1/3} = \max(u_x, u_y) = R - \min(a, b)`$ and $`\mathrm{sminCubicGeom}(a, b, k) \equiv \min(a, b)`$ identically.
2. **$`C^2`$ ($`G^2`$ Curvature Continuity) at $`a = R, b = R`$ and $`C^\infty`$ across $`a = b`$**:
   Expanding near $`u_x \to 0^+`$ ($`a \to R^-`$) for $`u_y > 0`$:
   $`\displaystyle (u_x^3 + u_y^3)^{1/3} = u_y\left(1 + \frac{u_x^3}{u_y^3}\right)^{1/3} = u_y + \frac{u_x^3}{3u_y^2} - \frac{u_x^6}{9u_y^5} + \cdots`$
   Both the linear ($`u_x`$) and quadratic ($`u_x^2`$) terms vanish identically. Consequently, the gradient $`\nabla f`$ and the full Hessian $`\nabla^2 f`$ match $`\min(a, b)`$ continuously across $`a = R`$ and $`b = R`$ with **zero curvature jump**, while $`(u_x^3 + u_y^3)^{1/3}`$ is $`C^\infty`$-smooth across the diagonal $`a = b < R`$.
3. **Hölder Conservativeness Theorem ($`\|\nabla f\|_2 \in [2^{-1/6}, 1]`$)**:
   For orthogonal SDFs ($`\nabla a \perp \nabla b`$, $`\|\nabla a\|_2 = \|\nabla b\|_2 = 1`$), the gradient inside the corner $`a < R, b < R`$ is:
   $`\displaystyle \nabla f = \frac{u_x^2\,\nabla a + u_y^2\,\nabla b}{(u_x^3 + u_y^3)^{2/3}}, \qquad \|\nabla f\|_2 = \frac{(u_x^4 + u_y^4)^{1/2}}{(u_x^3 + u_y^3)^{2/3}} = \left(\frac{\|u\|_4}{\|u\|_3}\right)^2.`$
   By the $`\ell_p`$ norm inequality $`\|u\|_4 \le \|u\|_3 \le 2^{1/12}\|u\|_4`$ on $`\mathbb{R}^2`$:
   $`\displaystyle 2^{-1/6} \approx 0.8908987 \le \|\nabla f\|_2 \le 1.0000000 \quad \forall (a, b) \in \mathbb{R}^2.`$
   Thus `sminCubicGeom` is **100% conservative** (zero raymarching overstep for $`\nabla a \perp \nabla b`$) and reduces maximum Eikonal deviation by **$`2.7\times`$** compared to `sminCubic` ($`10.9\%`$ vs. $`29.3\%`$, confined strictly to $`[0, R]^2`$).
4. **Exact 3-Way Associativity (`4.44e-16` error)**:
   Because $`\big((u_x^3 + u_y^3) + u_z^3\big)^{1/3} = (u_x^3 + u_y^3 + u_z^3)^{1/3}`$, chaining `sminCubicGeom(a, sminCubicGeom(b, c, k), k)` is completely order-independent at 3-way junctions.

---

## 3. Property & Numerical Benchmark Comparison

| Smooth Minimum | Transcendentals | Corner-Local? | Conservative ($`\perp`$)? | Min $`\Vert \nabla f\Vert _2`$ ($`\perp`$) | Max Eikonal Err | Boundary / Diagonal Smoothness |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`sminQuadratic`** | 0 | No ($`\infty`$ strip) | Yes | `0.7071` | `-29.3%` | $`C^1`$ / $`C^\infty`$ |
| **`sminCubic`** | 0 | No ($`\infty`$ strip) | Yes | `0.7071` | `-29.3%` | $`C^2`$ / $`C^2`$ (cusp) |
| **`sminCircularGeom` ($`\ell_2`$)** | 1 `sqrt` | Yes ($`R = 3.41k`$) | Yes | `1.0000` | `0.0%` | $`C^1`$ (Mach band) / $`C^\infty`$ |
| **`sminCubicGeom` ($`\ell_3`$)** | 1 `pow` | Yes ($`R = 4.85k`$) | Yes | `0.8909` | `-10.9%` | $`C^2`$ / $`C^\infty`$ (associative) |
| **`sminCatalan2` (New)** | **0 `pow`, 0 `sqrt`** | **Yes ($`R = 3.67k`$)** | **Yes (0% overstep)** | **`0.9723`** | **`-2.77%` (`3.94x` tighter)** | **$`C^2`$ ($`G^2`$) / $`C^\infty`$** |
| **`sminCatalan3` (New)** | **0 `pow`, 0 `sqrt`** | **Yes ($`R = 4.20k`$)** | **Yes (0% overstep)** | **`0.9281`** | **`-7.19%` (`1.52x` tighter)** | **$`C^3`$ ($`G^3`$ Class-A) / $`C^\infty`$** |

---

## 4. Zero-`pow`, Zero-`sqrt` Catalan Rational Corner-Local Theorem (`sminCatalan2` & `sminCatalan3`)

![Catalan Rational Smooth Minimum Comparison](../images/comparisons/sminCubicGeom_catalan.png)

While `sminCubicGeom` achieves 3-way associativity via the $`\ell_3`$ norm, it requires an expensive transcendental `pow(s, 1.0/3.0)` and still drops to $`\Vert\nabla f\Vert_2 = 0.8909`$ along the corner bisector.

Rewriting $`\max(u, v)`$ symmetrically in terms of $`s = u + v`$ and the dimensionless product $`w = \frac{uv}{s^2} \in [0, \frac{1}{4}]`$ exposes the **Catalan generating series**:
```math
\max(u, v) = s\!\left(1 - \frac{1 - \sqrt{1 - 4w}}{2}\right) = s\!\left(1 - \sum_{m=1}^{\infty} C_{m-1} w^m\right) = s\!\left(1 - w - w^2 - 2w^3 - 5w^4 - \cdots\right).
```
Truncating this positive series at order $`n`$ produces a **branchless, 0-`sqrt`, 0-`pow`, strictly convex** corner-local smooth minimum $`f_n(a,b) = \max(R_n, \min(a,b)) - g_n(u,v)`$ with $`u = \max(R_n - a, 0)`$, $`v = \max(R_n - b, 0)`$:

1. **$`C^2 / G^2`$ Catalan-2 Smooth Minimum (`sminCatalan2`, $`R_2 = \frac{11}{3}k`$ so $`f_2(k,k) = 0`$):**
   $`\displaystyle g_2(u, v) = s(1 - w - w^2).`$
   Setting $`t = u/v \in [0, 1]`$ gives $`G_2(t) = 1 + \frac{t^3(2+t)}{(1+t)^3}`$ and $`G_2''(t) = \frac{12t}{(1+t)^5} \ge 0`$ (strictly convex, exact $`C^2/G^2`$ zero curvature jump at $`a=R_2, b=R_2`$, $`C^\infty`$ across $`a=b`$). Its orthogonal Eikonal deficit satisfies the exact positive algebraic identity:
   $`\displaystyle 1 - \|\nabla g_2\|_2^2 = \frac{2t^3(4 - t + 4t^2)}{(1+t)^8} \ge 0 \implies \|\nabla f_2\|_2 \in \left[\frac{11\sqrt{2}}{16}, 1\right] \approx [0.9723, 1.0000].`$
   This cuts maximum Eikonal error to **`2.77%`** (**$`3.94\times`$ tighter than `sminCubicGeom`** and **$`10.6\times`$ tighter than IQ's `sminCubic`**) with **0 `pow` and 0 `sqrt`**.
2. **$`C^3 / G^3`$ Class-A Catalan-3 Smooth Minimum (`sminCatalan3`, $`R_3 = \frac{21}{5}k = 4.2k`$):**
   $`\displaystyle g_3(u, v) = s(1 - w - w^2 - 2w^3).`$
   Here $`G_3(t) = 1 + \frac{t^4(5 + 4t + t^2)}{(1+t)^5}`$ and $`G_3''(t) = \frac{60t^2}{(1+t)^7} \ge 0`$ (both curvature and curvature-derivative vanish continuously at the seam!). Its exact Eikonal deficit has all strictly positive coefficients:
   $`\displaystyle 1 - \|\nabla g_3\|_2^2 = \frac{2t^4(15 + 96t + 62t^2 + 96t^3 + 15t^4)}{(1+t)^{12}} \ge 0 \implies \|\nabla f_3\|_2 \in \left[\frac{21\sqrt{2}}{32}, 1\right] \approx [0.9281, 1.0000].`$
3. **Binomial-Catalan Exact 3D Gradient & Material Blend Identity (0 `sqrt`, 0 `pow`):**
   Writing $`\alpha = u/s`$ and $`\beta = v/s`$, the exact partial derivatives of $`g_n`$ simplify to compact Bernstein polynomials:
   $`\displaystyle w_a^{(2)} = \alpha^2(1 + 2\beta + 3\beta^2), \qquad w_a^{(3)} = \alpha^3(1 + 3\beta + 6\beta^2 + 10\beta^3),`$
   giving `sdgSmoothCatalan2` / `sdgSmoothCatalan3` ($`\nabla f = w_a \nabla a + w_b \nabla b`$) and smooth material blend weights `sminCatalan2Blend` / `sminCatalan3Blend` ($`m = \frac{w_b}{w_a + w_b} \in [0, 1]`$).

### GPU FP32 Verification (`N = 200,000` random pairs, $`k = 0.25`$)
- **`NaN`/`Inf` count**: `0` (including degenerate $`k = 0`$ guard and $`s = 0`$ exterior).
- **Overstep rate ($`\Vert\nabla f\Vert_2 > 1 + 10^{-5}`$)**: **`0.0000%`** for both `sminCatalan2` (`[0.972272, 1.000000]`) and `sminCatalan3` (`[0.928077, 1.000000]`).
- **Strict corner-locality residual outside $`R_n`$**: `5.96e-8` (`sminCatalan2`), `1.19e-7` (`sminCatalan3`).

---

## 5. GLSL Implementation

```glsl
// 0-sqrt, 0-pow, branchless C2/G2 corner-local smooth minimum (||grad|| in [0.9723, 1.0])
float sminCatalan2(float a, float b, float k) {
    if (k <= 0.0) return min(a, b);
    float R = k * (11.0 / 3.0);
    vec2  u = max(R - vec2(a, b), 0.0);
    float s = u.x + u.y;
    float w = (s > 0.0) ? (u.x * u.y) / (s * s) : 0.0;
    return max(R, min(a, b)) - s * (1.0 - w - w * w);
}

// 0-sqrt, 0-pow, branchless C3/G3 Class-A corner-local smooth minimum (||grad|| in [0.9281, 1.0])
float sminCatalan3(float a, float b, float k) {
    if (k <= 0.0) return min(a, b);
    float R = k * 4.2;
    vec2  u = max(R - vec2(a, b), 0.0);
    float s = u.x + u.y;
    float w = (s > 0.0) ? (u.x * u.y) / (s * s) : 0.0;
    return max(R, min(a, b)) - s * (1.0 - w * (1.0 + w * (1.0 + 2.0 * w)));
}
```
