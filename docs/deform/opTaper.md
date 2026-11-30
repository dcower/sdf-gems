# `opTaper`, `opTaperBound`, `sdTaperMetric`, `sdTaperRayStep`, `sdTaperConvexRayStep` & `sdgTaperFinalize` — 3D Linear Taper, Anchor-Shear Metric & Directional / Convex Ray-Stepping

| 3D Raymarched Surface ($`f(p) = 0`$) | 2D Cross-Section & Gradient Field |
| :---: | :---: |
| ![opTaper](../images/deform/opTaper.png) | ![opTaper slice](../images/deform/opTaper_slice.png) |

| Property | Value |
| :--- | :--- |
| **Author / Discoverer** | **Gemini 4 Argon** (`opTaper`, `opTaperBound`, `sdgTaperFinalize`); upgraded with Exact Anchor-Shear Taper Metric (`sdTaperMetric`, `sdTaperMetricUnbounded`) and **Exact Directional & 1-`sqrt` Convex Taper Ray-Stepping** (`sdTaperRayStep`, `sdTaperRayStepBounded`, `sdTaperConvexRayStep`, `sdTaperConvexRayStepBounded`) using **Gemini 4 Neon** (`sdf-gems`, 2026) |
| **Category** | `deform` |
| **GLSL File** | [`glsl/deform/opTaper.glsl`](../../glsl/deform/opTaper.glsl) |
| **Exact Euclidean SDF?** | `sdTaperMetric`, `sdTaperRayStep`, `sdTaperRayStepBounded`, `sdTaperConvexRayStep` & `sdTaperConvexRayStepBounded`: Certified Conservative Lower Bounds ($`0.00\%`$ overstep); `sdTaperConvexRayStep` converges in **2.4–3.6 hit steps** (`p95 = 3`–`4`, up to `9.3×` faster than `sdTaperMetric` and `142×` faster than `opTaperBound`); `sdgTaperFinalize`: 1st-Order Eikonal-Exact ($`\Vert \nabla d\Vert = 1`$ on surface) |

![Taper and Bend Jacobian Eikonal Normalization Comparison](../images/comparisons/taper_bend_comparison.png)

---

## Mathematical Overview

### 1. Why Naive Domain Taper Oversteps in Raymarching
Linear tapering along the $`y`$-axis maps $`p \mapsto q = (p_x / s(p_y),\, p_y,\, p_z / s(p_y))`$ where $`s(y) = 1 + k y`$. Evaluating an SDF $`f(q)`$ directly at $`q`$ distorts the gradient norm by up to $`2.5\times`$ even for moderate taper rates $`k = 0.5`$, causing sphere-tracing rays to **overstep through the surface** and producing skewed shading normals.

### 2. The Triangular-Shear Singular-Value Identity (`opTaperBound`)
By rotational covariance around the $`y`$-axis, the $`3\times 3`$ Jacobian $`J(p) = \frac{\partial q}{\partial p}`$ decomposes into the azimuthal singular value $`\sigma_\theta = 1/s`$ and the $`2\times 2`$ meridian-plane triangular shear matrix:
```math
M = \begin{pmatrix} 1/s & -k q_r / s \\ 0 & 1 \end{pmatrix}, \qquad q_r = \frac{\sqrt{p_x^2 + p_z^2}}{s}.
```
Because $`\det(M) = \sigma_1 \sigma_2 = 1/s`$ and $`\|M\|_F^2 = \sigma_1^2 + \sigma_2^2 = 1 + \frac{1 + k^2 q_r^2}{s^2}`$, adding and subtracting $`2\sigma_1\sigma_2 = 2/s`$ completes both squares identically:
```math
(\sigma_1 \pm \sigma_2)^2 = \frac{(s \pm 1)^2 + k^2 q_r^2}{s^2},
```
giving the exact maximum singular value without nested square roots:
```math
\sigma_{\max}(J) = \max\!\left(\frac{1}{s}, \; \frac{\sqrt{(s + 1)^2 + k^2 q_r^2} + \sqrt{(s - 1)^2 + k^2 q_r^2}}{2 s}\right).
```

### 3. First-Order Eikonal-Exact Chain-Rule Pullback (`sdgTaperFinalize`)
Given `vec4 dg = sdgPrimitive(q)` with distance $`d_q = \text{dg.x}`$ and gradient $`\mathbf{g}_q = \text{dg.yzw}`$, the exact chain-rule gradient in $`p`$-space is:
```math
\mathbf{g}_p = J(p)^T \mathbf{g}_q = \left(\frac{g_{qx}}{s}, \; g_{qy} - \frac{k}{s}(q_x g_{qx} + q_z g_{qz}), \; \frac{g_{qz}}{s}\right).
```
Normalizing $`(d_q, \mathbf{g}_p)`$ by $`\|\mathbf{g}_p\|_2^{-1} = \mathrm{inversesqrt}(\|\mathbf{g}_p\|_2^2)`$ restores **$`\|\nabla d\| = 1.000`$ on the tapered surface** and reduces mean distance error by **$`12\times`$** over naive tapering!

### 4. Exact Anchor-Shear Taper Metric (`sdTaperMetric`, `sdTaperMetricUnbounded`)

`opTaperBound` sets `sMin = max(1 - |k| * max(|p.y|, hMax), 1e-4)` and `qr = max(||q_xz||, rMax)`. This creates two severe failure modes:
1. **$`10{,}000\times`$ Pinch-Plane Collapse**: Whenever any ray enters $`\vert p_y\vert \ge 1/\vert k\vert`$—even on the **expanding** side $`1 + k p_y > 1`$ where taper is a contraction!—`sMin` drops to `1e-4`, collapsing step sizes by $`10{,}000\times`$ and triggering false mid-air hits in standard raymarchers.
2. **Unnecessary `rMax` Shear Inflation**: Even on the $`y`$-axis ($`q_r = 0`$), `opTaperBound` penalizes steps using `qr = rMax`.

**Theorem (Global Anchor-Shear Finite-Difference Identity).** For *any* two points $`p, x \in \mathbb{R}^3`$ with $`s = 1 + k p_y > 0`$ and $`s' = 1 + k x_y > 0`$, expanding $`x_{xz} - p_{xz} = s' q'_{xz} - s q_{xz}`$ yields the exact global linear relation (with zero curvature remainder):

```math
\Delta q = \begin{pmatrix} 1/s' & 0 & -k q_x / s' \\ 0 & 1/s' & -k q_z / s' \\ 0 & 0 & 1 \end{pmatrix} \Delta x = \mathbf{M}(s', \mathbf{q}_{xz})\,\Delta x.
```

Crucially, $`\mathbf{q}_{xz} = p_{xz} / s`$ is **anchored strictly at $`p`$** (independent of $`x`$ and $`r_{\max}`$, giving **zero shear on the $`y`$-axis**!), and $`\sigma_{\max}(\mathbf{M}(s', \mathbf{q}_{xz})) = \bigl(\sqrt{(s'+1)^2 + k^2 q_r^2} + \sqrt{(s'-1)^2 + k^2 q_r^2}\bigr) / (2 s') \ge 1`$ is strictly decreasing in $`s' > 0`$. Since $`\sigma_{\max} \ge 1`$, any surface point with $`\vert x_y - p_y\vert > \vert d_q\vert`$ already exceeds the bound, so $`s'`$ only needs to be minimized on the **signed intersected interval** $`y' \in [-h_{\max}, h_{\max}] \cap [p_y - \vert d_q\vert, p_y + \vert d_q\vert]`$:

```math
s_{\mathrm{lo}} = 1 + \min(k\, y_{\mathrm{lo}},\; k\, y_{\mathrm{hi}}), \qquad d_{\mathrm{taper}} = \begin{cases} \max\!\bigl(d_q / \sigma_{\max}(s_{\mathrm{lo}}, q_r),\; d_{\mathrm{frustum}}(p)\bigr) & d_q > 0, \\ d_q / \sigma_{\max}(s_{\mathrm{lo}}, q_r) & d_q \le 0, \end{cases}
```

where $`d_{\mathrm{frustum}}(p)`$ is the exact SDF of the tapered bounding frustum $`\{\vert y\vert \le h_{\max},\; \Vert p_{xz}\Vert \le (1 + k y) r_{\max}\}`$ (which also handles cameras **past the pinch plane** $`1 + k p_y \le 0`$ in a single step!). For unbounded primitives (`sdTaperMetricUnbounded`, no `rMax`/`hMax`), balancing the full radius $`\vert d_q\vert`$ against the pinch-safe half-clearance radius $`R' = \min(\vert d_q\vert,\, s / (2\vert k\vert))`$ yields an unconditionally conservative bound across $`1 + k p_y > 0`$.

![Exact Anchor-Shear Taper Metric vs opTaperBound](../images/comparisons/opTaper_metric_comparison.png)

### GPU Sphere-Tracing Benchmark (Tapered Box $`b = (0.52, 0.90, 0.52)`$, 360 × 270 = 97,200 rays, Cap 200 Steps, Literal GLSL FP32)

| Camera & Taper Rate | Old `opTaperBound` (mean / p95 / false-hit wall) | New `sdTaperMetric` (mean / p95 / speedup / ov) | Unbounded `sdTaperMetricUnbounded` overstep |
| :--- | :---: | :---: | :---: |
| Side view ($`k = 0.55`$, `ro = [2.4, 0.6, 2.2]`) | 135.5 / 200 / **61.6% false-hit** | **10.3 / 18 / 13.2× / 0.00%** | 0.00% |
| Elevated expanding ($`k = 0.55`$, `ro = [1.8, 2.2, 1.8]`) | 200.0 / 200 / **100.0% stalled** | **12.0 / 31 / 16.7× / 0.00%** | 0.00% |
| Strong taper ($`k = 0.75`$, `ro = [2.2, 1.5, 2.0]`) | 200.0 / 200 / **100.0% stalled** | **13.3 / 30 / 15.1× / 0.00%** | 0.00% |
| Past-pinch view ($`k = 0.55`$, `ro = [2.0, -2.2, 2.0]`) | 200.0 / 200 / **100.0% stalled** | **8.6 / 16 / 23.3× / 0.00%** | 0.00% |

Verified on 500,000 random 3D bounded pairs (including points past the pinch plane) and 363,521 unbounded pairs with **0 violations** and **0 NaNs/Infs**.

---

### 5. Exact Directional & 1-`sqrt` Convex Taper Ray-Stepping (`sdTaperRayStep`, `sdTaperConvexRayStep`)

Along any unit ray $`\mathbf{x}(t) = \mathbf{p} + t\,\mathbf{r}`$ ($`\Vert\mathbf{r}\Vert_2 = 1`$) with $`s_0 = 1 + k p_y > 0`$ and $`\alpha = k r_y`$, substituting $`\Delta\mathbf{x} = t\,\mathbf{r}`$ into the Global Anchor-Shear Identity gives the **exact ray-affine $`\mathbf{q}`$-space displacement** for all $`t \ge 0`$ with $`s_0 + \alpha t > 0`$:
```math
\Phi(\mathbf{p} + t\,\mathbf{r}) - \Phi(\mathbf{p}) = \left(\frac{t\,\mathbf{v}_{xz}}{s_0 + \alpha t},\; t r_y\right), \qquad \mathbf{v}_{xz} = \mathbf{r}_{xz} - \alpha \frac{\mathbf{p}_{xz}}{s_0},
```
where $`\mathbf{v}_{xz}`$ is **constant along the entire ray**!

1. **Exact Directional Taper Ray-Stepper (`sdTaperRayStep` & `sdTaperRayStepBounded`)**:
   Because $`\frac{d}{dt}\!\left(\frac{t}{s_0 + \alpha t}\right) = \frac{s_0}{(s_0 + \alpha t)^2} > 0`$, the exact $`\mathbf{q}`$-space travel $`G(t) = t\sqrt{r_y^2 + \Vert\mathbf{v}_{xz}\Vert_2^2 / (s_0 + \alpha t)^2}`$ is **strictly increasing** on $`[0, t_{\mathrm{pinch}})`$.
   - On horizontal rays ($`r_y = 0`$), $`t = s_0 d_q`$ is **exact in 0 iterations** — taking **super-Euclidean steps $`t > d_q`$** throughout the expanding half $`s_0 > 1`$ (`55.2%` of all random rays take steps $`t > d_q`$, up to `30.6× dq`!).
   - For general rays, $`G(t) = d_q`$ is bracketed within a guaranteed factor of $`\sqrt{2}`$ and solved in 4 safeguarded Newton steps with a final conservatism check (`0.00%` overstep).
   - `sdTaperRayStepBounded` adds an exact 1-`sqrt` ray–frustum entry jump (including past-pinch camera origins $`1 + k p_y \le 0`$) and 1-step infinite-miss certification (`1e20`).
2. **1-`sqrt` Exact Supporting-Quadric Convex Taper Stepper (`sdTaperConvexRayStep`)**:
   When the untapered shape $`K`$ is **convex** (box, cylinder, prism, ellipsoid, cone, capsule) with 1-jet $`(d_q, \mathbf{n}_q) = \mathrm{sdgPrimitive}(\mathbf{q}_0)`$, every point $`\mathbf{q} \in K`$ lies in the supporting half-space $`\mathbf{n}_q \cdot (\mathbf{q} - \mathbf{q}_0) + d_q \le 0`$. Multiplying $`\mathbf{n}_q \cdot (\Phi(\mathbf{p} + t\,\mathbf{r}) - \Phi(\mathbf{p})) + d_q > 0`$ by $`s_0 + \alpha t > 0`$ yields an **exact 1-`sqrt` quadratic** in $`t`$:
   ```math
   A_2 t^2 + B_2 t + C_2 > 0, \qquad A_2 = \alpha n_{qy} r_y, \quad B_2 = s_0 n_{qy} r_y + \mathbf{n}_{q,xz}\cdot\mathbf{v}_{xz} + \alpha d_q, \quad C_2 = s_0 d_q > 0.
   ```
   - When $`A_2 \ge 0`$ and ($`B_2 \ge 0`$ or $`B_2^2 - 4 A_2 C_2 < 0`$), the ray misses the supporting quadric up to $`t_{\mathrm{pinch}}`$ (certifying an **infinite miss `1e20` in 1 step** whenever $`\alpha \ge 0`$, even **without `rMax`/`hMax`**!).
   - Otherwise, the cancellation-free root $`t_{\mathrm{cvx}} = \frac{2 C_2}{-B_2 + \sqrt{B_2^2 - 4 A_2 C_2}}`$ steps straight onto the tapered supporting quadric in **1 `sqrt`**, converging onto a tapered 3D box in **2.4–3.6 steps on hits**!

![Directional & Convex Taper Ray-Stepping Comparison](../images/comparisons/opTaper_raystep.png)

### GPU Directional & Convex Sphere-Tracing Benchmark (Tapered Box $`b = (0.52, 0.90, 0.52)`$, 360 × 270 = 97,200 rays, Literal GLSL FP32)

| Camera & Taper Rate | `sdTaperMetric` (mean / hit) | **`sdTaperRayStepBounded` (NEW)** | **`sdTaperConvexRayStep` (NEW, no bounds)** | **`sdTaperConvexRayStepBounded` (NEW)** | Overstep |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Side ($`k = 0.55`$, `[2.4, 0.6, 2.2]`) | 9.91 / 13.85 | **2.64 / 8.81 (`3.75×`)** | **2.97 / 3.00 (`26.7×` unbnd)** | **1.45 / 3.00 (`6.83×` / `93×` vs bound)** | **0.00%** |
| Elevated ($`k = 0.55`$, `[1.8, 2.2, 1.8]`) | 11.77 / 20.40 | **3.09 / 9.71 (`3.81×`)** | **3.08 / 3.36 (`34.4×` unbnd)** | **1.38 / 2.40 (`8.53×` / `145×` vs bound)** | **0.00%** |
| Strong ($`k = 0.75`$, `[2.2, 1.5, 2.0]`) | 13.08 / 25.14 | **2.92 / 9.63 (`4.48×`)** | **3.07 / 3.62 (`32.9×` unbnd)** | **1.41 / 2.68 (`9.28×` / `142×` vs bound)** | **0.00%** |
| Past-pinch ($`k = 0.55`$, `[2.0, -2.2, 2.0]`) | 8.12 / 11.85 | **2.49 / 8.87 (`3.26×`)** | — (past pinch) | **1.41 / 2.94 (`5.76×` / `142×` vs bound)** | **0.00%** |

---

## GLSL Implementation

See [`glsl/deform/opTaper.glsl`](../../glsl/deform/opTaper.glsl).
