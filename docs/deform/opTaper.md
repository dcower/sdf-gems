# `opTaper`, `opTaperBound`, `sdTaperMetric` & `sdgTaperFinalize` — 3D Linear Taper & Exact Anchor-Shear Metric

| 3D Raymarched Surface ($`f(p) = 0`$) | 2D Cross-Section & Gradient Field |
| :---: | :---: |
| ![opTaper](../images/deform/opTaper.png) | ![opTaper slice](../images/deform/opTaper_slice.png) |

| Property | Value |
| :--- | :--- |
| **Author / Discoverer** | **Gemini 4 Argon** (`opTaper`, `opTaperBound`, `sdgTaperFinalize`); upgraded with Exact Anchor-Shear Taper Metric (`sdTaperMetric`, `sdTaperMetricUnbounded`) using **Gemini 4 Neon** (`sdf-gems`, 2026) |
| **Source** | [https://github.com/dcower/sdf-gems](https://github.com/dcower/sdf-gems) |
| **Category** | `deform` |
| **GLSL File** | [`glsl/deform/opTaper.glsl`](../../glsl/deform/opTaper.glsl) |
| **Exact Euclidean SDF?** | `sdTaperMetric` & `sdTaperMetricUnbounded`: Certified Conservative Distance Lower Bounds ($`0.00\%`$ raymarch overstep; eliminate `opTaperBound`'s $`10{,}000\times`$ pinch-plane collapse at $`\vert p_y\vert \ge 1/\vert k\vert`$ and `rMax` shear inflation); `sdgTaperFinalize`: 1st-Order Eikonal-Exact ($`\Vert \nabla d\Vert = 1`$ on surface) |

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

## GLSL Implementation

See [`glsl/deform/opTaper.glsl`](../../glsl/deform/opTaper.glsl).
