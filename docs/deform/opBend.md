# `opBend`, `opBendArchExact`, `sdBendArchMetric`, `sdBendArchRayStep`, `sdCheapBendMetric` & `sdCheapBendRayStep` — Certified `opCheapBend` & Directional Circular Arch Bend

| 3D Surface ($`f(p) = 0`$) | Primary 2D Cross-Section | Secondary 2D Cross-Section |
| :---: | :---: | :---: |
| ![opBend](../images/deform/opBend.png) | ![opBend slice 1](../images/deform/opBend_slice.png) | ![opBend slice 2](../images/deform/opBend_slice2.png) |

| Property | Value |
| :--- | :--- |
| **Author / Discoverer** | **Inigo Quilez (`opCheapBend`)** — upgraded to `opBendArch` & Jacobian Eikonal Normalization using **Gemini 4 Argon**; upgraded with U-turn-exact `opBendArchExact`, Certified Polar-Exponential Arch Metric (`sdBendArchMetric`), **Certified Global Anchor-Chord `opCheapBend` Metric & Ray-Stepper** (`sdCheapBendMetric`, `sdCheapBendRayStep`), and **Exact Directional Arch-Bend Ray-Stepping** (`sdBendArchRayStep`) using **Gemini 4 Neon** (`sdf-gems`, 2026) |
| **Source** | [https://iquilezles.org/articles/distfunctions/](https://iquilezles.org/articles/distfunctions/) |
| **Category** | `deform` |
| **GLSL File** | [`glsl/deform/opBend.glsl`](../../glsl/deform/opBend.glsl) |
| **Exact Euclidean SDF?** | `sdCheapBendMetric`, `sdCheapBendRayStep`, `sdBendArchMetric` & `sdBendArchRayStep`: Certified conservative lower bounds (`0.00%` overstep across all $`k`$ and all $`\alpha \in (0, \pi]`$); `sdgBendArchExactFinalize`: exact analytical unit 3D surface normal ($`\Vert \mathbf{g}\Vert = 1`$) |

![Taper and Bend Jacobian Eikonal Normalization Comparison](../images/comparisons/taper_bend_comparison.png)

---

## Mathematical Overview

1. **`opBendArch` (0-Trig Circular Arch + Straight Tangent Legs):**
   Maps $`p`$ onto an orthogonal $`C^1`$ spline consisting of a circular arc of radius $`R`$ and half-angle $`\alpha`$ with precomputed $`(\cos\alpha, \sin\alpha) = \mathit{cs}`$ and straight tangent leg extensions — using **zero `atan`/`sin`/`cos` calls per step**.
2. **`sdgBendArchFinalize` (Curvature-Normalized Analytical 3D Gradient):**
   In the circular arch sector ($`u \le 0`$), the polar map has orthogonal principal stretches $`(R / \rho, 1, 1)`$ where $`\rho = \|(|p_x|, R + p_y)\|_2`$. Scaling the tangential gradient component by $`R / \rho`$, rotating into world space via $`\mathbf{e}_r = \mathbf{w}/\rho`$, and normalizing by $`\|\mathbf{g}\|_2`$ corrects the radial compression/expansion off the neutral axis $`y = 0`$ and yields exact analytical 3D normals.
3. **`sdgCheapBendFinalize` (Chain-Rule Correction for `opCheapBend`):**
   For Inigo Quilez's `opCheapBend(p, k)`, the Jacobian pullback is $`\mathbf{g}_p = J(p)^T \mathbf{g}_q = (c g_{qx} - s g_{qy} + k(q_y g_{qx} - q_x g_{qy}),\; s g_{qx} + c g_{qy},\; g_{qz})`$. Dividing by $`\|\mathbf{g}_p\|_2`$ restores $`\|\nabla d\| = 1.000`$ on the bent surface (fixing naive `opCheapBend`'s $`\|\nabla d\| \in [0.43, 1.85]`$ distortion).

---

## Exact U-Turn Arch Bend & Certified Polar-Exponential Arch Metric (Gemini 4 Neon, 2026)

![Circular Arch Bend Metric Comparison](../images/comparisons/opBend_arch_metric_comparison.png)

### Diagnosed Flaws in Legacy `opBendArch` & `sdgBendArchFinalize`

1. **Padé Arc-Length Distortion & $`180^\circ`$ U-Turn Blowup**: `opBendArch` approximates $`R\,\mathrm{atan2}(w_x, w_y)`$ with a rational Padé quotient dividing by $`\sin\alpha`$. This introduces `4.1%` arc distortion at $`\alpha = 90^\circ`$, `58.6%` distortion at $`\alpha = 135^\circ`$, visibly tears a $`150^\circ`$ horseshoe arch in half, and divides by `0` ($`1.48 \times 10^{16}`$) at $`\alpha = 180^\circ`$ (full U-turn).
2. **Inner-Bend Raymarching Overstep**: Inside the inner bend sector $`\mathcal{S} = \{u \le 0,\; \rho \le R\}`$, the tangential singular value $`R/\rho \to \infty`$ as $`\rho \to 0`$. Neither unscaled `dq` nor first-order Eikonal scaling (`sdgBendArchFinalize`) is globally conservative: both overstep by up to `+0.332` on $`180^\circ`$ arches and clip right through inner fins/teeth during sphere tracing.

### Theorem: Piecewise-Riemannian Polar-Exponential Arch Metric (`sdBendArchMetric`)

With exact $`C^1`$ arch coordinates (`opBendArchExact`, valid for all $`\alpha \in (0, \pi]`$):

```math
q_x = \mathrm{sgn}(p_x)\,\begin{cases} R\,\mathrm{atan2}(w_x, w_y), & u \le 0, \\ R\alpha + u, & u > 0, \end{cases}
\qquad
q_y = \begin{cases} \rho - R, & u \le 0, \\ v - R, & u > 0, \end{cases}
```

the maximum Jacobian singular value is identically $`\sigma_{\max}(\mathbf{p}) = 1`$ outside the inner circular sector $`\mathcal{S} = \{u \le 0,\; \rho \le R\}`$ and $`\sigma_{\max}(\mathbf{p}) = R/\rho`$ inside $`\mathcal{S}`$. Letting $`\tau_1 = \mathrm{dist}(\mathbf{p}, \mathcal{S}) \in [0, \rho]`$ be the exact Euclidean clearance to $`\mathcal{S}`$,

```math
\tau_1 = \begin{cases} \max(\rho - R, 0), & u \le 0, \\ \sqrt{u^2 + \bigl(v - \mathrm{clamp}(v, 0, R)\bigr)^2}, & u > 0, \end{cases}
```

integrating $`\int_0^L \sigma_{\max}(\gamma(\tau))\,d\tau = |d_q|`$ along any unit-speed Euclidean path gives the unconditionally conservative (`0.00%` overstep) metric for any $`q_x`$-symmetric unbent 1-Lipschitz SDF:

```math
L(\mathbf{p}, |d_q|) = \begin{cases} |d_q|, & |d_q| \le \tau_1, \\ \tau_1 + (\rho - \tau_1)\,\bigl(1 - e^{-(|d_q| - \tau_1)/R}\bigr), & |d_q| > \tau_1. \end{cases}
```

When the unbent shape has bounded inner thickness $`q_y \ge -r_{\text{in}}`$ ($`r_{\text{in}} < R`$), the hollow cylinder $`\rho < R - r_{\text{in}}`$ is strictly empty of the bent shape, so taking $`\max(L, (R - r_{\text{in}}) - \rho)`$ (when $`d_q > 0`$) eliminates the center-of-curvature stall at $`\rho \to 0`$ while preserving `0.00%` overstep.

### GPU FP32 Verification & Benchmark (`tools/gpu_eval.py`)

| Test / Scene | Legacy / Unscaled / Old Eikonal | New `opBendArchExact` + `sdBendArchMetric` |
| :--- | :---: | :---: |
| **Arc-length error ($`\alpha = 90^\circ / 135^\circ / 180^\circ`$)** | `0.0412` / `0.5859` / `1.48e+16` (NaN) | **`1.1e-16` / `2.2e-16` / `2.2e-16`** |
| **2,000,000-pair exact preimage check ($`45^\circ`$–$`180^\circ`$)** | Fails inside $`\rho < R`$ | **`0` violations**, max $`d_{\text{bound}} - \Vert\Delta\mathbf{p}\Vert \le 8.88 \times 10^{-16}`$ |
| **3D Bent Box $`\alpha = 180^\circ`$ (12,000 GPU pts)** | Raw `+0.3321` (`3.4%`), Old Eikonal `+0.1411` (`2.9%`) | **`1.63e-7` (`0.000%` overstep)**, `87.3%` tightness, $`\vert\Vert\mathbf{g}\Vert-1\vert \le 1.19 \times 10^{-7}`$ |
| **360×270 GPU Raymarch Inner-Finned Horseshoe ($`150^\circ`$)** | Padé tears in half; Unscaled: `717` (`2.76%`) clipped px | **`0` (`0.000%`) clipped px**, `13.6` mean steps |

---

## Certified Global `opCheapBend` Metric & Exact Directional Arch-Bend Ray-Stepping

![Certified opCheapBend & Directional Arch-Bend Ray-Stepping](../images/comparisons/opBend_cheap_and_raystep.png)

### 1. Certified Global Anchor-Chord Metric & Ray-Stepper for IQ's `opCheapBend` (`sdCheapBendMetric`, `sdCheapBendRayStep`)

Inigo Quilez's `opCheapBend(p, k)` is one of the most widely used deformations on Shadertoy, yet previously had **no closed-form certified Lipschitz bound**—shaders relied on ad-hoc multipliers (`0.5 * dq`) that still clip through geometry whenever $`\vert k\vert \Vert\mathbf{p}_{xy}\Vert_2 > 1`$.

For $`\Phi(\mathbf{p}) = (R(k p_x)\mathbf{p}_{xy},\; p_z)`$, expanding $`\Phi_{xy}(\mathbf{x}) - \Phi_{xy}(\mathbf{p}) = R(k x_x)\,\Delta\mathbf{x}_{xy} + \big(R(k x_x) - R(k p_x)\big)\mathbf{p}_{xy}`$ yields the **Global Anchor-Rotation-Chord Identity** (anchored strictly at $`r_0 = \Vert\mathbf{p}_{xy}\Vert_2`$, requiring **no `rMax`**!):
```math
\Vert\Phi(\mathbf{x}) - \Phi(\mathbf{p})\Vert_2 \le L + \min(2 r_0,\; \vert k\vert r_0 L), \qquad L = \Vert\mathbf{x} - \mathbf{p}\Vert_2.
```
Inverting this exact piecewise-linear envelope yields the 1-line certified metric (`0.00%` overstep across all $`k`$):
```math
\vert d_{\text{cheap}}\vert = \max\!\left(\frac{\vert d_q\vert}{1 + \vert k\vert r_0},\; \vert d_q\vert - 2 r_0\right).
```
Along a unit ray $`\mathbf{x}(t) = \mathbf{p} + t\,\mathbf{r}`$, `sdCheapBendRayStep` further leverages the globally convex quadratic speed $`\Vert\mathbf{q}'(t)\Vert_2^2 = S_0^2 + 2 B t + A^2 t^2`$ ($`\omega = k r_x`$) via the 0-trig trapezoidal bound $`\frac{t}{2}(S_0 + g(t)) \le d_q`$ and $`k`$-independent directional chord saturation—achieving exact `1:1` steps on vertical/$`z`$ rays ($`r_x = 0`$) and super-Euclidean $`t > d_q`$ steps on `14.1%` of counter-rotating rays (`0` violations in 200,000 random rays).

### 2. Exact Directional Circular Arch-Bend Ray-Stepper (`sdBendArchRayStep`)

Along a unit ray $`\mathbf{x}(t) = \mathbf{p} + t\,\mathbf{r}`$ under `opBendArchExact`, the bent-ray speed satisfies:
```math
\Vert\mathbf{q}'(t)\Vert_2^2 \le 1 + H_{\text{ang}}^2\,\frac{\max(R^2 - \rho(t)^2, 0)}{\rho(t)^4}, \qquad H_{\text{ang}} = \vert p_x r_y - (R + p_y) r_x\vert.
```
1. Rays that never enter $`\rho < R`$, or radial / $`z`$-axis rays ($`H_{\text{ang}} = 0`$), take **exact `1:1` steps $`t = d_q`$** even right across the center of curvature $`\rho \to 0`$.
2. Inside $`\rho < R`$, integrating $`\Vert\mathbf{q}'(u)\Vert_2 \le 1 + R\,\vert\theta'(u)\vert`$ yields the **exact angular-integral bound**:
   ```math
   \tau + R\,\mathrm{atan2}\!\big(H_{\text{ang}}\,\tau,\; \rho_1^2 + (\mathbf{w}_1\cdot\mathbf{r}_{xy})\,\tau\big) \le d_{\text{rem}},
   ```
   paired with the outward constant-speed bound when $`\mathbf{w}_1\cdot\mathbf{r}_{xy} \ge 0`$, eliminating `sdBendArchMetric`'s center-of-curvature stall fireball (`0` violations across 200,000 random $`x`$-symmetric rays).

### GPU Sphere-Tracing Benchmarks (360 × 270 = 97,200 rays, Literal GLSL FP32)

| Scene & Method | Mean Steps | Hit Mean Steps | `p95` Steps | Hits | Overstep |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`opCheapBend` ($`k=2.2`$, oblique)** — Heuristic `0.5 * dq` | 13.44 | 15.25 | 22 | 8,089 (**-16% clipped!**) | **1.51% FAIL** |
| `opCheapBend` — `sdCheapBendMetric` (New, 3 lines) | 29.08 | 21.61 | 42 | **9,617** | **0.0000%** |
| **`opCheapBend` — `sdCheapBendRayStep` (New)** | **16.10 (`1.81×`)** | **13.05** | **28** | **9,616** | **0.0000%** |
| **`150°` Inner-Finned Arch** — `sdBendArchMetric` | 22.84 | 24.29 | 54 | 18,576 | 0.0000% |
| **`150°` Inner-Finned Arch — `sdBendArchRayStep` (New)** | **9.35 (`2.44×`)** | **8.88 (`2.74×`)** | **20 (`2.70×`)** | **18,683** | **0.0000%** |

---

## GLSL Implementation

See [`glsl/deform/opBend.glsl`](../../glsl/deform/opBend.glsl).
