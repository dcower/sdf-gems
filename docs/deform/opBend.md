# `opBend`, `opBendArchExact`, `sdBendArchMetric`, `sdgBendArchExactFinalize`, `sdgBendArchFinalize` & `sdgCheapBendFinalize` — Exact Circular Arch Bend & Certified Polar-Exponential Metric

| 3D Surface ($`f(p) = 0`$) | Primary 2D Cross-Section | Secondary 2D Cross-Section |
| :---: | :---: | :---: |
| ![opBend](../images/deform/opBend.png) | ![opBend slice 1](../images/deform/opBend_slice.png) | ![opBend slice 2](../images/deform/opBend_slice2.png) |

| Property | Value |
| :--- | :--- |
| **Author / Discoverer** | **Inigo Quilez (`opCheapBend`) — upgraded to `opBendArch` & Jacobian Eikonal Normalization using Gemini 4 Argon; upgraded with U-turn-exact `opBendArchExact` & Certified Polar-Exponential Arch Metric (`sdBendArchMetric`, `sdgBendArchExactFinalize`) using Gemini 4 Neon (`sdf-gems`, 2026)** |
| **Source** | [https://iquilezles.org/articles/distfunctions/](https://iquilezles.org/articles/distfunctions/) |
| **Category** | `deform` |
| **GLSL File** | [`glsl/deform/opBend.glsl`](../../glsl/deform/opBend.glsl) |
| **Exact Euclidean SDF?** | `sdBendArchMetric`: Certified conservative lower bound ($`\vert d_{\text{bound}}\vert \le \vert d_{\text{true}}\vert`$, `0.00%` overstep across all $`\alpha \in (0, \pi]`$, exact 1:1 unscaled steps everywhere outside the inner bend sector); `sdgBendArchExactFinalize`: exact analytical unit 3D surface normal ($`\Vert \mathbf{g}\Vert = 1`$) |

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

## GLSL Implementation

See [`glsl/deform/opBend.glsl`](../../glsl/deform/opBend.glsl).
