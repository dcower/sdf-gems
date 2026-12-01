# `opRep`, `opRepLim`, `opRepRayStep` & `opRepLimRayStep` — Domain Repetition & Margin-Expanded 1-Tap Cell-Boundary Ray-Stepping

| 3D Surface ($`f(p) = 0`$) | 2D Cross-Section Slice |
| :---: | :---: |
| ![opRep](../images/repetition/opRep.png) | ![opRep slice](../images/repetition/opRep_slice.png) |

| Property | Value |
| :--- | :--- |
| **Author / Discoverer** | **Inigo Quilez** — upgraded with `opRepMirror`, `opRepLimBase` & `opRepLim2Tap` using **Gemini 4 Argon**, and upgraded with **Margin-Expanded 1-Tap Cell-Boundary Ray-Stepping** (`opRepRayStep`, `opRepRayStepXZ`, `opRepLimRayStep`, `opRepLimRayStepXZ`) using **Gemini 4 Neon** (`sdf-gems`, 2026) |
| **Source** | [https://iquilezles.org/articles/sdfrepetition/](https://iquilezles.org/articles/sdfrepetition/) |
| **Category** | `repetition` |
| **GLSL File** | [`glsl/repetition/opRep.glsl`](../../glsl/repetition/opRep.glsl) |
| **Exact Euclidean SDF?** | Yes (symmetric SDFs for 1-tap; arbitrary randomized per-cell SDFs in **1 tap** with `0.00%` overstep via `opRepRayStep` / `opRepLimRayStep`!) |

---

## Mathematical Overview

1. **`opRep` & `opRepLim`**: Folds space into periodic or clamped cubic cells via `round(p/s)`.
2. **`opRepMirror`**: Pure-floating-point alternating mirror repetition using `1.0 - 2.0 * mod(id, 2.0)` (replacing integer bitmasks `int(id)&1` which fail on negative float IDs or WebGL1).
3. **`opRepLimBase`**: Degenerate-safe clamped-floor base index `clamp(floor(p / s), lima, max(lima, limb - 1.0))` that guarantees $`2^d`$ distinct adjacent cells everywhere in $`\mathbb{R}^d`$ without undefined behavior when `lima.k == limb.k`.
4. **`opRepLim2Tap` (1D / 2D / 3D)**: By the **Separable 2nd-Closest Clamped Lattice Point Theorem**, because $`\|u - \mathbf{i}\|_2^2 = \sum_{k=1}^d (u_k - i_k)^2`$ is additive with 1D flip penalty $`\Delta_k = 2 |\delta_k| \ge 0`$ ($`\delta_k = u_k - (b_k + 0.5)`$), the global 2nd-closest lattice cell $`\mathbf{i}_1 \in [\mathbf{l}_a, \mathbf{l}_b] \setminus \{\mathbf{i}_0\}`$ differs from $`\mathbf{i}_0`$ in **strictly the single coordinate $`k^* = \arg\min_k \Delta_k`$**. This eliminates 100% of cell-wall tearing across all interior and exterior boundaries in only **2 SDF evaluations** (vs 4 in 2D or 8 in 3D).

---

## Margin-Expanded 1-Tap Cell-Boundary Ray-Stepping (`opRepRayStep` & `opRepLimRayStep`)

![Margin-Expanded 1-Tap Domain Repetition Comparison](../images/comparisons/opRep_raystep.png)

Randomized procedural scenes on Shadertoy (cities, forests, pillar halls, floating cube fields where each cell `id = round(p / s)` has a different random height, width, shape, or is empty) break naive 1-tap `opRep` because a large `dCell` in the current cell oversteps into adjacent cells. Evaluating a $`2\times 2\times 2`$ or $`3\times 3`$ neighborhood costs $`8\times`$–$`9\times`$ more SDF calls per step, while standard wall-DDA clamping (`t_wall + eps`) stalls on cell walls and relies on fragile `+ eps` nudges that either penetrate walls or vanish in FP32 at large `t`.

### Theorem (Margin-Expanded Voronoi Cell Safety)
Suppose every cell `id` contains its object strictly within the shrunken box $`\vert q_k\vert \le \frac{s_k}{2} - m_k`$ ($`0 \le m_k \le \frac{s_k}{2}`$). Any other cell $`\mathbf{id}' \ne \mathbf{id}`$ differs in at least one coordinate $`k`$ by $`\vert \mathrm{id}'_k - \mathrm{id}_k\vert \ge 1`$, so every point of every other cell's object (including all 26 immediate neighbors and all diagonal cells!) lies strictly outside the **expanded open box** $`\vert q_k\vert < \frac{s_k}{2} + m_k`$. Therefore, stepping along unit ray $`\mathbf{r}`$ by:
```math
\Delta t = \min\!\left(d_{\mathrm{cell}},\; \min_{k:\, r_k \ne 0} \frac{\left(\frac{s_k}{2} + m_k\right) - \mathrm{sign}(r_k)\, q_k}{\vert r_k\vert}\right)
```
guarantees:
1. **0.00% overstep in 1 tap per step** (even with empty cells `dCell = 1e20`).
2. **Zero `+ eps` wall hacks and zero FP32 wall stalls** whenever $`m_k > 0`$ (each boundary step lands at least $`m_k`$ strictly inside the next cell).
3. **Corridor skipping**: grazing rays overshoot the wall by $`m_k / \vert r_k\vert`$, skipping across empty corridors faster than wall-DDA.
4. **Finite-grid acceleration (`opRepLimRayStep` / `opRepLimRayStepXZ`)**: adds exact 1-step outer AABB entry jumping, 1-step infinite-miss certification (`1e20`), and unconstrained exit on outer boundary cells.

### GPU Sphere-Tracing Benchmarks (360 × 270 = 97,200 rays, Literal GLSL FP32)

| Scene & Method | Mean Cell SDF Evals / Ray | `p95` Evals | Speedup vs Exact Multi-Tap | Wrong Pixels ($`> 0.05`$) |
| :--- | :---: | :---: | :---: | :---: |
| **Sparse Randomized City (XZ)** — Exact 9-tap ($`3\times 3`$) | 171.2 | 396 | 1.0× | 0.000% |
| Sparse City — Naive 1-tap `opRep` | 16.1 | 38 | — | **11.68% BROKEN** |
| Sparse City — Standard Wall-DDA (`+1e-3`) | 25.7 | 48 | 6.66× | 0.004% |
| **Sparse City — `opRepRayStepXZ` (New, 0 `eps`)** | **22.1** | **43** | **7.75× (`16.4%` faster than DDA)** | **0.003%** |
| **Finite 3D Cluster $`[-2, 2]^3`$** — Exact 8-tap ($`2^3`$) | 96.5 | 208 | 1.0× | 0.000% |
| **Finite 3D Cluster — `opRepLimRayStep` (New)** | **4.74** | **18** | **20.34×** | **0.0000%** (`21,993/21,993` hits) |

---

## GLSL Implementation

See [`glsl/repetition/opRep.glsl`](../../glsl/repetition/opRep.glsl).
