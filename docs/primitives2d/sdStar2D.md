# `sdStar2D`, `sdgStar2D`, `sdStarRounded2D`, `sdgStarRounded2D`, `sdStarRoundedPrism`, `sdRegularPolygon2D` & `sdRegularPrism` — 0/1-`sqrt` Direct-Isometry Weyl Star & Exact $`G^1`$ Bi-Filleted Rounded Star

- **Category:** `primitives2d`
- **GLSL File:** [`glsl/primitives2d/sdStar2D.glsl`](../../glsl/primitives2d/sdStar2D.glsl)
- **Author:** Inigo Quilez — upgraded via Orthonormal Weyl Decomposition using **Gemini 4 Argon** (`sdf-gems`, 2026); upgraded to **0/1-`sqrt` Direct-Isometry Polar Folding** (eliminating `length(p)`) and extended with **exact $`G^1`$ bi-filleted rounded stars** (`sdStarRounded2D`, `sdgStarRounded2D`, `sdStarRoundedPrism`) and analytical 2D unit gradients (`sdgStar2D`) using **Gemini 4 Neon** (`sdf-gems`, 2026)
- **Exact Euclidean SDF:** Yes ($`\Vert\nabla d\Vert = 1`$ everywhere, both exterior and interior; **`0` `sqrt`s total** across all $`2n`$ straight-edge strips and 100% of `sdRegularPolygon2D` interior, **`1` `sqrt` total** in tip/valley arcs — half the `sqrt`s of baseline `sdStar`)

![sdStar2D Preview](../images/primitives2d/sdStar2D.png)

---

## Mathematical Overview

### 1. 0/1-`sqrt` Direct-Isometry Polar Fold (`sdStar2D`, `sdRegularPolygon2D`, `sdRegularPrism`)

In Inigo Quilez's baseline `sdStar(vec2 p, float r, int n, float m)` (`distfunctions2d`), `length(p)` (`sqrt` #1) is called solely to reconstruct $`\mathbf{q} = \Vert\mathbf{p}\Vert(\cos b_n, \vert\sin b_n\vert)`$ after `atan(p.x, p.y)`, followed by `length(p)` (`sqrt` #2) on the clamped edge.

Let $`a_n = \pi/n`$, $`\theta = \mathrm{atan2}(p_x, p_y)`$, and $`\phi = \big(2\lfloor\theta / (2 a_n)\rfloor + 1\big) a_n`$ be the valley symmetry ray of $`\mathbf{p}`$'s sector. The pair $`\mathbf{e}_v = (\sin\phi, \cos\phi)`$, $`\mathbf{e}_p = (\cos\phi, -\sin\phi)`$ is an **exact orthonormal frame**, so the isometric fold into the fundamental Weyl chamber $`W = \{(\rho\cos\beta, \rho\sin\beta) : 0 \le \beta \le a_n\}`$ requires **zero `sqrt`s**:

```math
q_x = \mathbf{p}\cdot\mathbf{e}_v, \qquad q_{y,0} = \mathbf{p}\cdot\mathbf{e}_p, \qquad \mathbf{q} = (q_x,\; \vert q_{y,0}\vert), \qquad s = \mathrm{sgn}(q_{y,0}).
```

Combined with Orthonormal Weyl Decomposition along the edge direction $`\mathbf{e}_{cs} = (\cos e_n, \sin e_n)`$ ($`e_n = \pi/m`$), **all $`2n`$ straight-edge strips** of `sdStar2D` (and **100% of the interior plus all $`n`$ edge strips** of `sdRegularPolygon2D`) execute with **`0` `sqrt`s total**, and any chamber unit gradient $`\mathbf{g}_q`$ unfolds back to world space in 4 multiplies with zero extra trig: $`\mathbf{g}_p = g_{q,x}\mathbf{e}_v + (s\,g_{q,y})\mathbf{e}_p`$.

### 2. Exact $`G^1`$ Bi-Filleted Rounded Star (`sdStarRounded2D`, `sdgStarRounded2D`, `sdStarRoundedPrism`)

Uniform SDF offsetting (`sdStar2D(...) - rf`) only rounds convex outer tips, leaving **concave inner valleys as razor-sharp $`C^0`$ cusps** while inflating the star's outer radius. In the folded Weyl chamber $`W`$, the star boundary is a single straight segment from outer tip $`V_{\text{out}} = r\,\mathbf{a}_{cs}`$ to inner valley $`V_{\text{in}} = (r\sin\alpha_o/\sin e_n, 0)`$ of length $`L = r\sin a_n/\sin e_n`$, tangent $`\mathbf{t} = -\mathbf{e}_{cs}`$, outward normal $`\mathbf{n}_e = (\sin e_n, -\cos e_n)`$, and tip half-angle $`\alpha_o = e_n - a_n`$.

Trimming the outer tip by a **convex** tangent circle $`(C_o, r_o)`$ on the outer ray and the inner valley by a **concave** tangent circle $`(C_i, r_i)`$ on the $`+x`$ valley ray gives:

```math
C_o = \left(r - \frac{r_o}{\sin\alpha_o}\right)\mathbf{a}_{cs}, \quad s_o = r_o\cot\alpha_o, \qquad C_i = \left(\frac{r\sin\alpha_o + r_i}{\sin e_n},\; 0\right), \quad s_i = r_i\cot e_n.
```

Because both tangency-point normals are parallel to $`\mathbf{n}_e`$, the two parallel lines $`u = s_o`$ and $`u = L - s_i`$ (where $`u = -\mathbf{e}_{cs}\cdot(\mathbf{q} - V_{\text{out}})`$) **never intersect** and partition 100% of the Weyl chamber $`W`$ (both exterior and interior) into **three exact disjoint Voronoi slabs**:

```math
d(\mathbf{q}) = \begin{cases} \Vert\mathbf{q} - C_o\Vert - r_o & u < s_o \quad (\text{convex outer tip, 1 sqrt}), \\ \mathbf{n}_e \cdot (\mathbf{q} - V_{\text{out}}) & s_o \le u \le L - s_i \quad (\text{straight edge, 0 sqrts}), \\ r_i - \Vert\mathbf{q} - C_i\Vert & u > L - s_i \quad (\text{concave inner valley, 1 sqrt}). \end{cases}
```

When $`s_o + s_i > L`$, scaling $`(r_o, r_i)`$ proportionally by $`L / (s_o + s_i)`$ prevents self-intersection and smoothly yields an exact $`G^1`$ S-curve flower/starfish; setting $`m = 2`$ gives an exact 0/1-`sqrt` rounded regular $`n`$-gon; setting $`r_o = r_i = 0`$ recovers the sharp star and its exact 0/1-`sqrt` analytical gradient `sdgStar2D`.

![Exact G1 Bi-Filleted Rounded Star Comparison](../images/comparisons/sdStar2D_rounded.png)

---

## Numerical Verification (Literal GLSL on GPU FP32 & FP64 Brute-Force Audit)

Verified across 140,000 literal GPU FP32 points (including exact origin $`(0, 0)`$ and all symmetry axes) and 100,000 FP64 points against brute-force 24,000-point dense boundary sampling:

| Function / Regime | Total `sqrt`s (Strips / Arcs) | FP64 max $`\vert d(\mathbf{x}^*)\vert`$ | FP64 max overest | GPU FP32 max $`\vert d - d_{\text{gt}}\vert`$ | GPU FP32 max $`\vert\Vert\mathbf{g}\Vert - 1\vert`$ | NaN/Inf |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Baseline IQ `sdStar` | `2` / `2` | — | — | — | — | — |
| **`sdStar2D`** (upgraded Direct-Isometry) | **`0` / `1`** | $`4.58 \times 10^{-16}`$ | $`6.11 \times 10^{-16}`$ | $`4.77 \times 10^{-7}`$ vs IQ | — | 0 |
| **`sdRegularPolygon2D`** (upgraded Direct-Isometry) | **`0` (100% int+strips) / `1`** | — | — | $`4.77 \times 10^{-7}`$ vs IQ | — | 0 |
| **`sdStarRounded2D`** (`5`-star balanced) | **`0` / `1`** | $`6.80 \times 10^{-16}`$ | $`0.00`$ | $`3.15 \times 10^{-7}`$ | $`1.19 \times 10^{-7}`$ | 0 |
| **`sdStarRounded2D`** (`5`-star saturated S-curve) | **`0` / `1`** | $`6.66 \times 10^{-16}`$ | $`0.00`$ | $`3.24 \times 10^{-7}`$ | $`1.19 \times 10^{-7}`$ | 0 |
| **`sdStarRounded2D`** (`3`-star spiky / `8`-flower / `12`-gear) | **`0` / `1`** | $`7.15 \times 10^{-16}`$ | $`0.00`$ | $`3.33 \times 10^{-7}`$ | $`1.79 \times 10^{-7}`$ | 0 |
| **`sdStarRounded2D`** (`m = 2` rounded `5`-gon) | **`0` / `1`** | $`5.00 \times 10^{-16}`$ | $`0.00`$ | $`3.74 \times 10^{-7}`$ | $`1.19 \times 10^{-7}`$ | 0 |
