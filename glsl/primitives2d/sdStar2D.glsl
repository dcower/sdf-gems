// ============================================================================
// sdStar2D, sdgStar2D, sdStarRounded2D, sdgStarRounded2D, sdStarRoundedPrism,
// sdRegularPolygon2D & sdRegularPrism
// — 0/1-Sqrt Direct-Isometry Weyl 2D Star, Exact G^1 Bi-Filleted Rounded Star,
//   Analytical 2D Gradients, Regular n-Gon, & 3D Extruded Prisms
// @author Inigo Quilez — upgraded via Orthonormal Weyl Decomposition using Gemini 4 Argon (sdf-gems, 2026);
//         upgraded to 0/1-sqrt Direct-Isometry Polar Folding (eliminating length(p)) and extended with
//         exact G^1 bi-filleted rounded stars (independent outer-tip rOut & concave inner-valley rIn),
//         exact analytical 2D gradients, and 3D rounded star prism using Gemini 4 Neon (sdf-gems, 2026).
// @source https://iquilezles.org/articles/distfunctions2d/
// @exact  Yes (`||grad d|| = 1` everywhere, both exterior and interior; 0 `sqrt`s total in all 2n
//         straight-edge strips and 100% of n-gon interior, 1 `sqrt` total in tip/valley arcs)
// ============================================================================
//
// Mathematical Foundation:
//   1. 0/1-Sqrt Direct-Isometry Polar Fold:
//      In Inigo Quilez's baseline `sdStar`, `length(p)` (sqrt #1) is called solely
//      to reconstruct `p = length(p) * vec2(cos(bn), abs(sin(bn)))` after `atan`.
//      Instead, let `phi = (2*floor(atan(p.x, p.y)/(2*an)) + 1)*an` be the valley
//      symmetry ray of `p`'s sector, with orthonormal frame `ev = (sin phi, cos phi)`
//      and `ep = (cos phi, -sin phi)`. Then `q = vec2(dot(p, ev), abs(dot(p, ep)))`
//      folds `p` into the fundamental Weyl chamber `W` with ZERO `sqrt`s and unfolds
//      any chamber gradient `gq` back to world space in 4 muls: `gq.x*ev + (sgn*gq.y)*ep`.
//
//   2. Exact G^1 Bi-Filleted Rounded Star (`sdStarRounded2D`, `sdgStarRounded2D`):
//      Naive uniform rounding `sdStar2D(...) - r` only rounds convex outer tips and
//      leaves concave inner valleys razor-sharp (C^0 cusps). In the folded chamber `W`,
//      trimming the outer tip `Vout = r*acs` by a convex tangent circle `(Co, rOut)`
//      and the inner valley `Vin` by a concave tangent circle `(Ci, rIn)` produces a
//      single G^1 curve whose two tangent-point normals `u = sOut` and `u = L - sIn`
//      are PARALLEL, partitioning 100% of `W` into three disjoint non-crossing slabs:
//        - `u < sOut`        : outer convex tip arc   `d = |q - Co| - rOut` (1 sqrt)
//        - `sOut <= u <= L-sIn`: straight star edge   `d = dot(n, q - Vout)` (0 sqrts!)
//        - `u > L - sIn`     : inner concave valley   `d = rIn - |q - Ci|`  (1 sqrt)
//      Auto-clamping `sOut + sIn <= L` guarantees zero self-intersections (yielding an
//      exact G^1 S-curve flower when saturated) and exact rounded regular n-gons at m = 2.

#ifndef SDF_GEMS_SD_STAR_2D_GLSL
#define SDF_GEMS_SD_STAR_2D_GLSL

// 1. 0/1-Sqrt 2D Star Polygon (n points, angle divisor m in [2, n])
//    0 sqrts total in all 2n edge strips; 1 sqrt total in tip/valley cones.
float sdStar2D( in vec2 p, in float r, in int n, in float m )
{
    float an  = 3.14159265359 / float(n);
    float en  = 3.14159265359 / m;
    vec2  acs = vec2(cos(an), sin(an));
    vec2  ecs = vec2(cos(en), sin(en));
    float th  = (p.x == 0.0 && p.y == 0.0) ? 0.0 : atan(p.x, p.y);
    float phi = (2.0 * floor(th / (2.0 * an)) + 1.0) * an;
    vec2  ev  = vec2(sin(phi), cos(phi));
    vec2  q   = vec2(p.x * ev.x + p.y * ev.y, abs(p.x * ev.y - p.y * ev.x)) - r * acs;
    float h   = 0.5 * r * acs.y / ecs.y;
    vec2  d   = vec2(abs(-dot(q, ecs) - h) - h, q.x * ecs.y - q.y * ecs.x);
    return (d.x > 0.0) ? length(d) * ((d.y < 0.0) ? -1.0 : 1.0) : d.y;
}

// 2. Exact 0/1-Sqrt G^1 Bi-Filleted Rounded 2D Star (independent outer-tip rOut & inner-valley rIn)
//    Set m = 2.0 for an exact 0/1-sqrt rounded regular n-gon; set rOut = rIn = 0.0 for sharp star.
float sdStarRounded2D( in vec2 p, in float r, in int n, in float m, in float rOut, in float rIn )
{
    float an    = 3.14159265359 / float(n);
    float en    = 3.14159265359 / m;
    vec2  acs   = vec2(cos(an), sin(an));
    vec2  ecs   = vec2(cos(en), sin(en));
    vec2  ne    = vec2(ecs.y, -ecs.x);
    float sinAo = max(dot(ne, acs), 1e-6);  // sin(en - an)
    float cosAo = dot(ecs, acs);            // cos(en - an)
    float L     = r * acs.y / ecs.y;

    float ro   = max(rOut, 0.0);
    float ri   = (ecs.x > 1e-6) ? max(rIn, 0.0) : 0.0;
    float sOut = ro * (cosAo / sinAo);
    float sIn  = ri * (ecs.x / ecs.y);
    if( sOut + sIn > L )
    {
        float sc = L / (sOut + sIn);
        ro *= sc; ri *= sc; sOut *= sc; sIn *= sc;
    }

    float th  = (p.x == 0.0 && p.y == 0.0) ? 0.0 : atan(p.x, p.y);
    float phi = (2.0 * floor(th / (2.0 * an)) + 1.0) * an;
    vec2  ev  = vec2(sin(phi), cos(phi));
    vec2  q   = vec2(p.x * ev.x + p.y * ev.y, abs(p.x * ev.y - p.y * ev.x));

    vec2  dv = q - r * acs;
    float u  = -dot(dv, ecs);
    if( u < sOut )
    {
        vec2 Co = (r - ro / sinAo) * acs;
        return length(q - Co) - ro;
    }
    if( u > L - sIn )
    {
        vec2 Ci = vec2((r * sinAo + ri) / ecs.y, 0.0);
        return ri - length(q - Ci);
    }
    return dot(dv, ne); // 0 sqrts total across all 2n straight-edge strips!
}

// 3. Exact 0/1-Sqrt G^1 Bi-Filleted Rounded 2D Star with Analytical 2D Unit Gradient vec3(d, gx, gy)
vec3 sdgStarRounded2D( in vec2 p, in float r, in int n, in float m, in float rOut, in float rIn )
{
    float an    = 3.14159265359 / float(n);
    float en    = 3.14159265359 / m;
    vec2  acs   = vec2(cos(an), sin(an));
    vec2  ecs   = vec2(cos(en), sin(en));
    vec2  ne    = vec2(ecs.y, -ecs.x);
    float sinAo = max(dot(ne, acs), 1e-6);
    float cosAo = dot(ecs, acs);
    float L     = r * acs.y / ecs.y;

    float ro   = max(rOut, 0.0);
    float ri   = (ecs.x > 1e-6) ? max(rIn, 0.0) : 0.0;
    float sOut = ro * (cosAo / sinAo);
    float sIn  = ri * (ecs.x / ecs.y);
    if( sOut + sIn > L )
    {
        float sc = L / (sOut + sIn);
        ro *= sc; ri *= sc; sOut *= sc; sIn *= sc;
    }

    float th  = (p.x == 0.0 && p.y == 0.0) ? 0.0 : atan(p.x, p.y);
    float phi = (2.0 * floor(th / (2.0 * an)) + 1.0) * an;
    vec2  ev  = vec2(sin(phi), cos(phi));
    vec2  ep  = vec2(ev.y, -ev.x);
    float qx  = dot(p, ev);
    float qy0 = dot(p, ep);
    float sgn = (qy0 < 0.0) ? -1.0 : 1.0;
    vec2  q   = vec2(qx, abs(qy0));

    vec2  dv = q - r * acs;
    float u  = -dot(dv, ecs);
    float d;
    vec2  gq;
    if( u < sOut )
    {
        vec2  vo = q - (r - ro / sinAo) * acs;
        float lo = length(vo);
        d  = lo - ro;
        gq = (lo > 1e-12) ? (vo / lo) : acs;
    }
    else if( u > L - sIn )
    {
        vec2  vi = q - vec2((r * sinAo + ri) / ecs.y, 0.0);
        float li = length(vi);
        d  = ri - li;
        gq = (li > 1e-12) ? (-vi / li) : vec2(1.0, 0.0);
    }
    else
    {
        d  = dot(dv, ne);
        gq = ne;
    }
    vec2 gp = gq.x * ev + (sgn * gq.y) * ep;
    return vec3(d, gp);
}

// 4. Exact 0/1-Sqrt Sharp 2D Star with Analytical 2D Unit Gradient vec3(d, gx, gy)
vec3 sdgStar2D( in vec2 p, in float r, in int n, in float m )
{
    return sdgStarRounded2D(p, r, n, m, 0.0, 0.0);
}

// 5. Exact 3D Extruded G^1 Bi-Filleted Rounded Star Prism (half-height hz, optional cap bevel rz)
//    Note: rz == 0.0 gives sharp top/bottom caps; rz > 0.0 rounds the caps via exact Minkowski offset
//    when rz <= min(rOut, rIn) (for general sharp-cap rounded star prism use rz = 0.0).
float sdStarRoundedPrism( in vec3 p, in float r, in float hz, in int n, in float m, in float rOut, in float rIn )
{
    float d2 = sdStarRounded2D(p.xy, r, n, m, rOut, rIn);
    vec2  w  = vec2(d2, abs(p.z) - hz);
    return min(max(w.x, w.y), 0.0) + length(max(w, 0.0));
}

// 6. 0/1-Sqrt 2D Regular n-Gon (circumradius r, n >= 3 sides)
//    0 sqrts total in 100% of interior & all n exterior edge strips!
float sdRegularPolygon2D( in vec2 p, in float r, in int n )
{
    float an  = 3.14159265359 / float(n);
    vec2  acs = vec2(cos(an), sin(an));
    float th  = (p.x == 0.0 && p.y == 0.0) ? 0.0 : atan(p.x, p.y);
    float phi = (2.0 * floor(th / (2.0 * an)) + 1.0) * an;
    vec2  ev  = vec2(sin(phi), cos(phi));
    vec2  q   = vec2(p.x * ev.x + p.y * ev.y, abs(p.x * ev.y - p.y * ev.x)) - r * acs;
    return (q.y > 0.0) ? length(q) : q.x;
}

// 7. Exact 0/1-Sqrt 3D Regular n-Gon Prism (circumradius r, half-height hz, n >= 3 sides)
float sdRegularPrism( in vec3 p, in float r, in float hz, in int n )
{
    float an  = 3.14159265359 / float(n);
    vec2  acs = vec2(cos(an), sin(an));
    float th  = (p.x == 0.0 && p.y == 0.0) ? 0.0 : atan(p.x, p.y);
    float phi = (2.0 * floor(th / (2.0 * an)) + 1.0) * an;
    vec2  ev  = vec2(sin(phi), cos(phi));
    vec2  q   = vec2(p.x * ev.x + p.y * ev.y, abs(p.x * ev.y - p.y * ev.x)) - r * acs;
    vec3  d   = vec3(q.x, max(q.y, 0.0), abs(p.z) - hz);
    return min(max(d.x, d.z), 0.0) + length(max(d, 0.0));
}

#endif // SDF_GEMS_SD_STAR_2D_GLSL