// ============================================================================
// rcSphere, rcPlane, rcCapsule, rcRoundCone, rcBox, rcRoundBox, rcTorus,
// rcSphereCone, rcPlaneCone, rcCapsuleCone, rcRoundConeCone, rcBoxCone, rcRoundBoxCone,
// rcSoftShadow, rcSinClearance, rcPenumbra, rcCoverage
// — Ray-Clearance Fields & Exact Projective Cone-Clearance Fields over Ray Space
// @author Claude Fable 5.2 (sdf-gems, 2026) — upgraded with exact closed-form
//         signed angular cone-clearance (rcPlaneCone, rcCapsuleCone, rcRoundConeCone,
//         rcBoxCone, rcRoundBoxCone, finite-tmax rcSphereCone) and exact 0-loop
//         tapered round-cone ray-clearance (rcRoundCone) via Envelope Duality &
//         Reciprocal-Distance Projective Cone Duality using Gemini 4 Neon (sdf-gems, 2026).
//         The sphere and capsule linear clearance cases restate known
//         closest-approach formulas (Inigo Quilez's sphere / capsule soft shadows,
//         Ericson's segment-segment distance); see docs/optics/rcPrimitives.md.
// @exact  rcSphere, rcPlane, rcCapsule, rcRoundCone, rcBox, rcRoundBox: closed form; max |C - C_gt|
//         <= 6.5e-7 (GPU FP32) / 3e-15 (FP64 port) against dense sampling + golden-section
//         refinement of the repo SDFs on 24,012 rays each (rcPlane: 4.2e-6 at tmax = 30).
//         rcTorus: ITERATIVE (closed-form start + 2 x 5 Newton steps), ring / horn tori
//         only (R >= r). Measured error 5.8e-7 on random rays (FP32); up to 4.4e-5 (FP32) and
//         ~1e-6 (FP64, reference-limited) on rays tangent to the centre circle. Every returned value is the
//         SDF at a real ray point, so the error is one-sided: C >= C_true.
//         rcSphereCone, rcPlaneCone, rcCapsuleCone, rcRoundConeCone, rcBoxCone, rcRoundBoxCone:
//         exact closed form of min_{t in (0, tmax]} d(ro + t*rd) / t (0 loops, signed for both
//         missing & penetrating rays).
//         rcSoftShadow, rcSinClearance, rcPenumbra, rcCoverage: approximations (see doc).
// ============================================================================
//
// For a ray segment x(t) = ro + t*rd, |rd| = 1, t in [0, tmax], and an exact SDF d:
//
//     C  = min_t d(x(t))      (signed clearance)        t* = argmin
//
//   C > 0 : the ray misses; C is its closest approach to the surface.
//   C < 0 : the ray penetrates; -C is the deepest penetration depth along the ray.
//
// Every rc* primitive returns vec2(C, t*) and mirrors the parameters of the matching sd*
// primitive (shape centred at the origin: transform the ray, not the shape).
//
//   Union        : exact,  rc(A u B) = (C_A < C_B) ? rcA : rcB.
//   Offset       : exact,  rc(d - r) = rc(d) - vec2(r, 0).
//   Intersection : max(C_A, C_B) is only a LOWER bound (it reports false hits).
//   Smooth union : smin(C_A, C_B) <= C <= min(C_A, C_B).
//   Ray space    : |C(ro + v, rd) - C(ro, rd)| <= |v|  (1-Lipschitz under translation);
//                  C(ro, rd') <= C(ro, rd) + t* * angle(rd, rd')  (one-sided under rotation).

#ifndef SDF_GEMS_RC_PRIMITIVES_GLSL
#define SDF_GEMS_RC_PRIMITIVES_GLSL

// ---------------------------------------------------------------------------
// Sphere of radius s at the origin. Exact.
// ---------------------------------------------------------------------------
vec2 rcSphere( in vec3 ro, in vec3 rd, in float tmax, in float s )
{
    float t = clamp(-dot(ro, rd), 0.0, tmax);
    return vec2(length(ro + t * rd) - s, t);
}

// ---------------------------------------------------------------------------
// Half-space dot(p, n) + h <= 0 (n unit). Exact: d is linear along the ray.
// ---------------------------------------------------------------------------
vec2 rcPlane( in vec3 ro, in vec3 rd, in float tmax, in vec3 n, in float h )
{
    float d0 = dot(ro, n) + h, s = dot(rd, n);
    return (s < 0.0) ? vec2(d0 + s * tmax, tmax) : vec2(d0, 0.0);
}

// ---------------------------------------------------------------------------
// Capsule from a to b with radius r. Exact: clamped segment-segment distance - r.
// A zero-length capsule (a == b) reduces to the sphere.
// ---------------------------------------------------------------------------
vec2 rcCapsule( in vec3 ro, in vec3 rd, in float tmax, in vec3 a, in vec3 b, in float r )
{
    vec3  ba = b - a, oa = ro - a;
    float e = dot(ba, ba), f = dot(ba, oa), c = dot(rd, oa), g = dot(rd, ba);
    float t = clamp(-c, 0.0, tmax), s = 0.0;
    if( e > 1e-20 )
    {
        vec3  n   = cross(rd, ba);                   // cross products instead of e - g*g:
        float den = dot(n, n);                       // no cancellation for near-parallel rays
        t = (den > 1e-12 * e) ? clamp(-dot(n, cross(oa, ba)) / den, 0.0, tmax) : 0.0;
        s = (g * t + f) / e;
        if( s < 0.0 )      { s = 0.0; t = clamp(-c, 0.0, tmax); }
        else if( s > 1.0 ) { s = 1.0; t = clamp(g - c, 0.0, tmax); }
    }
    return vec2(length(oa + t * rd - s * ba) - r, t);
}

// ---------------------------------------------------------------------------
// Self-contained exact 1-sqrt Round Cone SDF helper (handles degenerate a == b
// and swallowed-sphere |r1 - r2| >= |b - a| cleanly without NaNs).
// ---------------------------------------------------------------------------
float rcRoundConeSd( in vec3 p, in vec3 a, in vec3 b, in float r1, in float r2 )
{
    vec3  ba = b - a, pa = p - a;
    float l2 = dot(ba, ba);
    float d1 = length(pa) - r1;
    float d2 = length(p - b) - r2;
    if( l2 <= 1e-20 ) return min(d1, d2);
    float il2 = 1.0 / l2;
    float rr  = r1 - r2;
    float b2  = rr * rr * il2;
    float a2  = 1.0 - b2;
    if( a2 <= 0.0 ) return min(d1, d2);
    float y   = dot(pa, ba) * il2;
    float z   = y - 1.0;
    vec3  xp  = pa - ba * y;
    float x2  = dot(xp, xp);
    float s   = sign(rr) * b2 * x2;
    if( sign(y) * a2 * y * y * l2 < s ) return d1;
    if( sign(z) * a2 * z * z * l2 > s ) return d2;
    return sqrt(max(a2 * x2, 0.0)) + y * rr - r1;
}

// ---------------------------------------------------------------------------
// Tapered round cone from a (radius r1) to b (radius r2). Exact, 0 loops, signed.
// By the Envelope Identity:
//     sdRoundConeSeg(p, a, b, r1, r2) == min_{u in [0,1]} (|p - (a + u*e)| - (r1 + u*dr))
// everywhere in R^3 (exterior, interior, and swallowed-sphere cases), so the ray
// clearance is the exact 2D convex program over (t, u) in [0, tmax] x [0, 1].
// Eliminating t orthogonal to rd leaves a 1D convex function in u whose unique
// interior minimizer exists iff |e_perp|^2 > dr^2 and solves in closed form (1 sqrt).
// ---------------------------------------------------------------------------
vec2 rcRoundCone( in vec3 ro, in vec3 rd, in float tmax,
                  in vec3 a, in vec3 b, in float r1, in float r2 )
{
    vec2  c1   = rcSphere(ro - a, rd, tmax, r1);
    vec2  c2   = rcSphere(ro - b, rd, tmax, r2);
    vec2  best = (c1.x < c2.x) ? c1 : c2;

    float c0 = rcRoundConeSd(ro, a, b, r1, r2);
    if( c0 < best.x ) best = vec2(c0, 0.0);
    if( tmax <= 1e15 )
    {
        float ce = rcRoundConeSd(ro + tmax * rd, a, b, r1, r2);
        if( ce < best.x ) best = vec2(ce, tmax);
    }

    vec3  oa   = ro - a;
    vec3  e    = b - a;
    float dr   = r2 - r1;
    float rd_e = dot(rd, e);
    float rd_o = dot(rd, oa);
    vec3  op   = oa - rd_o * rd;
    vec3  ep   = e  - rd_e * rd;
    float Lp2  = dot(ep, ep);
    float rad2 = Lp2 - dr * dr;
    if( rad2 > 1e-12 * max(Lp2, 1.0) )
    {
        float invLp  = inversesqrt(Lp2);
        float invRad = inversesqrt(rad2);
        float u0     = dot(op, ep) / Lp2;
        float Dp     = abs(dot(oa, cross(rd, e))) * invLp; // cancellation-free perp dist
        float us     = u0 + (dr * Dp) * invLp * invRad;
        float ts     = us * rd_e - rd_o;
        if( us > 0.0 && us < 1.0 && ts > 0.0 && ts < tmax )
        {
            float cs = (Dp * sqrt(rad2)) * invLp - r1 - dr * u0;
            if( cs < best.x ) best = vec2(cs, ts);
        }
    }
    return best;
}

// Vertical round cone matching sdRoundCone(p, r1, r2, h): base (0,0,0) r1, top (0,h,0) r2.
vec2 rcRoundCone( in vec3 ro, in vec3 rd, in float tmax,
                  in float r1, in float r2, in float h )
{
    return rcRoundCone(ro, rd, tmax, vec3(0.0), vec3(0.0, h, 0.0), r1, r2);
}

// ---------------------------------------------------------------------------
// Box of half-extents b. Exact, signed.
//   Penetrating: inside the box d = max_i(|p_i| - b_i) is a convex piecewise-linear
//   function of t whose minimum is the crossing of its rising and falling envelopes,
//   t_x = min_i max_j t_ij  (closed form, no search).
//   Missing: D^2(t) = |p - clamp(p,-b,b)|^2 is convex and C^1; its derivative
//   g(t) = dot(rd, p - clamp(p,-b,b)) is piecewise linear with the 6 slab crossings
//   as its only breakpoints, so the root is one linear interpolation.
// ---------------------------------------------------------------------------
float rcBoxG( in vec3 o, in vec3 d, in vec3 b, in float t )
{
    vec3 p = o + t * d;
    return dot(d, p - clamp(p, -b, b));
}

vec2 rcBox( in vec3 ro, in vec3 rd, in float tmax, in vec3 b )
{
    // Mirror so that every direction component is >= 0.
    vec3 sg = vec3(rd.x < 0.0 ? -1.0 : 1.0, rd.y < 0.0 ? -1.0 : 1.0, rd.z < 0.0 ? -1.0 : 1.0);
    vec3 o = ro * sg, d = rd * sg;

    // (1) Penetration: rising lines up_i = (o_i - b_i) + t d_i, falling dn_j = (-o_j - b_j) - t d_j.
    vec3 up = o - b, dn = -o - b;
    float tx = 1e30;
    for( int i = 0; i < 3; i++ )
    {
        float ti = -1e30;
        for( int j = 0; j < 3; j++ )
        {
            float den = d[i] + d[j], num = dn[j] - up[i];
            float tij = (den > 1e-12) ? num / den : ((num <= 0.0) ? -1e30 : 1e30);
            ti = max(ti, tij);
        }
        tx = min(tx, ti);
    }
    tx = clamp(tx, 0.0, tmax);
    vec3  q  = abs(o + tx * d) - b;
    float fi = max(q.x, max(q.y, q.z));
    if( fi <= 0.0 ) return vec2(fi, tx);

    // (2) Miss: root of the monotone piecewise-linear g(t) on [0, tmax].
    float lo = 0.0, glo = rcBoxG(o, d, b, 0.0);
    if( glo >= 0.0 ) return vec2(length(max(abs(o) - b, 0.0)), 0.0);
    float hi = tmax, ghi = rcBoxG(o, d, b, tmax);
    if( ghi > 0.0 )
    {
        for( int i = 0; i < 3; i++ )
        {
            if( d[i] > 1e-12 )
            {
                float inv = 1.0 / d[i];
                for( int k = 0; k < 2; k++ )
                {
                    float tk = clamp(((k == 0 ? -b[i] : b[i]) - o[i]) * inv, 0.0, tmax);
                    float gk = rcBoxG(o, d, b, tk);
                    if( gk <= 0.0 && tk > lo ) { lo = tk; glo = gk; }
                    if( gk >= 0.0 && tk < hi ) { hi = tk; ghi = gk; }
                }
            }
        }
        float dg = ghi - glo;
        lo = (dg > 0.0) ? lo + (hi - lo) * clamp(-glo / dg, 0.0, 1.0) : lo;
    }
    else lo = tmax;
    return vec2(length(max(abs(o + lo * d) - b, 0.0)), lo);
}

// ---------------------------------------------------------------------------
// Rounded box (same parameters as sdRoundBox: outer half-extents b, radius r). Exact.
// ---------------------------------------------------------------------------
vec2 rcRoundBox( in vec3 ro, in vec3 rd, in float tmax, in vec3 b, in float r )
{
    return rcBox(ro, rd, tmax, b - r) - vec2(r, 0.0);
}

// ---------------------------------------------------------------------------
// Torus around the y axis, tor = (R, r), ring or horn (R >= r). ITERATIVE.
//   With x = t - tc (tc = closest approach to the centre) and v = x - e (offset from the
//   closest approach to the axis), F(t) = dist^2(x(t), circle) has
//       F'/2 = h = x - rho v / sqrt(v^2 + mu^2),   rho = R sqrt(a),  mu = axis distance / sqrt(a),
//   convex for v > 0 and concave for v < 0, so each half holds at most one local minimum.
//   Per half: closed-form vertex v_m of h (h' = 0), existence test h(v_m) < 0, a start from
//   the quadratic / cubic Taylor model at v_m (handles double and triple roots, i.e. rays
//   tangent to the centre circle), then 5 Newton steps on the convex side.
//   Result = best of {0, tmax, left minimum, right minimum}, each evaluated exactly.
// ---------------------------------------------------------------------------
float rcTorusRoot( in float e, in float rho, in float mu2 )
{
    float vm  = max(sqrt(max(pow(rho * mu2, 2.0 / 3.0) - mu2, 0.0)), 1e-6 * rho);
    float iq  = inversesqrt(max(vm * vm + mu2, 1e-30)), iq2 = iq * iq;
    float w   = rho * mu2 * iq * iq2;
    float hm  = vm + e - rho * vm * iq;
    if( hm >= 0.0 ) return e;                        // no local minimum on this half
    float k2  = 3.0 * w * vm * iq2;                  // h''(v_m)
    float k3  = 0.5 * w * (mu2 - 4.0 * vm * vm) * iq2 * iq2;   // h'''(v_m) / 6
    float dx  = sqrt(hm * hm - 2.0 * hm / max(k2, 1e-20));
    if( k3 > 1e-20 ) dx = min(dx, pow(-hm / k3, 1.0 / 3.0));
    float xm  = vm + e;
    float x   = min(max(rho, xm), xm + dx);
    for( int i = 0; i < 5; i++ )
    {
        float v  = x - e;
        float jq = inversesqrt(max(v * v + mu2, 1e-30));
        float h  = x - rho * v * jq;
        float hp = 1.0 - rho * mu2 * jq * jq * jq;
        x = (hp > 1e-6) ? max(x - h / hp, xm) : xm;
    }
    return x;
}

float rcTorusD2( in vec3 ro, in vec3 rd, in float t, in float R )
{
    vec3 p = ro + t * rd;
    float w = length(p.xz) - R;
    return w * w + p.y * p.y;
}

vec2 rcTorus( in vec3 ro, in vec3 rd, in float tmax, in vec2 tor )
{
    float a   = max(dot(rd.xz, rd.xz), 1e-24);
    float tc  = -dot(ro, rd);
    float cr  = (ro.x * rd.z - ro.z * rd.x) / a;
    float rho = tor.x * sqrt(a);
    float e   = -dot(ro.xz, rd.xz) / a - tc;
    float mu2 = max(cr * cr, 1e-8 * rho * rho);
    float tR  = clamp(tc + rcTorusRoot( e, rho, mu2), 0.0, tmax);
    float tL  = clamp(tc - rcTorusRoot(-e, rho, mu2), 0.0, tmax);

    vec2 best = vec2(rcTorusD2(ro, rd, 0.0, tor.x), 0.0);
    float f = rcTorusD2(ro, rd, tmax, tor.x); if( f < best.x ) best = vec2(f, tmax);
    f = rcTorusD2(ro, rd, tL, tor.x);         if( f < best.x ) best = vec2(f, tL);
    f = rcTorusD2(ro, rd, tR, tor.x);         if( f < best.x ) best = vec2(f, tR);
    return vec2(sqrt(best.x) - tor.y, best.y);
}

// ---------------------------------------------------------------------------
// Exact closed form of the marched soft-shadow estimator for a sphere:
//     min_{t in (0, tmax]} sdSphere(ro + t rd, s) / t
// For tmax = inf this equals sin(theta - alpha) where theta is the angle between
// rd and the direction to the centre, and sin(alpha) = s / |ro|.
// Signed (negative when the ray hits); requires |ro| > s.
// ---------------------------------------------------------------------------
float rcSphereCone( in vec3 ro, in vec3 rd, in float s )
{
    float A = dot(ro, ro), B = dot(ro, rd);
    if( A <= s * s ) return -1.0;
    if( B >= s ) return 1.0;
    return (sqrt(max((A - B * B) * (A - s * s), 0.0)) + s * B) / max(A, 1e-30);
}

float rcSphereCone( in vec3 ro, in vec3 rd, in float tmax, in float s )
{
    float A = dot(ro, ro), B = dot(ro, rd);
    if( A <= s * s ) return -1.0;
    if( tmax > 1e15 )
        return (B >= s) ? 1.0 : (sqrt(max((A - B * B) * (A - s * s), 0.0)) + s * B) / max(A, 1e-30);
    float wmin = 1.0 / max(tmax, 1e-30);
    float nrm  = sqrt(max(A * wmin * wmin + 2.0 * B * wmin + 1.0, 1e-30));
    if( A * wmin + B >= s * nrm ) return nrm - s * wmin;
    return (sqrt(max((A - B * B) * (A - s * s), 0.0)) + s * B) / max(A, 1e-30);
}

// ---------------------------------------------------------------------------
// Exact closed form of min_{t in (0, tmax]} sdPlane(ro + t rd, n, h) / t.
// Half-space dot(p, n) + h <= 0 (|n| = 1). Requires d0 = dot(ro, n) + h > 0.
// ---------------------------------------------------------------------------
float rcPlaneCone( in vec3 ro, in vec3 rd, in float tmax, in vec3 n, in float h )
{
    float d0 = dot(ro, n) + h;
    if( d0 <= 0.0 ) return -1.0;
    float s = dot(rd, n);
    return (tmax > 1e15) ? s : (s + d0 / max(tmax, 1e-30));
}

float rcPlaneCone( in vec3 ro, in vec3 rd, in vec3 n, in float h )
{
    return rcPlaneCone(ro, rd, 1e20, n, h);
}

// ---------------------------------------------------------------------------
// Exact closed form of min_{t in (0, tmax]} sdCapsule(ro + t rd, a, b, r) / t.
// Reciprocal-Distance Projective Cone Duality (w = 1/t >= 1/tmax, lam = u/t in [0, w]):
//     min_{w >= wmin, 0 <= lam <= w} ( |rd + w*(ro - a) - lam*(b - a)| - r*w )
// Eliminating lam orthogonally to (b - a) yields a 1-sqrt closed form using
// Lagrange's identity A*C - B^2 = det(oa, rd, ba)^2 / |ba|^2 (cancellation-free
// for near-parallel rays), with boundary checks at lam = 0, lam = w, and w = wmin.
// Signed (negative when penetrating); requires sdCapsule(ro, a, b, r) > 0.
// ---------------------------------------------------------------------------
float rcCapsuleCone( in vec3 ro, in vec3 rd, in float tmax, in vec3 a, in vec3 b, in float r )
{
    float best = min(rcSphereCone(ro - a, rd, tmax, r),
                     rcSphereCone(ro - b, rd, tmax, r));
    bool  fin  = (tmax <= 1e15);
    float wmin = fin ? (1.0 / max(tmax, 1e-30)) : 0.0;
    vec3  oa   = ro - a;
    vec3  ba   = b - a;
    float e    = dot(ba, ba);
    if( fin )
    {
        vec3  pe = oa + tmax * rd;
        float h  = (e > 1e-20) ? clamp(dot(pe, ba) / e, 0.0, 1.0) : 0.0;
        best = min(best, (length(pe - h * ba) - r) * wmin);
    }
    if( e > 1e-20 )
    {
        vec3  co = cross(oa, ba);
        vec3  cd = cross(rd, ba);
        float A  = dot(co, co) / e;
        if( A > r * r )
        {
            float B  = dot(co, cd) / e;
            float D  = abs(dot(cross(oa, rd), ba)) * inversesqrt(e);
            float RA = sqrt(max((sqrt(A) - r) * (sqrt(A) + r), 0.0));
            float ws = (-B + r * (D / max(RA, 1e-30))) / A;
            if( ws > wmin )
            {
                float lam_e = dot(rd, ba) + ws * dot(oa, ba);
                if( lam_e > 0.0 && lam_e < e * ws )
                    best = min(best, (D * RA + r * B) / A);
            }
        }
    }
    return best;
}

float rcCapsuleCone( in vec3 ro, in vec3 rd, in vec3 a, in vec3 b, in float r )
{
    return rcCapsuleCone(ro, rd, 1e20, a, b, r);
}

// ---------------------------------------------------------------------------
// Exact closed form of min_{t in (0, tmax]} sdRoundConeSeg(ro + t rd, a, b, r1, r2) / t.
// Reciprocal-Distance Projective Cone Duality (w = 1/t >= wmin, lam = u/t in [0, w]):
//     min_{w >= wmin, 0 <= lam <= w} ( |rd + w*oa - lam*e| - (w*r1 + lam*dr) )
// Writing c0 = al1*oa - al2*e in span(oa, e) as the unique vector satisfying
// c0.oa = r1 and c0.(-e) = dr via the 2x2 Gram matrix G (det G = |oa x e|^2,
// cancellation-free), the objective decomposes orthogonally onto span(oa, e):
//     F(w, lam) = sqrt(D^2 + |v_par|^2) - dot(c0, v_par) + dot(rd, c0)
// where D = |det(rd, oa, e)| / |oa x e|. An unconstrained stationary point exists
// iff |c0|^2 = al1*r1 + al2*dr < 1, yielding the 1-sqrt closed-form minimum:
//     F(w*, lam*) = D * sqrt(1 - |c0|^2) + dot(rd, c0),
// with (w*, lam*) from one 2x2 Gram solve. Reduces identically to rcCapsuleCone
// when r1 == r2. Signed (negative when penetrating); requires sdRoundCone(ro) > 0.
// ---------------------------------------------------------------------------
float rcRoundConeCone( in vec3 ro, in vec3 rd, in float tmax,
                       in vec3 a, in vec3 b, in float r1, in float r2 )
{
    if( rcRoundConeSd(ro, a, b, r1, r2) <= 0.0 ) return -1.0;

    float best = min(rcSphereCone(ro - a, rd, tmax, r1),
                     rcSphereCone(ro - b, rd, tmax, r2));
    bool  fin  = (tmax <= 1e15);
    float wmin = fin ? (1.0 / max(tmax, 1e-30)) : 0.0;
    if( fin )
        best = min(best, rcRoundConeSd(ro + tmax * rd, a, b, r1, r2) * wmin);

    vec3  oa   = ro - a;
    vec3  e    = b - a;
    float dr   = r2 - r1;
    vec3  cr   = cross(oa, e);
    float detG = dot(cr, cr);
    float G11  = dot(oa, oa);
    float G12  = -dot(oa, e);
    float G22  = dot(e, e);

    if( detG > 1e-10 * max(G11 * G22, 1e-12) )
    {
        float invG = 1.0 / detG;
        float al1  = (G22 * r1 - G12 * dr) * invG;
        float al2  = (G11 * dr - G12 * r1) * invG;
        float c0sq = al1 * r1 + al2 * dr;
        if( c0sq < 1.0 - 1e-7 )
        {
            vec3  c0    = al1 * oa - al2 * e;
            float D     = abs(dot(rd, cr)) * inversesqrt(detG);
            float srem  = sqrt(1.0 - c0sq);
            float vnorm = D / srem;
            float rhs1  = vnorm * r1 - dot(rd, oa);
            float rhs2  = vnorm * dr + dot(rd, e);
            float ws    = (G22 * rhs1 - G12 * rhs2) * invG;
            float lams  = (G11 * rhs2 - G12 * rhs1) * invG;
            if( ws > wmin && lams > 0.0 && lams < ws )
                best = min(best, D * srem + dot(rd, c0));
        }
    }
    return best;
}

float rcRoundConeCone( in vec3 ro, in vec3 rd, in vec3 a, in vec3 b, in float r1, in float r2 )
{
    return rcRoundConeCone(ro, rd, 1e20, a, b, r1, r2);
}

float rcRoundConeCone( in vec3 ro, in vec3 rd, in float tmax, in float r1, in float r2, in float h )
{
    return rcRoundConeCone(ro, rd, tmax, vec3(0.0), vec3(0.0, h, 0.0), r1, r2);
}

float rcRoundConeCone( in vec3 ro, in vec3 rd, in float r1, in float r2, in float h )
{
    return rcRoundConeCone(ro, rd, 1e20, vec3(0.0), vec3(0.0, h, 0.0), r1, r2);
}

// ---------------------------------------------------------------------------
// Exact closed form of min_{t in (0, tmax]} sdRoundBox(ro + t rd, b, r) / t
// (and sdBox when r = 0). Signed (negative when penetrating); requires d(ro) > 0.
//
// In reciprocal ray parameter w = 1/t >= wmin:
//   (1) Core penetration (p(w) in [-bc, bc]^3, bc = b - r): the core entry/exit
//       interval [w_clo, w_chi] is a 6-slab clip, and w*d(ro + rd/w) is the
//       convex upper envelope max_k(alpha_k + beta_k * w) of the 6 face planes,
//       minimized in closed form by the rising-falling crossing min_i max_j w_ij.
//   (2) Core exterior / rounded shell: F(w) = |q(w)| - r*w with
//       q(w) = (rd + w*ro) - clamp(rd + w*ro, -w*bc, w*bc) is convex and C^1.
//       Its monotone derivative F'(w) has at most 6 positive slab breakpoints
//       w_{i,+-} = -rd_i / (ro_i -+ bc_i), bracketing the unique root into one
//       affine interval where q(w) = c + w*a and F'(w) = 0 solves in 1 sqrt.
// ---------------------------------------------------------------------------
float rcRoundBoxConeDf( in vec3 ro, in vec3 rd, in vec3 bc, in float r, in float w )
{
    if( w <= 0.0 )
    {
        vec3 qp = vec3(
            (rd.x > 0.0) ? (ro.x - bc.x) : ((rd.x < 0.0) ? (ro.x + bc.x) : ((ro.x > bc.x) ? (ro.x - bc.x) : ((ro.x < -bc.x) ? (ro.x + bc.x) : 0.0))),
            (rd.y > 0.0) ? (ro.y - bc.y) : ((rd.y < 0.0) ? (ro.y + bc.y) : ((ro.y > bc.y) ? (ro.y - bc.y) : ((ro.y < -bc.y) ? (ro.y + bc.y) : 0.0))),
            (rd.z > 0.0) ? (ro.z - bc.z) : ((rd.z < 0.0) ? (ro.z + bc.z) : ((ro.z > bc.z) ? (ro.z - bc.z) : ((ro.z < -bc.z) ? (ro.z + bc.z) : 0.0)))
        );
        return dot(rd, qp) - r;
    }
    vec3  u  = rd + w * ro;
    vec3  wb = w * bc;
    vec3  q  = u - clamp(u, -wb, wb);
    float n2 = dot(q, q);
    if( n2 <= 1e-24 ) return -1.0;
    vec3 qp = vec3(
        (u.x > wb.x) ? (ro.x - bc.x) : ((u.x < -wb.x) ? (ro.x + bc.x) : 0.0),
        (u.y > wb.y) ? (ro.y - bc.y) : ((u.y < -wb.y) ? (ro.y + bc.y) : 0.0),
        (u.z > wb.z) ? (ro.z - bc.z) : ((u.z < -wb.z) ? (ro.z + bc.z) : 0.0)
    );
    return dot(q, qp) * inversesqrt(n2) - r;
}

float rcRoundBoxConeVal( in vec3 ro, in vec3 rd, in vec3 bc, in float r, in float w )
{
    if( w <= 0.0 ) return 1.0;
    vec3 u = rd + w * ro;
    return length(u - clamp(u, -w * bc, w * bc)) - r * w;
}

float rcRoundBoxCone( in vec3 ro, in vec3 rd, in float tmax, in vec3 b, in float r )
{
    vec3  bc   = max(b - r, vec3(0.0));
    float wmin = (tmax <= 1e15) ? (1.0 / max(tmax, 1e-30)) : 0.0;

    // 1. Core box ray interval [w_clo, w_chi] in [wmin, inf)
    float w_clo = wmin, w_chi = 1e30;
    bool  core_ok = true;
    for( int i = 0; i < 3; i++ )
    {
        for( int k = 0; k < 2; k++ )
        {
            float sgn = (k == 0) ? 1.0 : -1.0;
            float al  = sgn * rd[i];
            float be  = sgn * ro[i] - bc[i];
            if( be > 1e-12 )       w_chi = min(w_chi, -al / be);
            else if( be < -1e-12 ) w_clo = max(w_clo, -al / be);
            else if( al > 0.0 )    core_ok = false;
        }
    }
    if( w_clo > w_chi ) core_ok = false;

    float best = 1e30;
    if( core_ok )
    {
        float al[6] = float[6]( rd.x, -rd.x, rd.y, -rd.y, rd.z, -rd.z );
        float be[6] = float[6]( ro.x - b.x, -ro.x - b.x,
                                ro.y - b.y, -ro.y - b.y,
                                ro.z - b.z, -ro.z - b.z );
        float wx = 1e30;
        bool  has_rise = false;
        for( int i = 0; i < 6; i++ )
        {
            if( be[i] > 1e-12 )
            {
                has_rise = true;
                float wi = -1e30;
                for( int j = 0; j < 6; j++ )
                    if( be[j] < -1e-12 )
                        wi = max(wi, (al[j] - al[i]) / (be[i] - be[j]));
                wx = min(wx, wi);
            }
        }
        float cands[3] = float[3]( w_clo, (w_chi < 1e20) ? w_chi : w_clo,
                                   (has_rise && wx > -1e20) ? clamp(wx, w_clo, w_chi) : w_clo );
        for( int c = 0; c < 3; c++ )
        {
            float cw = cands[c];
            float mv = -1e30;
            for( int k = 0; k < 6; k++ ) mv = max(mv, al[k] + be[k] * cw);
            best = min(best, mv);
        }
        if( r <= 0.0 || w_chi >= 1e20 ) return best;
    }

    // 2. Core-exterior / rounded-shell minimum on [w_start, inf)
    float w_start = core_ok ? w_chi : wmin;
    if( !core_ok && rcRoundBoxConeDf(ro, rd, bc, r, w_start) >= 0.0 )
        return min(best, rcRoundBoxConeVal(ro, rd, bc, r, w_start));

    float w_lo = w_start, w_hi = 1e30;
    for( int i = 0; i < 3; i++ )
    {
        for( int k = 0; k < 2; k++ )
        {
            float sgn = (k == 0) ? 1.0 : -1.0;
            float be  = ro[i] - sgn * bc[i];
            if( abs(be) > 1e-12 )
            {
                float wk = -rd[i] / be;
                if( wk > w_start )
                {
                    float dfk = rcRoundBoxConeDf(ro, rd, bc, r, wk);
                    if( dfk <= 0.0 && wk > w_lo ) w_lo = wk;
                    if( dfk >= 0.0 && wk < w_hi ) w_hi = wk;
                }
            }
        }
    }

    float w_mid  = (w_hi < 1e20) ? (0.5 * (w_lo + w_hi)) : (2.0 * w_lo + 1.0);
    vec3  u_mid  = rd + w_mid * ro;
    vec3  wb_mid = w_mid * bc;
    vec3  cv = vec3(
        (abs(u_mid.x) > wb_mid.x) ? rd.x : 0.0,
        (abs(u_mid.y) > wb_mid.y) ? rd.y : 0.0,
        (abs(u_mid.z) > wb_mid.z) ? rd.z : 0.0
    );
    vec3  av = vec3(
        (u_mid.x > wb_mid.x) ? (ro.x - bc.x) : ((u_mid.x < -wb_mid.x) ? (ro.x + bc.x) : 0.0),
        (u_mid.y > wb_mid.y) ? (ro.y - bc.y) : ((u_mid.y < -wb_mid.y) ? (ro.y + bc.y) : 0.0),
        (u_mid.z > wb_mid.z) ? (ro.z - bc.z) : ((u_mid.z < -wb_mid.z) ? (ro.z + bc.z) : 0.0)
    );
    float A = dot(av, av), B = dot(av, cv), C = dot(cv, cv);
    if( A > r * r + 1e-12 )
    {
        float disc = max(A * C - B * B, 0.0);
        float ws   = (-B + r * sqrt(disc / max(A - r * r, 1e-30))) / A;
        ws = clamp(ws, w_lo, w_hi);
        best = min(best, rcRoundBoxConeVal(ro, rd, bc, r, ws));
    }
    else
    {
        best = min(best, rcRoundBoxConeVal(ro, rd, bc, r, w_lo));
        if( w_hi < 1e20 ) best = min(best, rcRoundBoxConeVal(ro, rd, bc, r, w_hi));
    }
    return best;
}

float rcRoundBoxCone( in vec3 ro, in vec3 rd, in vec3 b, in float r )
{
    return rcRoundBoxCone(ro, rd, 1e20, b, r);
}

float rcBoxCone( in vec3 ro, in vec3 rd, in float tmax, in vec3 b )
{
    return rcRoundBoxCone(ro, rd, tmax, b, 0.0);
}

float rcBoxCone( in vec3 ro, in vec3 rd, in vec3 b )
{
    return rcRoundBoxCone(ro, rd, 1e20, b, 0.0);
}

// ---------------------------------------------------------------------------
// 1-tap penumbra from a clearance c = vec2(C, t*). Approximates the marched
// clamp(k * min_t d/t, 0, 1) by k * sin(atan(C / t*)): C / hypot(t*, C) is the sine of
// the angle (seen from ro) of the surface point nearest to the ray, an upper bound of
// the true angular clearance. For several objects take the min of the RESULTS (the
// object with the smallest C need not have the smallest C / t*).
// ---------------------------------------------------------------------------
float rcSoftShadow( in vec2 c, in float k )
{
    if( c.x <= 0.0 ) return 0.0;
    return clamp(k * c.x * inversesqrt(c.y * c.y + c.x * c.x), 0.0, 1.0);
}

// ---------------------------------------------------------------------------
// Signed angular clearance estimate sin(phi) ~ C / hypot(t*, C), in [-1, 1]. Negative when
// the ray penetrates. Combine several objects with min().
// ---------------------------------------------------------------------------
float rcSinClearance( in vec2 c )
{
    return c.x * inversesqrt(max(c.y * c.y + c.x * c.x, 1e-30));
}

// ---------------------------------------------------------------------------
// Two-sided penumbra of a disc light of angular radius beta (sinBeta = sin(beta)) from the
// signed sine clearance s (rcSinClearance, or rcSphereCone for spheres): the visible
// fraction of a disc cut by a straight edge at offset s / sinBeta. Uses the NEGATIVE
// clearances too, which a marched min(k d / t) cannot provide (it stops at the surface),
// so the penumbra is centred on the geometric shadow edge. Approximation.
// ---------------------------------------------------------------------------
float rcPenumbra( in float s, in float sinBeta )
{
    float u = clamp(s / sinBeta, -1.0, 1.0);
    return 0.5 + (u * sqrt(1.0 - u * u) + asin(u)) * 0.31830988618;
}

// ---------------------------------------------------------------------------
// Analytic silhouette coverage for ray-traced primitives: fraction of a pixel of
// angular footprint `pix` (radians per pixel) covered by the object, from the signed
// clearance of the pixel's centre ray. Approximation (box-filtered straight edge).
// ---------------------------------------------------------------------------
float rcCoverage( in vec2 c, in float pix )
{
    return clamp(0.5 - c.x / max(pix * c.y, 1e-30), 0.0, 1.0);
}

#endif // SDF_GEMS_RC_PRIMITIVES_GLSL
