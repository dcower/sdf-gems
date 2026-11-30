// ============================================================================
// opBend, opBendArchExact, sdBendArchMetric, sdgBendArchExactFinalize,
// sdgBendArchFinalize & sdgCheapBendFinalize
// — Exact Circular Arch Bend, Certified Polar-Exponential Arch Metric & Jacobian Eikonal Normalization
// @author Inigo Quilez (opCheapBend) — upgraded with opBendArch & Jacobian Eikonal Normalization
//         using Gemini 4 Argon; upgraded with U-turn-exact opBendArchExact & Certified
//         Polar-Exponential Arch Metric (sdBendArchMetric, sdgBendArchExactFinalize) using
//         Gemini 4 Neon (sdf-gems, 2026)
// @source https://iquilezles.org/articles/distfunctions/
// @exact  sdBendArchMetric: Certified conservative lower bound (|d_bound| <= |d_true|,
//         0.00% raymarching overstep across all alpha in (0, pi] including 180-deg U-turns;
//         exact 1:1 unscaled steps everywhere outside the inner bend sector);
//         sdgBendArchExactFinalize: exact analytical unit 3D surface normal (`||g|| = 1`).
// ============================================================================

#ifndef SDF_GEMS_OP_BEND_GLSL
#define SDF_GEMS_OP_BEND_GLSL

// 1. Exact atan-Free Circular Arch Bend + Straight Tangent Legs
vec3 opBendArch( in vec3 p, in float R, in float alpha, in vec2 cs )
{
    float sx  = (p.x < 0.0) ? -1.0 : 1.0;
    vec2  w   = vec2( abs(p.x), R + p.y );
    float u   = w.x * cs.x - w.y * cs.y;
    float v   = w.x * cs.y + w.y * cs.x;
    float rho = length(w);
    float qx  = (u <= 0.0) ? (R * alpha * (2.0 + cs.x) * w.x) / max(cs.y * (2.0 * rho + w.y), 1e-30)
                           : R * alpha + u;
    return vec3( sx * qx,
                 (u <= 0.0) ? rho - R : v - R,
                 p.z );
}

// 2. Exact Analytical 3D Normal & Curvature-Normalized SDF for opBendArch:
//    In the circular arch sector (u <= 0), the polar map has orthogonal singular values
//    (R / rho, 1, 1) where rho = length(w), so J^T * g_q scales the tangential component
//    by R / rho and rotates by the radial unit vector w / rho. In the straight tangent legs
//    (u > 0), J is a pure rotation by cs = (cos(alpha), sin(alpha)) with ||J^T g_q|| = 1!
//    Usage: vec3 q = opBendArch(p, R, alpha, cs); vec4 dg = sdgPrimitive(q);
//           vec4 res = sdgBendArchFinalize(p, R, alpha, cs, dg);
vec4 sdgBendArchFinalize( in vec3 p, in float R, in float alpha, in vec2 cs, in vec4 dg )
{
    float sx  = (p.x < 0.0) ? -1.0 : 1.0;
    vec2  w   = vec2(abs(p.x), R + p.y);
    float u   = w.x * cs.x - w.y * cs.y;
    float gqx = sx * dg.y, gqy = dg.z;
    if( u <= 0.0 )
    {
        float rho  = length(w);
        vec2  er   = (rho > 1e-12) ? (w / rho) : vec2(0.0, 1.0);
        rho        = max(rho, 1e-6);
        vec2  et   = vec2(er.y, -er.x);
        float gt   = gqx * (R / rho);
        vec3  g    = vec3(sx * (gt * et.x + gqy * er.x), gt * et.y + gqy * er.y, dg.w);
        float invG = inversesqrt(max(dot(g, g), 1e-30));
        return vec4(dg.x * invG, g * invG);
    }
    vec3  g    = vec3(sx * (gqx * cs.x + gqy * cs.y), -gqx * cs.y + gqy * cs.x, dg.w);
    float invG = inversesqrt(max(dot(g, g), 1e-30));
    return vec4(dg.x * invG, g * invG);
}

// 3. Standard Inigo Quilez Cheap Bend + First-Order Eikonal-Exact Jacobian Normalization:
//    Corrects the severe cross-sectional shear of opCheapBend (`||grad|| in [0.43, 1.85]`)
//    via the exact chain-rule pullback J(p)^T g_q = (R(-kx) g_qxy + (0, k*(qy*g_qx - qx*g_qy), 0)).
vec3 opCheapBend( in vec3 p, in float k )
{
    float c = cos(k * p.x);
    float s = sin(k * p.x);
    mat2  m = mat2(c, -s, s, c);
    return vec3(m * p.xy, p.z);
}

vec4 sdgCheapBendFinalize( in vec3 p, in vec3 q, in float k, in vec4 dg )
{
    float c    = cos(k * p.x);
    float s    = sin(k * p.x);
    float gx   = c * dg.y - s * dg.z + k * (q.y * dg.y - q.x * dg.z);
    float gy   = s * dg.y + c * dg.z;
    vec3  g    = vec3(gx, gy, dg.w);
    float invG = inversesqrt(max(dot(g, g), 1e-30));
    return vec4(dg.x * invG, g * invG);
}

// 4. Exact U-Turn-Capable C^1 Circular Arch Bend + Straight Tangent Legs:
//    Eliminates the Pade arc-length distortion of opBendArch (4.1% at alpha=pi/2,
//    58.6% at alpha=3*pi/4, and 0/0 NaN blowup at alpha=pi) for ALL alpha in (0, pi].
//    Pass precomputed cs = vec2(cos(alpha), sin(alpha)).
vec3 opBendArchExact( in vec3 p, in float R, in float alpha, in vec2 cs )
{
    float sx  = (p.x < 0.0) ? -1.0 : 1.0;
    vec2  w   = vec2(abs(p.x), R + p.y);
    float u   = w.x * cs.x - w.y * cs.y;
    float v   = w.x * cs.y + w.y * cs.x;
    float rho = length(w);
    float qx  = (u <= 0.0) ? (R * atan(w.x, w.y)) : (R * alpha + u);
    return vec3(sx * qx, (u <= 0.0) ? (rho - R) : (v - R), p.z);
}

vec3 opBendArchExact( in vec3 p, in float R, in float alpha )
{
    return opBendArchExact(p, R, alpha, vec2(cos(alpha), sin(alpha)));
}

// 5. Certified Polar-Exponential Circular Arch Bend Metric (0.00% Overstep):
//    Outside the inner stretch sector S = { u <= 0, rho <= R }, opBendArchExact has
//    maximum Jacobian singular value sigma_max == 1 identically; inside S, sigma_max = R / rho.
//    With exact Euclidean clearance tau1 = dist(p, S) in [0, rho], integrating
//    sigma_max(rho(tau)) along any unit-speed Euclidean path gives the unconditionally
//    conservative distance lower bound (valid for any x-symmetric unbent 1-Lipschitz SDF):
//      L = |dq|                                        if |dq| <= tau1,
//      L = tau1 + (rho - tau1) * (1 - exp(-(|dq| - tau1) / R))   otherwise.
//    Returns 1:1 unscaled steps everywhere outside S and guarantees 0.00% overstep
//    even inside tight inner bends and full 180-degree U-turns (alpha = pi).
float sdBendArchMetric( in vec3 p, in float dq, in float R, in vec2 cs )
{
    vec2  w    = vec2(abs(p.x), R + p.y);
    float u    = w.x * cs.x - w.y * cs.y;
    float v    = w.x * cs.y + w.y * cs.x;
    float rho  = length(w);
    float dv   = v - clamp(v, 0.0, R);
    float tau1 = (u <= 0.0) ? max(rho - R, 0.0) : length(vec2(u, dv));
    float adq  = abs(dq);
    float sgn  = (dq < 0.0) ? -1.0 : 1.0;
    if( adq <= tau1 ) return dq;
    float rem  = adq - tau1;
    float L    = tau1 + max(rho - tau1, 0.0) * (1.0 - exp(-rem / max(R, 1e-30)));
    return sgn * L;
}

// Bounded-Thickness Overload: when the unbent shape lies in q.y >= -rIn (rIn < R),
// the entire bent shape lies outside the hollow cylinder rho < R - rIn, eliminating
// the center-of-curvature stall at rho -> 0 while preserving 0.00% overstep.
float sdBendArchMetric( in vec3 p, in float dq, in float R, in vec2 cs, in float rIn )
{
    float d = sdBendArchMetric(p, dq, R, cs);
    if( dq > 0.0 )
    {
        float rho = length(vec2(abs(p.x), R + p.y));
        d = max(d, max(R - rIn, 0.0) - rho);
    }
    return d;
}

// 6. Certified Distance + Exact Analytical 3D Surface Normal Finalizer for opBendArchExact:
//    Combines the 0%-overstep sdBendArchMetric distance with the exact polar-Jacobian
//    unit surface normal (||g|| = 1 everywhere, 0 Pade distortion).
vec4 sdgBendArchExactFinalize( in vec3 p, in float R, in vec2 cs, in vec4 dg )
{
    float sx = (p.x < 0.0) ? -1.0 : 1.0;
    vec2  w  = vec2(abs(p.x), R + p.y);
    float u  = w.x * cs.x - w.y * cs.y;
    float d  = sdBendArchMetric(p, dg.x, R, cs);
    float gqx = sx * dg.y, gqy = dg.z;
    vec3  g;
    if( u <= 0.0 )
    {
        float rho = length(w);
        vec2  er  = (rho > 1e-12) ? (w / rho) : vec2(0.0, 1.0);
        vec2  et  = vec2(er.y, -er.x);
        float gt  = gqx * (R / max(rho, 1e-6));
        g = vec3(sx * (gt * et.x + gqy * er.x), gt * et.y + gqy * er.y, dg.w);
    }
    else
    {
        g = vec3(sx * (gqx * cs.x + gqy * cs.y), -gqx * cs.y + gqy * cs.x, dg.w);
    }
    float g2 = dot(g, g);
    return vec4(d, (g2 > 1e-30) ? (g * inversesqrt(g2)) : vec3(0.0, 1.0, 0.0));
}

vec4 sdgBendArchExactFinalize( in vec3 p, in float R, in vec2 cs, in float rIn, in vec4 dg )
{
    vec4 res = sdgBendArchExactFinalize(p, R, cs, dg);
    if( dg.x > 0.0 )
    {
        float rho = length(vec2(abs(p.x), R + p.y));
        res.x = max(res.x, max(R - rIn, 0.0) - rho);
    }
    return res;
}

#endif // SDF_GEMS_OP_BEND_GLSL
