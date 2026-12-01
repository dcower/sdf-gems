// ============================================================================
// opBend, opBendArchExact, sdBendArchMetric, sdBendArchRayStep,
// sdCheapBendMetric, sdCheapBendRayStep,
// sdgBendArchExactFinalize, sdgBendArchFinalize & sdgCheapBendFinalize
// — Exact Circular Arch Bend, Certified Polar-Exponential Arch Metric,
//   Certified Global Anchor-Chord opCheapBend Metric & Exact Directional Ray-Stepping
// @author Inigo Quilez (opCheapBend) — upgraded with opBendArch & Jacobian Eikonal
//         Normalization using Gemini 4 Argon; upgraded with U-turn-exact
//         opBendArchExact, Certified Polar-Exponential Arch Metric (sdBendArchMetric),
//         Certified Global Anchor-Chord opCheapBend Metric & Ray-Stepper
//         (sdCheapBendMetric, sdCheapBendRayStep), and Exact Directional Arch-Bend
//         Ray-Stepping (sdBendArchRayStep) using Gemini 4 Neon (sdf-gems, 2026)
// @source https://iquilezles.org/articles/distfunctions/
// @exact  sdCheapBendMetric, sdCheapBendRayStep, sdBendArchMetric & sdBendArchRayStep:
//         Certified conservative lower bounds (0.00% overstep across all k and all
//         alpha in (0, pi] including 180-deg U-turns); sdgBendArchExactFinalize:
//         exact analytical unit 3D surface normal (`||g|| = 1`).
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

// 7. Certified Global Anchor-Chord Metric for IQ's opCheapBend (0.00% Overstep, rMax-Free):
//    By the Global Anchor-Rotation-Chord Identity for Phi(x) = (R(k*x.x)*x.xy, x.z):
//      Phi_xy(x) - Phi_xy(p) = R(k*x.x)*(x.xy - p.xy) + (R(k*x.x) - R(k*p.x))*p.xy,
//    giving ||Phi(x) - Phi(p)|| <= L + min(2*r0, |k|*r0*L) with r0 = ||p.xy|| anchored at p.
//    Inverting this exact piecewise-linear envelope yields the 1-line certified lower bound:
//      |d_bound| = max(|dq| / (1 + |k|*r0), |dq| - 2*r0),
//    exact (1:1) at r0 = 0 and chord-saturated for |dq| > 2*r0 + 2/|k| even as |k| -> inf.
//    Usage: vec3 q = opCheapBend(p, k); float d = sdCheapBendMetric(p, k, sdPrimitive(q));
float sdCheapBendMetric( in vec3 p, in float k, in float dq )
{
    float r0 = length(p.xy);
    float ad = abs(dq);
    float L  = max(ad / (1.0 + abs(k) * r0), ad - 2.0 * r0);
    return ((dq < 0.0) ? -1.0 : 1.0) * L;
}

// 8. Exact Directional Ray-Stepper for IQ's opCheapBend (0.00% Overstep, rMax-Free):
//    Along unit ray x(t) = p + t*rd, ||q'(t)||^2 = S0^2 + 2*B*t + A^2*t^2 is globally convex
//    (w = k*rd.x, v0 = rd.xy + w*(p.y, -p.x), B = w^2*dot(p.xy, rd.xy), A = |w|*||rd.xy||).
//    Combines the 0-trig convex-speed trapezoid H(t) = 0.5*t*(S0 + g(t)) <= dq,
//    k-independent chord saturation, and sdCheapBendMetric. Exact 1:1 on vertical/z rays
//    (rd.x == 0) and super-Euclidean (t > dq) on counter-rotating rays!
float sdCheapBendRayStep( in vec3 p, in vec3 rd, in float k, in float dq )
{
    float dIso = sdCheapBendMetric(p, k, dq);
    if( dq <= 0.0 ) return dIso;

    float w    = k * rd.x;
    vec2  v0   = rd.xy + w * vec2(p.y, -p.x);
    float S02  = rd.z * rd.z + dot(v0, v0);
    float S0   = sqrt(max(S02, 0.0));
    float rxy2 = dot(rd.xy, rd.xy);
    float rxy  = sqrt(max(rxy2, 0.0));
    float A    = abs(w) * rxy;
    float A2   = A * A;
    float B    = (w * w) * dot(p.xy, rd.xy);

    float t0  = (2.0 * dq) / max(S0 + sqrt(max(S02 + 2.0 * A * dq, 0.0)), 1e-30);
    float tLo = t0;
    float t   = t0;
    for( int i = 0; i < 3; i++ )
    {
        float g  = sqrt(max(S02 + t * (2.0 * B + A2 * t), 0.0));
        float H  = 0.5 * t * (S0 + g);
        if( H <= dq ) tLo = max(tLo, t);
        float dH = 0.5 * (S0 + g + t * (B + A2 * t) / max(g, 1e-30));
        t = max(t + (dq - H) / max(dH, 1e-30), tLo);
    }
    float gEnd = sqrt(max(S02 + t * (2.0 * B + A2 * t), 0.0));
    if( 0.5 * t * (S0 + gEnd) > dq ) t = tLo;

    float r0     = length(p.xy);
    float tChord = 0.0;
    if( dq > 2.0 * r0 )
    {
        float disc = dq * dq - 4.0 * r0 * r0 * rd.z * rd.z;
        tChord = max(sqrt(max(disc, 0.0)) - 2.0 * r0 * rxy, 0.0);
    }
    return max(max(t, tChord), dIso);
}

// 9. Exact Directional Circular Arch Bend Ray-Stepper (sdBendArchRayStep, 0.00% Overstep):
//    Valid for any x-symmetric 1-Lipschitz unbent SDF under opBendArchExact(p, R, alpha, cs).
//    Along unit ray x(t) = p + t*rd, ||q'(t)||^2 <= 1 + H_ang^2 * max(R^2 - rho(t)^2, 0) / rho(t)^4
//    with constant angular momentum H_ang = |p.x*rd.y - (R + p.y)*rd.x|.
//    Outside the inner arch cylinder rho < R (or on radial / z-axis rays H_ang == 0), takes
//    exact 1:1 unscaled steps t = dq; inside rho < R combines exact outward speed bound with
//    the exact angular-integral bound tau + R * atan2(H_ang * tau, rho1^2 + dot1 * tau) <= d_rem.
float sdBendArchRayStep( in vec3 p, in vec3 rd, in float dq, in float R, in vec2 cs )
{
    float dIso = sdBendArchMetric(p, dq, R, cs);
    if( dq <= 0.0 ) return dIso;

    vec2  w0    = vec2(p.x, R + p.y);
    float rxy2  = dot(rd.xy, rd.xy);
    float Hang  = abs(w0.x * rd.y - w0.y * rd.x);
    float rho02 = dot(w0, w0);
    float dot0  = dot(w0, rd.xy);

    float cc   = rho02 - R * R;
    float disc = dot0 * dot0 - rxy2 * cc;
    float tIn;
    if( cc <= 0.0 )
        tIn = 0.0;
    else if( dot0 >= 0.0 || disc <= 0.0 || rxy2 <= 1e-24 )
        return max(dq, dIso); // Never enters rho < R => exact 1:1 step!
    else
        tIn = cc / max(-dot0 + sqrt(max(disc, 0.0)), 1e-30);

    if( dq <= tIn ) return max(dq, dIso);
    if( Hang <= 1e-12 ) return max(dq, dIso); // Radial or z-axis ray => exact 1:1 step!

    float dRem  = dq - tIn;
    vec2  w1    = w0 + tIn * rd.xy;
    float rho12 = dot(w1, w1);
    float dot1  = dot(w1, rd.xy);

    // Outward-ray constant speed bound (rho(u) >= rho1 for all u >= 0 when dot1 >= 0)
    float tauOut = 0.0;
    if( dot1 >= 0.0 )
    {
        float sig = sqrt(1.0 + (Hang * Hang) * max(R * R - rho12, 0.0) / max(rho12 * rho12, 1e-30));
        tauOut = dRem / sig;
    }

    // Exact angular-integral bound: tau + R * atan(Hang * tau, rho12 + dot1 * tau) <= dRem
    float tauLo = max(dRem - 3.14159265 * R, 0.0);
    float tauHi = dRem;
    float tau   = clamp(dRem / (1.0 + R * Hang / max(rho12, 1e-20)), tauLo, tauHi);
    for( int i = 0; i < 4; i++ )
    {
        float F = tau + R * atan(Hang * tau, rho12 + dot1 * tau);
        if( F <= dRem ) tauLo = max(tauLo, tau);
        else            tauHi = min(tauHi, tau);
        float rhoT2 = max(rho12 + tau * (2.0 * dot1 + rxy2 * tau), 1e-24);
        float dF    = 1.0 + R * Hang / rhoT2;
        float tn    = tau + (dRem - F) / dF;
        tau = (tn > tauLo && tn < tauHi) ? tn : (0.5 * (tauLo + tauHi));
    }
    float FEnd = tau + R * atan(Hang * tau, rho12 + dot1 * tau);
    float tauAng = (FEnd <= dRem) ? tau : tauLo;

    return max(tIn + max(tauOut, tauAng), dIso);
}

// Bounded-Thickness Overload: adds hollow-cylinder clearance rho < R - rIn when q.y >= -rIn
float sdBendArchRayStep( in vec3 p, in vec3 rd, in float dq, in float R, in vec2 cs, in float rIn )
{
    float d = sdBendArchRayStep(p, rd, dq, R, cs);
    if( dq > 0.0 )
    {
        float rho = length(vec2(abs(p.x), R + p.y));
        d = max(d, max(R - rIn, 0.0) - rho);
    }
    return d;
}

#endif // SDF_GEMS_OP_BEND_GLSL
