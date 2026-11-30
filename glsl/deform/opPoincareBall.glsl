#ifndef SDF_GEMS_HAS_OPPOINCAREBALL
#define SDF_GEMS_HAS_OPPOINCAREBALL

#include "../common/common.glsl"

/**
 * @name Poincaré Ball Hyperbolic Operations
 * @category deform
 * @author Gemini 4 Argon (research & mathematical design), Gemini 3.1 Pro (initial implementation),
 *         and Gemini 4 Neon (Exact Directional Hyperbolic-Ball Exit Ray-Stepping `sdPoincareRayStep`,
 *         True Exact Euclidean Geodesic-Ball SDF `sdPoincareGeodesicBallExact`, and Horosphere SDF, 2026)
 * 
 * Wave 2 Track 4: Globally 1-Lipschitz Poincaré Ball Secant Metric, 0-Trig Möbius Translations,
 * Exact Directional Hyperbolic-Ball Exit Ray-Stepping, and Exact Euclidean Geodesic Spheres & Horospheres.
 */

// 1. Exact Radial Hyperbolic-Ball Secant Theorem
float sdPoincareMetric(float dH, float r, float R) {
    float r_R = r / R;
    float t = tanh(0.5 * dH);
    float t_abs = abs(t);
    return R * (1.0 - r_R * r_R) * t / (1.0 + r_R * t_abs);
}

// 2. Exact Euclidean 1-jet conversion from Hyperbolic 1-jet
vec4 sdgPoincareFinalize(vec3 p, vec4 dgH, float R) {
    float r = length(p);
    float r_R = r / R;
    float dH = dgH.x;
    vec3 gradH = dgH.yzw;

    float t = tanh(0.5 * dH);
    float t_abs = abs(t);

    float num = 1.0 - r_R * r_R;
    float den = 1.0 + r_R * t_abs;
    float dE = R * num * t / den;

    float dt_ddH = 0.5 * (1.0 - t * t);
    float dt_abs_ddH = sign(dH) * dt_ddH;

    float dE_ddH = R * num * (dt_ddH * den - t * r_R * dt_abs_ddH) / (den * den);

    float dnum_dr = -2.0 * r_R / R;
    float dden_dr = t_abs / R;
    float dE_dr = R * t * (dnum_dr * den - num * dden_dr) / (den * den);

    vec3 grad_r = (r > 0.0) ? (p / r) : vec3(0.0);
    vec3 gradE = dE_ddH * gradH + dE_dr * grad_r;

    return vec4(dE, gradE);
}

// 3. Ungar's 0-trig Möbius gyrovector translation
vec3 opMobiusTranslate(vec3 p, vec3 a, float R) {
    float R2 = R * R;
    float pa = dot(p, a);
    float p2 = dot(p, p);
    float a2 = dot(a, a);
    
    vec3 num = (R2 + 2.0 * pa + a2) * p + (R2 - p2) * a;
    float den = R2 * R2 + 2.0 * R2 * pa + p2 * a2;
    return (R2 / den) * num;
}

// 4. Exact Euclidean SDF of a hyperbolic geodesic sphere
float sdPoincareGeodesicBall(vec3 p, vec3 c, float rH, float R) {
    vec3 pTrans = opMobiusTranslate(p, -c, R);
    float rTrans = length(pTrans);
    
    float tH = tanh(0.5 * rH);
    float rT = rTrans / R;
    float t = (rT - tH) / (1.0 - rT * tH);
    float t_abs = abs(t);
    
    float r = length(p);
    float r_R = r / R;
    
    return R * (1.0 - r_R * r_R) * t / (1.0 + r_R * t_abs);
}

// 5. 3D Hyperbolic Order-5 Cubic Honeycomb {4, 3, 5}
float sdPoincareHoneycomb435(vec3 p, float rTubeH, float R) {
    float r_orig = length(p);
    float r_clip = 0.88 * R;
    float r_eval = min(r_orig, r_clip);
    vec3 p_eval = (r_orig > 0.0) ? (p / r_orig * r_eval) : p;
    
    float phi = 1.618033988749895;
    float rS2 = 2.0 * phi * R * R;
    vec3 cS = vec3(sqrt(2.0 * phi + 1.0) * R, 0.0, 0.0);
    
    vec3 pf = p_eval;
    for(int i = 0; i < 5; i++) {
        pf = abs(pf);
        if (pf.x < pf.y) pf.xy = pf.yx;
        if (pf.x < pf.z) pf.xz = pf.zx;
        if (pf.y < pf.z) pf.yz = pf.zy;
        
        vec3 diff = pf - cS;
        float d2 = dot(diff, diff);
        if (d2 < rS2) {
            pf = cS + diff * (rS2 / d2);
        }
    }
    
    float denom = max(R * R - dot(pf, pf), 1e-12);
    
    float s0 = 1.41421356237 * R * (pf.x - pf.y) / denom;
    float s0_alt = 1.41421356237 * R * (pf.x - pf.z) / denom;
    float s3 = R * (dot(pf - cS, pf - cS) - rS2) / (sqrt(rS2) * denom);
    
    float sinh_dH_0 = sqrt(s0 * s0 + s3 * s3 + 1.61803398875 * s0 * s3) / 0.58778525229;
    float sinh_dH_alt = sqrt(s0_alt * s0_alt + s3 * s3 + 1.61803398875 * s0_alt * s3) / 0.58778525229;
    
    float sinh_dH = min(sinh_dH_0, sinh_dH_alt);
    float dH = log(sinh_dH + sqrt(sinh_dH * sinh_dH + 1.0));
    
    float dE_at_clip = sdPoincareMetric(dH - rTubeH, r_eval, R);
    
    if (r_orig > r_clip) {
        return length(vec2(max(dE_at_clip, 0.0), r_orig - r_clip));
    }
    return max(dE_at_clip, r_orig - r_clip);
}

// 6. Exact Directional Hyperbolic-Ball Exit Ray Step (0.0% Overstep):
//    In the Poincare ball B^3_R, the empty hyperbolic ball B_H(p, dH) around query point p
//    is an EXACT off-center Euclidean ball B_E(c_E, r_E) shifted toward the origin:
//      c_E = ((1 - t^2) / (1 - rho^2 * t^2)) * p,   r_E = ((1 - rho^2) / (1 - rho^2 * t^2)) * R * t,
//    where rho = |p| / R and t = tanh(dH / 2).
//    Whereas isotropic sdPoincareMetric(dH, |p|, R) steps by the worst-case outward clearance
//    r_E - |p - c_E| = R*(1 - rho^2)*t / (1 + rho*t), a ray x(s) = p + s*rd (|rd| = 1)
//    can advance all the way to the exact exit of B_E(c_E, r_E):
//      s = R*(1 - rho^2)*t * (b + sqrt(b^2 + 1 - rho^2*t^2)) / (1 - rho^2*t^2),   b = -t*(p.rd)/R.
//    Cancellation-free in both half-spaces (b < 0 uses conjugate rationalization).
//    Strictly >= sdPoincareMetric for all directions, reaching (1 + rho*t)/(1 - rho*t) speedup inward!
float sdPoincareRayStep( in vec3 p, in vec3 rd, in float dH, in float R )
{
    float rho2 = dot(p, p) / (R * R);
    float omr2 = 1.0 - rho2;
    if( dH <= 0.0 || omr2 <= 0.0 )
        return (omr2 > 0.0) ? sdPoincareMetric(dH, sqrt(rho2) * R, R) : 0.0;
    float t   = tanh(0.5 * dH);
    float t2  = t * t;
    float b   = -t * dot(p, rd) / R;
    float d1  = max(1.0 - rho2 * t2, 1e-30);
    float rad = sqrt(b * b + d1);
    float num = R * omr2 * t;
    return (b < 0.0) ? (num / max(rad - b, 1e-30))
                     : (num * (b + rad) / d1);
}

// 7. True Exact Euclidean SDF & Unit Gradient of a Hyperbolic Geodesic Sphere B_H(c, rH):
//    Replaces the non-unit-gradient bound sdPoincareGeodesicBall with the exact off-center
//    Euclidean ball B_E(c_E, r_E) (||grad d|| = 1 everywhere in R^3, including |p| >= R,
//    0 Mobius translations, 1 sqrt).
vec4 sdgPoincareGeodesicBallExact( in vec3 p, in vec3 c, in float rH, in float R )
{
    float R2   = R * R;
    float tH   = tanh(0.5 * max(rH, 0.0));
    float tH2  = tH * tH;
    float c2   = min(dot(c, c) / R2, 1.0 - 1e-7);
    float den  = max(1.0 - c2 * tH2, 1e-30);
    vec3  cE   = ((1.0 - tH2) / den) * c;
    float rE   = ((1.0 - c2) / den) * R * tH;
    vec3  v    = p - cE;
    float l2   = dot(v, v);
    if( l2 > 1e-24 )
    {
        float invL = inversesqrt(l2);
        return vec4(l2 * invL - rE, v * invL);
    }
    return vec4(-rE, 1.0, 0.0, 0.0);
}

float sdPoincareGeodesicBallExact( in vec3 p, in vec3 c, in float rH, in float R )
{
    return sdgPoincareGeodesicBallExact(p, c, rH, R).x;
}

// 8. Exact Euclidean SDF & Unit Gradient of a Hyperbolic Horosphere:
//    Tangent to the ideal boundary sphere |x| = R at unit direction u, with signed hyperbolic
//    Busemann offset h (h = 0 passes through origin; h > 0 shrinks toward ideal point R*u).
//    Exact Euclidean sphere of radius rE = R / (1 + exp(h)) centered at cE = (R - rE) * u.
vec4 sdgPoincareHorosphere( in vec3 p, in vec3 u, in float h, in float R )
{
    float rE = R / (1.0 + exp(clamp(h, -40.0, 40.0)));
    vec3  cE = (R - rE) * u;
    vec3  v  = p - cE;
    float l2 = dot(v, v);
    if( l2 > 1e-24 )
    {
        float invL = inversesqrt(l2);
        return vec4(l2 * invL - rE, v * invL);
    }
    return vec4(-rE, u);
}

float sdPoincareHorosphere( in vec3 p, in vec3 u, in float h, in float R )
{
    return sdgPoincareHorosphere(p, u, h, R).x;
}

// 9. Raw Hyperbolic Distance d_H for the {4, 3, 5} Order-5 Cubic Honeycomb (for sdPoincareRayStep):
//    Returns the exact signed hyperbolic distance d_H - rTubeH inside B^3_R so raymarchers can
//    advance via sdPoincareRayStep(p, rd, dH, R) instead of isotropic sdPoincareMetric.
float sdPoincareHoneycomb435H( in vec3 p, in float rTubeH, in float R )
{
    const float phi = 1.618033988749895;
    float rS2 = 2.0 * phi * R * R;
    vec3  cS  = vec3(sqrt(2.0 * phi + 1.0) * R, 0.0, 0.0);

    vec3 pf = p;
    for( int i = 0; i < 6; i++ )
    {
        pf = abs(pf);
        if( pf.x < pf.y ) pf.xy = pf.yx;
        if( pf.x < pf.z ) pf.xz = pf.zx;
        if( pf.y < pf.z ) pf.yz = pf.zy;
        vec3  diff = pf - cS;
        float d2   = dot(diff, diff);
        if( d2 < rS2 ) pf = cS + diff * (rS2 / d2);
    }

    float denom      = max(R * R - dot(pf, pf), 1e-12);
    float s0         = 1.41421356237 * R * (pf.x - pf.y) / denom;
    float s0_alt     = 1.41421356237 * R * (pf.x - pf.z) / denom;
    float s3         = R * (dot(pf - cS, pf - cS) - rS2) / (sqrt(rS2) * denom);
    float sinh_dH_0  = sqrt(s0 * s0 + s3 * s3 + 1.61803398875 * s0 * s3) / 0.58778525229;
    float sinh_dH_a  = sqrt(s0_alt * s0_alt + s3 * s3 + 1.61803398875 * s0_alt * s3) / 0.58778525229;
    float sinh_dH    = min(sinh_dH_0, sinh_dH_a);
    return log(sinh_dH + sqrt(sinh_dH * sinh_dH + 1.0)) - rTubeH;
}

#endif // SDF_GEMS_HAS_OPPOINCAREBALL
