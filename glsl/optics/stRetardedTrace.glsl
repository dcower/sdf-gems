// ============================================================================
// stRetardedTrace — retarded-time sphere tracing: SDFs seen at a finite speed of light (c = 1)
//
//   A camera pixel at event (ro, t0) looks along the PAST null ray
//       x(l) = ro + l rd,   t(l) = t0 - l,   l >= 0,  |rd| = 1.
//   A rigidly moving body with rest shape d0 has the spacetime field d(x, t) = d0(q(x, t)), q = body-frame point.
//   Along the null ray q(l) is a curve with speed |dq/dl| = |rd + u(x, t)| (u = velocity of the body point under x),
//   so any step s with  integral_0^s |dq/dl| <= d0(q)  cannot cross the surface.
//
//   stRetardedStep        first order:  s = d / (1 + speedMax)
//   stRetardedStep2       second order: s = 2 d / (S + sqrt(S^2 + 2 A d)),  S = current |dq/dl|, A >= |d^2 q / dl^2|
//   stGalileanAim         uniform Galilean translation: the body-frame ray is the straight line along rd + v
//   stLorentzBoost / stLorentzToRest / stDoppler / stNormalToCamera / stSnapshotToRest
//                         uniform special-relativistic motion: trace the static SDF in the rest frame
//   stRotatingLocalStep / stRotatingStep / stRotatingChordStep / stRotatingConvexStep
//                         rigid rotation: local, chord-saturated (W -> inf safe), and concave-secant convex steps
//   stOscillatingChordStep / stOscillatingConvexStep
//                         rigid oscillation: excursion-saturated (w -> inf safe) and supporting-plane convex steps
//   stTraceMovingBox*, stTraceRotatingBox, stTraceOscillatingBox
//                         concrete marchers for a rounded box (shape = vec4(half extents, rounding radius);
//                         vec4(0, 0, 0, R) is a sphere). They return vec2(l, steps) or vec4(l, steps, D, l_rest);
//                         l < 0 means no hit.
//
// @author Claude Fable 5.2 (sdf-gems, 2026); upgraded with Frequency/Spin-Independent Chord-Saturated
//         & Convex Supporting-Plane Retarded Ray-Stepping (stOscillatingChordStep, stOscillatingConvexStep,
//         stRotatingChordStep, stRotatingConvexStep) using Gemini 4 Neon (sdf-gems, 2026).
// @exact  Uniform motion (Galilean re-aim, Lorentz rest-frame trace): same hit as a static sphere trace of the exact
//         rest SDF along the transformed ray (measured against closed forms, see docs/optics/stRetardedTrace.md).
//         Rotation / oscillation / generic steps: conservative bounds (0 overstep measured), not exact.
//         Physics: only the Lorentz path is physically exact; Galilean translation, rigid rotation and rigid
//         oscillation are kinematic light-delay models (and unphysical where a surface speed reaches 1).
// ============================================================================

#ifndef SDF_GEMS_ST_RETARDED_TRACE_GLSL
#define SDF_GEMS_ST_RETARDED_TRACE_GLSL

#ifndef ST_MAX_STEPS
#define ST_MAX_STEPS 512
#endif
#ifndef ST_HIT_EPS
#define ST_HIT_EPS 2e-5
#endif

// Exact SDF of a rounded box, shape = (half extents, rounding radius). shape = (0, 0, 0, R) is a sphere.
float stSdRoundBox( in vec3 q, in vec4 shape )
{
    vec3 a = abs(q) - shape.xyz;
    return length(max(a, 0.0)) + min(max(a.x, max(a.y, a.z)), 0.0) - shape.w;
}

// Exact SDF + unit outward gradient of a rounded box, vec4(d, n.xyz).
vec4 stSdgRoundBox( in vec3 q, in vec4 shape )
{
    vec3  w = abs(q) - shape.xyz;
    vec3  s = vec3((q.x < 0.0) ? -1.0 : 1.0, (q.y < 0.0) ? -1.0 : 1.0, (q.z < 0.0) ? -1.0 : 1.0);
    float g = max(w.x, max(w.y, w.z));
    vec3  p = max(w, 0.0);
    float l = length(p);
    vec3  n;
    if( g > 0.0 )
    {
        n = (l > 1e-20) ? (s * (p / l)) : vec3(1.0, 0.0, 0.0);
        return vec4(l - shape.w, n);
    }
    n = (w.x >= w.y && w.x >= w.z) ? vec3(s.x, 0.0, 0.0)
      : (w.y >= w.z)               ? vec3(0.0, s.y, 0.0)
                                   : vec3(0.0, 0.0, s.z);
    return vec4(g - shape.w, n);
}

// Rodrigues rotation of p about the unit axis n by angle ang.
vec3 stRotateAxis( in vec3 p, in vec3 n, in float ang )
{
    float c = cos(ang), s = sin(ang);
    return p * c + cross(n, p) * s + n * (dot(n, p) * (1.0 - c));
}

// ---------------------------------------------------------------------------------------------------------------
// Generic conservative steps along the past null ray
// ---------------------------------------------------------------------------------------------------------------

// First order: every body point under the ray moves slower than speedMax, so |dq/dl| <= 1 + speedMax.
float stRetardedStep( in float d, in float speedMax )
{
    return max(d, 0.0) / (1.0 + speedMax);
}

// Second order: `speed` = |dq/dl| at the current sample (exact, or an upper bound), `accel` >= |d^2 q / dl^2| ahead.
// Largest s with speed * s + accel * s^2 / 2 <= d, written without cancellation. accel = 0 gives d / speed.
float stRetardedStep2( in float d, in float speed, in float accel )
{
    float h = max(d, 0.0);
    return 2.0 * h / max(speed + sqrt(speed * speed + 2.0 * accel * h), 1e-30);
}

// ---------------------------------------------------------------------------------------------------------------
// (a) Uniform Galilean translation, body centre c0 + v t: d(x, t) = d0(x - c0 - v t)
// ---------------------------------------------------------------------------------------------------------------

// Body-frame ray. Returns k = |rd + v|: body-frame arc length = k * l (classical aberration).
float stGalileanAim( in vec3 ro, in float t0, in vec3 rd, in vec3 c0, in vec3 v, out vec3 roB, out vec3 rdB )
{
    vec3  u = rd + v;
    float k = length(u);
    roB = ro - c0 - v * t0;
    rdB = (k > 0.0) ? u / k : rd;
    return k;
}

// Exact: ordinary unit-step sphere tracing along the re-aimed ray.
vec2 stTraceMovingBoxGalilean( in vec3 ro, in float t0, in vec3 rd, in vec3 c0, in vec3 v, in vec4 shape, in float lMax )
{
    vec3 roB, rdB;
    float k = stGalileanAim(ro, t0, rd, c0, v, roB, rdB);
    float sMax = lMax * k, s = 0.0;
    for( int i = 0; i < ST_MAX_STEPS; i++ )
    {
        float h = stSdRoundBox(roB + s * rdB, shape);
        if( h < ST_HIT_EPS ) return vec2(s / max(k, 1e-30), float(i));
        s += h;
        if( s > sMax ) return vec2(-1.0, float(i + 1));
    }
    return vec2(-1.0, float(ST_MAX_STEPS));
}

// Conservative: camera-frame march of d(x, t) with the first-order step d / (1 + |v|).
vec2 stTraceMovingBoxRetarded( in vec3 ro, in float t0, in vec3 rd, in vec3 c0, in vec3 v, in vec4 shape, in float lMax )
{
    float sp = length(v), l = 0.0;
    for( int i = 0; i < ST_MAX_STEPS; i++ )
    {
        float h = stSdRoundBox(ro + l * rd - c0 - v * (t0 - l), shape);
        if( h < ST_HIT_EPS ) return vec2(l, float(i));
        l += stRetardedStep(h, sp);
        if( l > lMax ) return vec2(-1.0, float(i + 1));
    }
    return vec2(-1.0, float(ST_MAX_STEPS));
}

// ---------------------------------------------------------------------------------------------------------------
// (b) Uniform special-relativistic motion, velocity v (|v| < 1). Rest frame S': x' = x + g^2/(g+1) (x.v) v - g v t,
//     t' = g (t - v.x). The body is static in S' (its origin passes the camera-frame origin at t = 0).
// ---------------------------------------------------------------------------------------------------------------

float stGamma( in vec3 v )
{
    float b = length(v);
    return inversesqrt(max((1.0 - b) * (1.0 + b), 1e-12));
}

// Lorentz boost of the event e = (x, t) into the frame moving with velocity v. Inverse: stLorentzBoost(e', -v).
vec4 stLorentzBoost( in vec4 e, in vec3 v )
{
    float g  = stGamma(v);
    float xv = dot(e.xyz, v);
    return vec4(e.xyz + (g * g / (g + 1.0) * xv - g * e.w) * v, g * (e.w - xv));
}

// Doppler factor D = (observed frequency) / (rest-frame frequency) for a camera looking along rd at a body with
// velocity v: D = 1 / (gamma (1 + v.rd)). Radiance scales as D^3 (D^4 bolometric): relativistic beaming.
float stDoppler( in vec3 rd, in vec3 v )
{
    return 1.0 / (stGamma(v) * (1.0 + dot(v, rd)));
}

// Past null ray (ro, t0, rd) -> rest frame (roR, tR, rdR), rdR unit (relativistic aberration).
// Returns D; rest-frame ray parameter l' = l / D.
float stLorentzToRest( in vec3 ro, in float t0, in vec3 rd, in vec3 v, out vec3 roR, out float tR, out vec3 rdR )
{
    float g  = stGamma(v);
    vec4  e  = stLorentzBoost(vec4(ro, t0), v);
    float D  = 1.0 / (g * (1.0 + dot(v, rd)));
    roR = e.xyz;
    tR  = e.w;
    rdR = normalize(rd + (g * g / (g + 1.0) * dot(rd, v) + g) * v);
    return D;
}

// Rest-frame surface normal -> normal of the (Lorentz-contracted) constant-t surface in the camera frame.
vec3 stNormalToCamera( in vec3 nR, in vec3 v )
{
    float g = stGamma(v);
    return normalize(nR + (g * g / (g + 1.0) * dot(nR, v)) * v);
}

// "Snapshot" (infinite light speed) ray: the contracted body frozen at camera time t0, mapped to rest coordinates.
// Returns k = |d x'/dl|: rest-coordinate arc length = k * l. Not what a camera sees; provided for comparison.
float stSnapshotToRest( in vec3 ro, in float t0, in vec3 rd, in vec3 v, out vec3 roR, out vec3 rdR )
{
    float g = stGamma(v);
    float a = g * g / (g + 1.0);
    vec3  u = rd + a * dot(rd, v) * v;
    float k = length(u);
    roR = ro + (a * dot(ro, v) - g * t0) * v;
    rdR = u / k;
    return k;
}

// Exact rest-frame trace of a rounded box centred at cR in the rest frame (no rotation).
// Returns vec4(l, steps, D, l'): camera-frame hit ro + l rd at time t0 - l; rest-frame hit roR + l' rdR.
vec4 stTraceMovingBoxLorentz( in vec3 ro, in float t0, in vec3 rd, in vec3 v, in vec3 cR, in vec4 shape, in float lMax )
{
    vec3 roR, rdR; float tR;
    float D = stLorentzToRest(ro, t0, rd, v, roR, tR, rdR);
    float sMax = lMax / D, s = 0.0;
    roR -= cR;
    for( int i = 0; i < ST_MAX_STEPS; i++ )
    {
        float h = stSdRoundBox(roR + s * rdR, shape);
        if( h < ST_HIT_EPS ) return vec4(s * D, float(i), D, s);
        s += h;
        if( s > sMax ) return vec4(-1.0, float(i + 1), D, -1.0);
    }
    return vec4(-1.0, float(ST_MAX_STEPS), D, -1.0);
}

// Snapshot (infinite c) trace of the same body: the contracted shape at camera time t0. Returns vec2(l, steps).
vec2 stTraceMovingBoxSnapshot( in vec3 ro, in float t0, in vec3 rd, in vec3 v, in vec3 cR, in vec4 shape, in float lMax )
{
    vec3 roR, rdR;
    float k = stSnapshotToRest(ro, t0, rd, v, roR, rdR);
    float sMax = lMax * k, s = 0.0;
    roR -= cR;
    for( int i = 0; i < ST_MAX_STEPS; i++ )
    {
        float h = stSdRoundBox(roR + s * rdR, shape);
        if( h < ST_HIT_EPS ) return vec2(s / k, float(i));
        s += h;
        if( s > sMax ) return vec2(-1.0, float(i + 1));
    }
    return vec2(-1.0, float(ST_MAX_STEPS));
}

// ---------------------------------------------------------------------------------------------------------------
// (c) Rigid rotation about the unit axis n through the origin, angular velocity W: d(x, t) = d0(R(n, -W t) x - cB)
//     dq/dl = R (rd + W n x x) and d/dl (rd + W n x x) = W n x rd is CONSTANT along the ray.
// ---------------------------------------------------------------------------------------------------------------

// Local step from the axis distance rho of the current sample. sinAxis = |n x rd| (<= 1; pass 1.0 if unknown):
// the axis distance grows by at most sinAxis per unit l, so |dq/dl| <= 1 + |W| (rho + sinAxis s).
float stRotatingLocalStep( in float d, in float rho, in float W, in float sinAxis )
{
    return stRetardedStep2(d, 1.0 + abs(W) * rho, abs(W) * sinAxis);
}

// Tighter local step from the exact body-frame ray speed |rd + W n x x| (which can be < 1 when the ray runs
// against the rotation) and its exact rate |W n x rd|.
float stRotatingStep( in float d, in vec3 x, in vec3 rd, in vec3 n, in float W )
{
    return stRetardedStep2(d, length(rd + W * cross(n, x)), abs(W) * length(cross(n, rd)));
}

// mode 0: global bound 1 + |W| rB; mode 1: stRotatingLocalStep; mode 2: stRotatingStep.
// cB = body-frame offset of the box centre from the axis point. All modes march only inside the (rotation
// invariant) bounding sphere |x| <= rB = |cB| + |half extents| + rounding. Returns vec2(l, steps).
vec2 stTraceRotatingBox( in vec3 ro, in float t0, in vec3 rd, in vec3 n, in float W, in vec3 cB, in vec4 shape, in int mode )
{
    float rB = length(cB) + length(shape.xyz) + shape.w;
    float b  = dot(ro, rd);
    float h2 = (rB * rB) - (dot(ro, ro) - b * b);
    if( h2 <= 0.0 ) return vec2(-1.0, 0.0);
    float hh = sqrt(h2);
    float l  = max(-b - hh, 0.0), l1 = -b + hh;
    if( l1 <= 0.0 ) return vec2(-1.0, 0.0);
    float sinAxis = length(cross(n, rd));
    float aW = abs(W);
    for( int i = 0; i < ST_MAX_STEPS; i++ )
    {
        vec3  x = ro + l * rd;
        float h = stSdRoundBox(stRotateAxis(x, n, -W * (t0 - l)) - cB, shape);
        if( h < ST_HIT_EPS ) return vec2(l, float(i));
        if( mode == 0 )      l += stRetardedStep(h, aW * rB);
        else if( mode == 1 ) l += stRotatingLocalStep(h, length(x - n * dot(n, x)), W, sinAxis);
        else                 l += stRetardedStep2(h, length(rd + W * cross(n, x)), aW * sinAxis);
        if( l > l1 ) return vec2(-1.0, float(i + 1));
    }
    return vec2(-1.0, float(ST_MAX_STEPS));
}

// ---------------------------------------------------------------------------------------------------------------
// (d) Rigid oscillation, body centre A sin(w t): d(x, t) = d0(x - A sin(w t))
//     dq/dl = rd + A w cos(w t),  |d^2 q / dl^2| <= |A| w^2.
// ---------------------------------------------------------------------------------------------------------------

// mode 0: global bound 1 + |A| w; mode 1: second-order step from the exact current speed. Returns vec2(l, steps).
vec2 stTraceOscillatingBox( in vec3 ro, in float t0, in vec3 rd, in vec3 A, in float w, in vec4 shape, in float lMax, in int mode )
{
    float aw = length(A) * abs(w), l = 0.0;
    for( int i = 0; i < ST_MAX_STEPS; i++ )
    {
        float ph = w * (t0 - l);
        float h  = stSdRoundBox(ro + l * rd - A * sin(ph), shape);
        if( h < ST_HIT_EPS ) return vec2(l, float(i));
        if( mode == 0 ) l += stRetardedStep(h, aw);
        else            l += stRetardedStep2(h, length(rd + A * (w * cos(ph))), aw * abs(w));
        if( l > lMax ) return vec2(-1.0, float(i + 1));
    }
    return vec2(-1.0, float(ST_MAX_STEPS));
}

// ---------------------------------------------------------------------------------------------------------------
// (e) Chord-Saturated (Frequency/Spin-Independent) & Convex Supporting-Plane Retarded Steps (0.0% Overstep)
// ---------------------------------------------------------------------------------------------------------------

// Oscillating body (any SDF, convex or non-convex): combines the phase-aware 2nd-order step with the exact
// convex-rectangle corner bound on ||s*rd + A*(sin(ph) - sin(ph - w*s))|| <= d over u in [sin(ph)-1, sin(ph)+1].
// Completely immune to high-frequency (w -> inf) Taylor collapse whenever d > |A|*(1 + |sin(ph)|)!
float stOscillatingChordStep( in float d, in vec3 rd, in vec3 A, in float w, in float ph )
{
    if( d <= 0.0 ) return 0.0;
    float a = length(A);
    if( a <= 1e-12 ) return d;
    float sOld = stRetardedStep2(d, length(rd + A * (w * cos(ph))), a * w * w);
    vec3  ah   = A / a;
    float rPar = dot(rd, ah);
    float rPer2 = max(1.0 - rPar * rPar, 0.0);
    float sp   = sin(ph);
    float u0   = sp + 1.0, u1 = sp - 1.0;
    float sSat = 1e20;
    for( int k = 0; k < 2; k++ )
    {
        float au   = a * ((k == 0) ? u0 : u1);
        float disc = d * d - (au * au) * rPer2;
        if( d > abs(au) && disc > 0.0 )
        {
            float den = au * rPar + sqrt(disc);
            sSat = (den > 1e-20) ? min(sSat, (d * d - au * au) / den) : 0.0;
        }
        else
        {
            sSat = 0.0;
        }
    }
    return max(sOld, sSat);
}

// Oscillating CONVEX body (exact body-frame 1-jet dgB = vec4(d, nB)):
// Projects retarded motion onto the supporting plane normal nB, yielding BOTH:
//   (1) frequency-independent excursion-saturated jump (d - (|nB.A| - (nB.A)sin(ph))) / (-nB.rd)
//       with 1-step infinite-miss certification (1e20) whenever nB.rd >= 0 and d > M_osc;
//   (2) phase-aware 2nd-order supporting-plane Citardauq jump;
// combined via max with stOscillatingChordStep. 0.0% overstep.
float stOscillatingConvexStep( in vec4 dgB, in vec3 rd, in vec3 A, in float w, in float ph )
{
    float d = dgB.x;
    if( d <= 0.0 ) return 0.0;
    float vn   = dot(dgB.yzw, rd);
    float an   = dot(dgB.yzw, A);
    float aan  = abs(an);
    float sp   = sin(ph), cp = cos(ph);
    float mOsc = aan - an * sp;
    float sSat = 0.0;
    if( d > mOsc )
        sSat = (vn < -1e-12 * max(d - mOsc, 1.0)) ? min((d - mOsc) / (-vn), 1e20) : 1e20;

    float g0  = vn + an * (w * cp);
    float acc = aan * w * w;
    float sLoc;
    if( acc <= 1e-20 )
    {
        sLoc = (g0 < -1e-12 * max(d, 1.0)) ? min(d / (-g0), 1e20) : 1e20;
    }
    else
    {
        float sq  = sqrt(g0 * g0 + 2.0 * acc * d);
        float den = (g0 <= 0.0) ? (sq - g0) : ((2.0 * acc * d) / max(sq + g0, 1e-30));
        sLoc = (den > 1e-20) ? min((2.0 * d) / den, 1e20) : 1e20;
    }
    return min(max(max(sSat, sLoc), stOscillatingChordStep(d, rd, A, w, ph)), 1e20);
}

// Rotating body (any SDF, convex or non-convex): combines stRotatingStep with the spin-independent
// (W -> inf safe) cylindrical-chord saturation bound s^2 + 4*rho0*sinAxis*s + 4*rho0^2 <= d^2.
float stRotatingChordStep( in float d, in vec3 x, in vec3 rd, in vec3 n, in float W )
{
    if( d <= 0.0 ) return 0.0;
    float sinAx = length(cross(n, rd));
    float sOld  = stRetardedStep2(d, length(rd + W * cross(n, x)), abs(W) * sinAx);
    float vz    = dot(rd, n);
    float rho0  = length(x - dot(x, n) * n);
    float r2    = 2.0 * rho0;
    float disc  = d * d - (r2 * r2) * (vz * vz);
    float sSat  = 0.0;
    if( d > r2 && disc > 0.0 )
    {
        float den = r2 * sinAx + sqrt(disc);
        if( den > 1e-20 ) sSat = (d * d - r2 * r2) / den;
    }
    return max(sOld, sSat);
}

// Rotating CONVEX body (exact body-frame 1-jet dgB = vec4(d, nB) at current rotation angle
// rotAng = -W * (t0 - l)): combines the spin-independent global rotating-plane envelope
// (certifying 1-step axial misses) with a 2-step concave-secant lower bound on the exact
// supporting-plane cubic d + g0*s - 0.5*A0*s^2 - (1/6)*A1*s^3 >= 0, plus stRotatingChordStep.
float stRotatingConvexStep( in vec4 dgB, in vec3 x, in vec3 rd, in vec3 n, in float W, in float rotAng )
{
    float d = dgB.x;
    if( d <= 0.0 ) return 0.0;
    vec3  n0   = stRotateAxis(dgB.yzw, n, -rotAng);
    float nz   = dot(n0, n);
    vec3  nPer = n0 - nz * n;
    float np   = length(nPer);
    float vz   = dot(rd, n);
    vec3  rPer = rd - vz * n;
    float vp   = length(rPer);
    vec3  xPer = x - dot(x, n) * n;
    float rho0 = length(xPer);

    // 1. Spin-independent global supporting-plane lower envelope (exact on axial faces np = 0!)
    float dEff  = d - np * rho0 - dot(nPer, xPer);
    float rateG = nz * vz - np * vp;
    float sSat  = 0.0;
    if( dEff > 0.0 )
        sSat = (rateG < -1e-12 * max(dEff, 1.0)) ? min(dEff / (-rateG), 1e20) : 1e20;

    // 2. Concave-secant cubic lower bound on p(s) = d + g0*s - 0.5*A0*s^2 - (1/6)*A1*s^3 >= 0
    float g0 = dot(n0, rd + W * cross(n, x));
    float aW = abs(W);
    float A0 = np * (aW * aW * rho0 + 2.0 * aW * vp);
    float A1 = np * (aW * aW * vp);

    float sHi;
    if( A0 <= 1e-20 )
    {
        sHi = (g0 < -1e-12 * max(d, 1.0)) ? min(d / (-g0), 1e20) : 1e20;
    }
    else
    {
        float sq  = sqrt(g0 * g0 + 2.0 * A0 * d);
        float den = (g0 <= 0.0) ? (sq - g0) : ((2.0 * A0 * d) / max(sq + g0, 1e-30));
        sHi = (den > 1e-20) ? min((2.0 * d) / den, 1e20) : 1e20;
    }

    float sLoc = sHi;
    if( A1 > 1e-20 )
    {
        float sCap = 2.0 * pow((6.0 * d) / A1, 1.0 / 3.0);
        float sR   = min(sHi, sCap);
        for( int k = 0; k < 3; k++ )
        {
            float pv = d + sR * (g0 - sR * (0.5 * A0 + (1.0 / 6.0) * A1 * sR));
            if( pv <= 0.0 ) break;
            sR *= 2.0;
        }
        float pR = d + sR * (g0 - sR * (0.5 * A0 + (1.0 / 6.0) * A1 * sR));
        if( pR < 0.0 )
        {
            float sL = 0.0, pL = d;
            for( int k = 0; k < 2; k++ )
            {
                float f = clamp(pL / max(pL - pR, 1e-30), 0.0, 1.0);
                sL = sL + (sR - sL) * f;
                pL = d + sL * (g0 - sL * (0.5 * A0 + (1.0 / 6.0) * A1 * sL));
            }
            sLoc = sL;
        }
    }
    return min(max(max(sSat, sLoc), stRotatingChordStep(d, x, rd, n, W)), 1e20);
}

// Upgraded oscillating rounded-box marcher: mode 0 = global, 1 = 2nd-order, 2 = chord-saturated, 3 = convex plane
vec2 stTraceOscillatingBoxTight( in vec3 ro, in float t0, in vec3 rd, in vec3 A, in float w, in vec4 shape, in float lMax, in int mode )
{
    float aw = length(A) * abs(w), l = 0.0;
    for( int i = 0; i < ST_MAX_STEPS; i++ )
    {
        float ph = w * (t0 - l);
        vec3  q  = ro + l * rd - A * sin(ph);
        vec4  dg = stSdgRoundBox(q, shape);
        if( dg.x < ST_HIT_EPS ) return vec2(l, float(i));
        if( mode == 0 )      l += stRetardedStep(dg.x, aw);
        else if( mode == 1 ) l += stRetardedStep2(dg.x, length(rd + A * (w * cos(ph))), aw * abs(w));
        else if( mode == 2 ) l += stOscillatingChordStep(dg.x, rd, A, w, ph);
        else                 l += stOscillatingConvexStep(dg, rd, A, w, ph);
        if( l > lMax ) return vec2(-1.0, float(i + 1));
    }
    return vec2(-1.0, float(ST_MAX_STEPS));
}

// Upgraded rotating rounded-box marcher: mode 0 = global, 1 = local rho, 2 = local speed, 3 = chord, 4 = convex plane
vec2 stTraceRotatingBoxTight( in vec3 ro, in float t0, in vec3 rd, in vec3 n, in float W, in vec3 cB, in vec4 shape, in int mode )
{
    float rB = length(cB) + length(shape.xyz) + shape.w;
    float b  = dot(ro, rd);
    float h2 = (rB * rB) - (dot(ro, ro) - b * b);
    if( h2 <= 0.0 ) return vec2(-1.0, 0.0);
    float hh = sqrt(h2);
    float l  = max(-b - hh, 0.0), l1 = -b + hh;
    if( l1 <= 0.0 ) return vec2(-1.0, 0.0);
    float sinAxis = length(cross(n, rd));
    float aW = abs(W);
    for( int i = 0; i < ST_MAX_STEPS; i++ )
    {
        vec3  x   = ro + l * rd;
        float ang = -W * (t0 - l);
        vec4  dg  = stSdgRoundBox(stRotateAxis(x, n, ang) - cB, shape);
        if( dg.x < ST_HIT_EPS ) return vec2(l, float(i));
        if( mode == 0 )      l += stRetardedStep(dg.x, aW * rB);
        else if( mode == 1 ) l += stRotatingLocalStep(dg.x, length(x - n * dot(n, x)), W, sinAxis);
        else if( mode == 2 ) l += stRetardedStep2(dg.x, length(rd + W * cross(n, x)), aW * sinAxis);
        else if( mode == 3 ) l += stRotatingChordStep(dg.x, x, rd, n, W);
        else                 l += stRotatingConvexStep(dg, x, rd, n, W, ang);
        if( l > l1 ) return vec2(-1.0, float(i + 1));
    }
    return vec2(-1.0, float(ST_MAX_STEPS));
}

#endif // SDF_GEMS_ST_RETARDED_TRACE_GLSL
