// ============================================================================
// opRep — Unlimited, Limited, Mirrored, 2-Tap Limited & Margin-Expanded 1-Tap
//         Cell-Boundary Ray-Stepping Repetition
// @author Inigo Quilez — upgraded with opRepMirror, opRepLimBase & opRepLim2Tap
//         using Gemini 4 Argon; upgraded with Exact Margin-Expanded 1-Tap
//         Cell-Boundary Ray-Stepping (opRepRayStep, opRepRayStepXZ,
//         opRepLimRayStep, opRepLimRayStepXZ) using Gemini 4 Neon (sdf-gems, 2026)
// @source https://iquilezles.org/articles/sdfrepetition/
// @exact  Yes (symmetric SDFs for 1-tap; arbitrary randomized per-cell SDFs in
//         1 tap with 0.00% overstep via opRepRayStep / opRepLimRayStep!)
// ============================================================================

#ifndef SDF_GEMS_OP_REP_GLSL
#define SDF_GEMS_OP_REP_GLSL

vec3 opRep( in vec3 p, in vec3 s )
{
    return p - s*round(p/s);
}

vec3 opRepLim( in vec3 p, in float s, in vec3 l )
{
    return p - s*clamp(round(p/s), -l, l);
}

// Pure-floating-point alternating mirror repetition (WebGL1/FP-safe, works for negative cell IDs)
vec3 opRepMirror( in vec3 p, in vec3 s, out vec3 id )
{
    id = round(p / s);
    return (p - s * id) * (1.0 - 2.0 * mod(id, 2.0));
}

// Degenerate-safe clamped-floor base index for 2^d-tap asymmetric limited repetition on [lima, limb].
// Clamping to max(lima, limb - 1.0) prevents GLSL undefined behavior when lima.k == limb.k.
vec3 opRepLimBase( in vec3 p, in float s, in vec3 lima, in vec3 limb )
{
    return clamp(floor(p / s), lima, max(lima, limb - 1.0));
}

// Exact 2-Tap 1D Limited Repetition on [lima, limb] (1st & 2nd closest valid lattice cells)
void opRepLim2Tap( in float p, in float s, in float lima, in float limb, out float id0, out float id1 )
{
    float u     = p / s;
    float b     = clamp(floor(u), lima, max(lima, limb - 1.0));
    float step0 = (u - b >= 0.5 && lima < limb) ? 1.0 : 0.0;
    id0 = b + step0;
    id1 = min(b + (1.0 - step0), limb);
}

// Exact 2-Tap 2D Limited Repetition on [lima, limb] (1st & 2nd closest valid lattice cells)
void opRepLim2Tap( in vec2 p, in float s, in vec2 lima, in vec2 limb, out vec2 id0, out vec2 id1 )
{
    vec2 u     = p / s;
    vec2 b     = clamp(floor(u), lima, max(lima, limb - 1.0));
    vec2 delta = u - (b + 0.5);
    vec2 step0 = vec2((delta.x >= 0.0 && lima.x < limb.x) ? 1.0 : 0.0,
                      (delta.y >= 0.0 && lima.y < limb.y) ? 1.0 : 0.0);
    id0 = b + step0;
    vec2 alt = min(b + (1.0 - step0), limb);
    vec2 pen = vec2((lima.x < limb.x) ? abs(delta.x) : 1e30,
                    (lima.y < limb.y) ? abs(delta.y) : 1e30);
    id1 = (pen.x <= pen.y) ? vec2(alt.x, id0.y) : vec2(id0.x, alt.y);
}

// Exact 2-Tap 3D Limited Repetition on [lima, limb] (1st & 2nd closest valid lattice cells)
void opRepLim2Tap( in vec3 p, in float s, in vec3 lima, in vec3 limb, out vec3 id0, out vec3 id1 )
{
    vec3 u     = p / s;
    vec3 b     = clamp(floor(u), lima, max(lima, limb - 1.0));
    vec3 delta = u - (b + 0.5);
    vec3 step0 = vec3((delta.x >= 0.0 && lima.x < limb.x) ? 1.0 : 0.0,
                      (delta.y >= 0.0 && lima.y < limb.y) ? 1.0 : 0.0,
                      (delta.z >= 0.0 && lima.z < limb.z) ? 1.0 : 0.0);
    id0 = b + step0;
    vec3 alt = min(b + (1.0 - step0), limb);
    vec3 pen = vec3((lima.x < limb.x) ? abs(delta.x) : 1e30,
                    (lima.y < limb.y) ? abs(delta.y) : 1e30,
                    (lima.z < limb.z) ? abs(delta.z) : 1e30);
    id1 = (pen.x <= pen.y && pen.x <= pen.z) ? vec3(alt.x, id0.y, id0.z) :
          (pen.y <= pen.z)                   ? vec3(id0.x, alt.y, id0.z) : vec3(id0.x, id0.y, alt.z);
}

// ----------------------------------------------------------------------------
// Margin-Expanded 1-Tap Cell-Boundary Ray-Stepping (Randomized Per-Cell SDFs)
//
// Theorem (Margin-Expanded Voronoi Cell Safety):
//   Suppose each cell id = round(p / s) contains an arbitrary, randomized SDF
//   (e.g. random height, radius, rotation, or empty cell dCell = 1e20) strictly
//   contained within the shrunken cell box |q_k| <= 0.5*s_k - margin_k
//   (0 <= margin_k <= 0.5*s_k). Because every other cell id' != id differs in
//   at least one axis k by |id'_k - id_k| >= 1, EVERY point of EVERY other
//   cell's object (all 26 immediate neighbors including diagonals, and all
//   distant cells) lies strictly outside the expanded box |q_k| < 0.5*s_k + margin_k.
//   Therefore stepping along unit ray rd by
//     step = min(dCell, min_k ((0.5*s_k + margin_k - sign(rd_k)*q_k) / |rd_k|))
//   guarantees:
//     1. 0.00% overstep in 1 tap per step (replacing 8-tap 2x2x2 loops!).
//     2. Zero `+ eps` wall-nudge hacks and zero FP32 wall-stalls when margin > 0
//        (the step automatically jumps >= margin past the cell wall into the next cell).
//     3. Corridor skipping: grazing rays skip past the wall by margin/|rd_k| in 1 step.
// ----------------------------------------------------------------------------

// 1. Infinite 3D Margin-Expanded 1-Tap Cell Ray-Stepper (pass dCell from cell id = round(p/s))
float opRepRayStep( in vec3 p, in vec3 rd, in vec3 s, in vec3 margin, in float dCell )
{
    if( dCell <= 0.0 ) return dCell;
    vec3 q   = p - s * round(p / s);
    vec3 ar  = abs(rd);
    vec3 sr  = vec3(rd.x < 0.0 ? -1.0 : 1.0, rd.y < 0.0 ? -1.0 : 1.0, rd.z < 0.0 ? -1.0 : 1.0);
    vec3 num = (0.5 * s + max(margin, vec3(1e-4))) - sr * q;
    float tx = (ar.x > 1e-12) ? (num.x / ar.x) : 1e20;
    float ty = (ar.y > 1e-12) ? (num.y / ar.y) : 1e20;
    float tz = (ar.z > 1e-12) ? (num.z / ar.z) : 1e20;
    return min(dCell, min(tx, min(ty, tz)));
}

float opRepRayStep( in vec3 p, in vec3 rd, in float s, in float margin, in float dCell )
{
    return opRepRayStep(p, rd, vec3(s), vec3(margin), dCell);
}

// 2. Infinite 2D XZ Pillar/City/Forest Margin-Expanded 1-Tap Ray-Stepper (y unconstrained)
float opRepRayStepXZ( in vec3 p, in vec3 rd, in vec2 s, in vec2 margin, in float dCell )
{
    if( dCell <= 0.0 ) return dCell;
    vec2 q   = p.xz - s * round(p.xz / s);
    vec2 ar  = abs(rd.xz);
    vec2 sr  = vec2(rd.x < 0.0 ? -1.0 : 1.0, rd.z < 0.0 ? -1.0 : 1.0);
    vec2 num = (0.5 * s + max(margin, vec2(1e-4))) - sr * q;
    float tx = (ar.x > 1e-12) ? (num.x / ar.x) : 1e20;
    float tz = (ar.y > 1e-12) ? (num.y / ar.y) : 1e20;
    return min(dCell, min(tx, tz));
}

// Helper: exact ray-AABB entry distance for finite grid [bMin, bMax] (returns 1e20 on miss, 0.0 inside)
float _opRepBoxEntry3D( in vec3 p, in vec3 rd, in vec3 bMin, in vec3 bMax )
{
    float t0 = -1e20, t1 = 1e20;
    for( int i = 0; i < 3; i++ )
    {
        if( abs(rd[i]) > 1e-12 )
        {
            float inv = 1.0 / rd[i];
            float ta  = (bMin[i] - p[i]) * inv;
            float tb  = (bMax[i] - p[i]) * inv;
            t0 = max(t0, min(ta, tb));
            t1 = min(t1, max(ta, tb));
        }
        else if( p[i] < bMin[i] || p[i] > bMax[i] )
        {
            return 1e20;
        }
    }
    return (t1 < 0.0 || t0 > t1) ? 1e20 : max(t0, 0.0);
}

// 3. Finite 3D Limited Grid [limA, limB] Margin-Expanded 1-Tap Ray-Stepper:
//    Adds 1-step outer AABB entry jump, 1-step infinite-miss certification (1e20),
//    and unconstrained outer-boundary exit (no stop at outer walls with no neighbor).
float opRepLimRayStep( in vec3 p, in vec3 rd, in vec3 s, in vec3 limA, in vec3 limB,
                       in vec3 margin, in float dCell )
{
    if( dCell <= 0.0 ) return dCell;
    vec3 halfObj = max(0.5 * s - margin, vec3(0.0));
    vec3 bMin    = s * limA - halfObj;
    vec3 bMax    = s * limB + halfObj;
    float tIn    = _opRepBoxEntry3D(p, rd, bMin, bMax);
    if( tIn >= 1e19 ) return 1e20;
    if( tIn > 1e-4 )  return tIn;

    vec3 id  = clamp(round(p / s), limA, limB);
    vec3 q   = p - s * id;
    vec3 ar  = abs(rd);
    vec3 sr  = vec3(rd.x < 0.0 ? -1.0 : 1.0, rd.y < 0.0 ? -1.0 : 1.0, rd.z < 0.0 ? -1.0 : 1.0);
    vec3 num = (0.5 * s + max(margin, vec3(1e-4))) - sr * q;

    bool hasNx = (rd.x > 0.0) ? (id.x < limB.x) : (id.x > limA.x);
    bool hasNy = (rd.y > 0.0) ? (id.y < limB.y) : (id.y > limA.y);
    bool hasNz = (rd.z > 0.0) ? (id.z < limB.z) : (id.z > limA.z);
    float tx = (hasNx && ar.x > 1e-12) ? (num.x / ar.x) : 1e20;
    float ty = (hasNy && ar.y > 1e-12) ? (num.y / ar.y) : 1e20;
    float tz = (hasNz && ar.z > 1e-12) ? (num.z / ar.z) : 1e20;
    return max(min(dCell, min(tx, min(ty, tz))), tIn);
}

// 4. Finite 2D XZ Limited Pillar Grid [limA, limB] Margin-Expanded 1-Tap Ray-Stepper
float opRepLimRayStepXZ( in vec3 p, in vec3 rd, in vec2 s, in vec2 limA, in vec2 limB,
                         in vec2 margin, in float dCell )
{
    if( dCell <= 0.0 ) return dCell;
    vec2 halfObj = max(0.5 * s - margin, vec2(0.0));
    vec2 bMin    = s * limA - halfObj;
    vec2 bMax    = s * limB + halfObj;
    float t0 = -1e20, t1 = 1e20;
    for( int i = 0; i < 2; i++ )
    {
        float pi = (i == 0) ? p.x : p.z;
        float ri = (i == 0) ? rd.x : rd.z;
        if( abs(ri) > 1e-12 )
        {
            float inv = 1.0 / ri;
            float ta  = (bMin[i] - pi) * inv;
            float tb  = (bMax[i] - pi) * inv;
            t0 = max(t0, min(ta, tb));
            t1 = min(t1, max(ta, tb));
        }
        else if( pi < bMin[i] || pi > bMax[i] )
        {
            return 1e20;
        }
    }
    if( t1 < 0.0 || t0 > t1 ) return 1e20;
    float tIn = max(t0, 0.0);
    if( tIn > 1e-4 ) return tIn;

    vec2 id  = clamp(round(p.xz / s), limA, limB);
    vec2 q   = p.xz - s * id;
    vec2 ar  = abs(rd.xz);
    vec2 sr  = vec2(rd.x < 0.0 ? -1.0 : 1.0, rd.z < 0.0 ? -1.0 : 1.0);
    vec2 num = (0.5 * s + max(margin, vec2(1e-4))) - sr * q;
    bool hasNx = (rd.x > 0.0) ? (id.x < limB.x) : (id.x > limA.x);
    bool hasNz = (rd.z > 0.0) ? (id.y < limB.y) : (id.y > limA.y);
    float tx = (hasNx && ar.x > 1e-12) ? (num.x / ar.x) : 1e20;
    float tz = (hasNz && ar.y > 1e-12) ? (num.y / ar.y) : 1e20;
    return max(min(dCell, min(tx, tz)), tIn);
}

#endif // SDF_GEMS_OP_REP_GLSL
