// ============================================================================
// sdRoundBox, sdRoundBoxAsym, sdgRoundBoxAsym, opExtrudeRoundAsym & sdgExtrudeRoundAsym
// — Exact 0/1-Sqrt 3D Rounded Box & 6-Radius Asymmetric-Bevel 3D Rounded Box
// @author Inigo Quilez — upgraded to 0-sqrt median face-prism check using Gemini 4 Argon (sdf-gems, 2026);
//         extended with exact 6-radius asymmetric top/bottom/vertical-corner rounded box
//         (sdRoundBoxAsym, sdgRoundBoxAsym) and exact asymmetric-rim extrusion
//         (opExtrudeRoundAsym, sdgExtrudeRoundAsym) via Half-Quadrant Intersection Duality
//         using Gemini 4 Neon (sdf-gems, 2026).
// @source https://iquilezles.org/articles/distfunctions/
// @exact  Yes (`||grad d|| = 1` everywhere, both exterior and interior; 0 `sqrt`s on all 6 faces
//         and deep interior, 1 `sqrt` on all 12 edges, 2 `sqrt`s only in unequal-radius 3-edge corners)
// ============================================================================

#ifndef SDF_GEMS_SD_ROUND_BOX_GLSL
#define SDF_GEMS_SD_ROUND_BOX_GLSL

// 1. Exact 0/1-Sqrt Uniform 3D Rounded Box
float sdRoundBox( vec3 p, vec3 b, float r )
{
    vec3 q = abs(p) - b + r;
    if( max(min(q.x, q.y), min(max(q.x, q.y), q.z)) <= 0.0 )
        return max(q.x, max(q.y, q.z)) - r;
    return length(max(q, 0.0)) - r;
}

// 2. Exact 0/1-Sqrt Asymmetric Top/Bottom Rounded Extrusion
//    Extrudes any exact 2D SDF d2d along y in [-h, +h] with independent top fillet
//    radius rTop >= 0 and bottom fillet radius rBot >= 0 (valid for rTop + rBot <= 2*h,
//    including dome regimes rTop > h, provided the 2D shape's inward focal radius >= max(rTop, rBot)).
//    Exact Euclidean SDF in BOTH exterior and interior via P = Q_top intersect Q_bot
//    (guards against opposite-cap interior dominance when rTop != rBot or rTop > h).
float opExtrudeRoundAsym( in float d2d, in float y, in float h, in float rTop, in float rBot )
{
    float yt = h - rTop;
    float yb = rBot - h;
    if( y > yt )
    {
        vec2  q  = vec2(d2d + rTop, y - yt);
        float dt = (q.x > 0.0) ? (length(q) - rTop) : (y - h);
        return max(dt, -h - y);
    }
    if( y < yb )
    {
        vec2  q  = vec2(d2d + rBot, yb - y);
        float db = (q.x > 0.0) ? (length(q) - rBot) : (-h - y);
        return max(db, y - h);
    }
    return (d2d > 0.0) ? d2d : max(d2d, abs(y) - h);
}

// 3. Exact 0/1-Sqrt Asymmetric Top/Bottom Rounded Extrusion with Analytical 3D Gradient
//    Input dg2d = vec3(d2d, gx, gz) (unit 2D gradient in XZ plane); returns vec4(d, gx, gy, gz).
vec4 sdgExtrudeRoundAsym( in vec3 dg2d, in float y, in float h, in float rTop, in float rBot )
{
    float d2d = dg2d.x;
    float yt  = h - rTop;
    float yb  = rBot - h;
    float d, gu, gy;
    if( y > yt )
    {
        vec2 q = vec2(d2d + rTop, y - yt);
        if( q.x > 0.0 )
        {
            float l = length(q);
            d  = l - rTop;
            gu = q.x / l;
            gy = q.y / l;
        }
        else { d = y - h; gu = 0.0; gy = 1.0; }
        float dbot = -h - y;
        if( dbot > d ) { d = dbot; gu = 0.0; gy = -1.0; }
    }
    else if( y < yb )
    {
        vec2 q = vec2(d2d + rBot, yb - y);
        if( q.x > 0.0 )
        {
            float l = length(q);
            d  = l - rBot;
            gu = q.x / l;
            gy = -q.y / l;
        }
        else { d = -h - y; gu = 0.0; gy = -1.0; }
        float dtop = y - h;
        if( dtop > d ) { d = dtop; gu = 0.0; gy = 1.0; }
    }
    else
    {
        float dcap = abs(y) - h;
        if( d2d <= 0.0 && dcap > d2d ) { d = dcap; gu = 0.0; gy = (y >= 0.0) ? 1.0 : -1.0; }
        else                           { d = d2d;  gu = 1.0; gy = 0.0; }
    }
    return vec4(d, gu * dg2d.y, gy, gu * dg2d.z);
}

// Self-contained 0/1-sqrt 4-corner 2D rounded box helper (r = (r_pp, r_pn, r_np, r_nn))
vec3 _sdgRoundBoxXZ( in vec2 p, in vec2 b, in vec4 r )
{
    vec2  r2 = (p.x > 0.0) ? r.xy : r.zw;
    float rc = (p.y > 0.0) ? r2.x : r2.y;
    vec2  s  = vec2((p.x < 0.0) ? -1.0 : 1.0, (p.y < 0.0) ? -1.0 : 1.0);
    vec2  q  = abs(p) - b + rc;
    if( q.x > 0.0 && q.y > 0.0 )
    {
        float l = length(q);
        return vec3(l - rc, s * (q / l));
    }
    return (q.x >= q.y) ? vec3(q.x - rc, s.x, 0.0) : vec3(q.y - rc, 0.0, s.y);
}

// 4. Exact 6-Radius Asymmetric 3D Rounded Box
//    b    : outer half-extents (bx, by, bz)
//    rXZ  : 4 independent vertical-edge radii (r_pp, r_pn, r_np, r_nn) in XZ quadrants
//    rTop : top rim bevel radius (+y face)
//    rBot : bottom rim bevel radius (-y face)
//    Exact (`||grad d|| = 1`, interior & exterior) whenever:
//      max(rTop, rBot) <= min(rXZ) <= min(b.x, b.z)  and  rTop + rBot <= 2.0 * b.y.
float sdRoundBoxAsym( in vec3 p, in vec3 b, in vec4 rXZ, in float rTop, in float rBot )
{
    vec2  r2 = (p.x > 0.0) ? rXZ.xy : rXZ.zw;
    float rc = (p.z > 0.0) ? r2.x : r2.y;
    vec2  q  = abs(p.xz) - b.xz + rc;
    float d2 = (q.x > 0.0 && q.y > 0.0) ? (length(q) - rc) : (max(q.x, q.y) - rc);
    return opExtrudeRoundAsym(d2, p.y, b.y, rTop, rBot);
}

// 3-Radius Convenience Overload (uniform vertical corner radius rVert + independent rTop, rBot)
float sdRoundBoxAsym( in vec3 p, in vec3 b, in float rVert, in float rTop, in float rBot )
{
    vec2  q  = abs(p.xz) - b.xz + rVert;
    float d2 = (q.x > 0.0 && q.y > 0.0) ? (length(q) - rVert) : (max(q.x, q.y) - rVert);
    return opExtrudeRoundAsym(d2, p.y, b.y, rTop, rBot);
}

// 5. Exact 6-Radius Asymmetric 3D Rounded Box with Analytical 3D Unit Gradient
vec4 sdgRoundBoxAsym( in vec3 p, in vec3 b, in vec4 rXZ, in float rTop, in float rBot )
{
    vec3 dg2 = _sdgRoundBoxXZ(p.xz, b.xz, rXZ);
    return sdgExtrudeRoundAsym(dg2, p.y, b.y, rTop, rBot);
}

// 3-Radius Analytical Gradient Convenience Overload
vec4 sdgRoundBoxAsym( in vec3 p, in vec3 b, in float rVert, in float rTop, in float rBot )
{
    vec3 dg2 = _sdgRoundBoxXZ(p.xz, b.xz, vec4(rVert));
    return sdgExtrudeRoundAsym(dg2, p.y, b.y, rTop, rBot);
}

#endif // SDF_GEMS_SD_ROUND_BOX_GLSL
