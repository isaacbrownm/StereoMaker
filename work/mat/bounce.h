// bounce.h - bounce light (the path tracer) and shade().  Part of stracer.c (a unity build): included in order, never on its own.
// BOUNCE LIGHT: a path tracer.  From a shaded point, rays bounce through the scene (diffuse and glossy, through glass,
// off the water); at every vertex the sun and every sphere light (with their copies) are sampled with shadow rays, and
// a ray that escapes picks up the sky.  Glowing surfaces that are only the shell of a sphere light (lantern glass, a
// flame) are left out where a bounce ray meets them, because their light already arrives through that light; any other
// glowing surface (an imported Ke emitter, say) lights the scene through the paths.  Every random number comes from the
// sample's own generator, so a point and its copies get identical light.
static int emitter_backed(V3 P) {
    int nl_, all_; const int *ids = lights_near(P, &nl_, &all_);
    for (int q = 0; q < nl_; q++) {
        int li = all_ ? q : ids[q];
        const float *L = LT + li * 8;
        float lz = L[2], k = roundf((P.x - L[0]) / (A * lz));
        V3 Lc = V(L[0] + k * A * lz, L[1], L[2]);
        if (real_len(P, Lc) < 8 * L[3]) return 1;
    }
    return 0;
}
// sample a bounce direction from a surface's reflection: the diffuse lobe (cosine) or, with spec_ok, the GGX lobe,
// picked by their expected weights.  Returns the weight f cos / pdf (0: the ray goes below the surface).
static V3 bsdf_sample(const MatS *m, V3 N, V3 Ng, V3 Vv, int spec_ok, float u1, float u2, float u3, V3 *L) {
    float nv = maxf(dot(N, Vv), 1e-3f);
    V3 F0 = mix3(V(m->f0, m->f0, m->f0), m->alb, m->metal);
    V3 Fv = F_sch(F0, nv);
    V3 kd = mul(vm(m->alb, sub(V(1, 1, 1), Fv)), 1 - m->metal);
    float wd = lum(kd), ws = spec_ok ? lum(Fv) : 0;
    if (wd + ws <= 1e-6f) return V(0, 0, 0);
    float ps = ws / (wd + ws);
    if (ps > 0 && ps < 1) ps = clampf(ps, 0.1f, 0.9f);
    V3 t, b; basis(N, &t, &b);
    if (u3 >= ps) {                                   // diffuse
        float r = sqrtf(u1), ph = 2 * PI * u2;
        *L = add(add(mul(t, r * cosf(ph)), mul(b, r * sinf(ph))), mul(N, sqrtf(maxf(0, 1 - u1))));
        if (dot(*L, Ng) <= 0) return V(0, 0, 0);
        return mul(kd, 1.0f / (1 - ps));
    }
    float a = maxf(m->rough * m->rough, 0.001f);       // glossy: a half vector from the GGX distribution
    float ct = sqrtf((1 - u1) / (1 + (a * a - 1) * u1)), st_ = sqrtf(maxf(0, 1 - ct * ct)), ph = 2 * PI * u2;
    V3 Hh = add(add(mul(t, st_ * cosf(ph)), mul(b, st_ * sinf(ph))), mul(N, ct));
    *L = refl(mul(Vv, -1), Hh);
    float nl = dot(N, *L), vh = dot(Vv, Hh), nh = dot(N, Hh);
    if (nl <= 0 || dot(*L, Ng) <= 0 || vh <= 0 || nh <= 0) return V(0, 0, 0);
    V3 F = F_sch(F0, vh);
    return mul(F, G_sm(nv, nl, a) * vh / (nv * nh) / ps);    // f cos / pdf for a half vector drawn from D cos
}
// light arriving at o from direction d (warped, as traced), carried by a path of up to maxb bounces
static V3 gi_path(V3 o, V3 d, int maxb, Rng *rng) {
    V3 Ls = V(0, 0, 0), thr = V(1, 1, 1), absorb = V(0, 0, 0);
    int inside = 0;
    for (int b = 0; b < maxb; b++) {
        float tw = 1e30f;
        if (WATER) {
            if (o.y > WY + 0.5f) break;                                   // under the water: nothing comes back
            if (d.y > 1e-6f) tw = (WY - o.y) / d.y;
        }
        Hit h;
        if (!world_trace(o, d, 0, minf(AO_RANGE, minf(1e9f, tw)), ST_CLOSEST, &h)) {      // ao_range: farther counts as open sky
            if (tw < 1e29f && tw <= AO_RANGE) {                                             // the water: a mirror, with light from below
                V3 Pw = add(o, mul(d, tw));
                float F = clampf((WP[WAT_F0] + (1 - WP[WAT_F0]) * powf(1 - d.y, 5)) * WP[WAT_REFL], 0, 1);
                Ls = add(Ls, vm(thr, mul(slot3(WP, WAT_BODY), (1 - F) * 0.6f)));
                thr = vm(thr, mul(slot3(WP, WAT_TINT), F));
                o = add(Pw, V(0, -eps_at(Pw), 0)); d = V(d.x, -d.y, d.z);
                maxb += (b < 8);                                          // a mirror does not use up a bounce
                continue;
            }
            Ls = add(Ls, vm(thr, sky_dirx(w2r(o, d), 0, 0, 1)));          // the sky (the sun is sampled at each vertex)
            break;
        }
        V3 P = add(o, mul(d, h.t));
        if (inside) { float tl = WARP ? real_len(o, P) : h.t; thr = vm(thr, V(expf(-absorb.x * tl), expf(-absorb.y * tl), expf(-absorb.z * tl))); }
        Geo g; hit_geo(h.prim, h.u, h.v, h.copy, P, &g);
        V3 Vw = mul(d, -1), Vv = w2r(P, Vw);
        MatS m; V3 Nw; mat_eval(g.mat, &g, &m, &Nw, Vw);
        if (m.type == MT_EMIT) { if (!emitter_backed(P)) Ls = add(Ls, vm(thr, m.emis)); break; }
        V3 N, Ng; real_normals(&g, Nw, &N, &Ng);
        V3 Ngw = g.Ng; float e = eps_at(P);
        if (m.type == MT_GLASS) {                                                // glass: reflect or refract, by Fresnel
            V3 dr = mul(Vv, -1);
            int entering = dot(dr, Ng) < 0;
            V3 n = entering ? N : mul(N, -1);
            if (IOR_SPLIT && m.disp > 0) m.ior += IOR_SHIFT;
        float eta = entering ? 1.0f / m.ior : m.ior;
            float ci = -dot(dr, n), k = 1 - eta * eta * (1 - ci * ci);
            float f0 = (1 - m.ior) / (1 + m.ior); f0 *= f0;
            float F = k < 0 ? 1 : f0 + (1 - f0) * powf(1 - ci, 5);
            V3 nw = n2w(P, n);
            if (rnd(rng) < F) { d = r2w(P, refl(dr, n)); o = add(P, mul(nw, e)); }
            else {
                d = r2w(P, nrm(add(mul(dr, eta), mul(n, eta * ci - sqrtf(k))))); o = add(P, mul(nw, -e));
                inside = entering; absorb = m.absorb;
            }
            maxb += (b < 8);                                              // glass does not use up a bounce
            continue;
        }
        if (dot(Ng, Vv) < 0) { Ng = mul(Ng, -1); N = mul(N, -1); }
        if (dot(Ngw, Vw) < 0) Ngw = mul(Ngw, -1);
        if (dot(N, Vv) < 0.02f) N = nrm(add(N, mul(Vv, 0.02f - dot(N, Vv))));
        if (m.type == MT_MIRROR) {                                                // a mirror surface: like the water
            Mir mr = mirror_of(g.mat, P.y); float F = mirror_F(&mr, Vv, N);
            Ls = add(Ls, vm(thr, mul(vm(mr.body, sky_irr(V(0, -1, 0))), 1 - F)));
            thr = vm(thr, mul(mr.tint, F));
            o = add(P, mul(Ngw, e)); d = r2w(P, refl(mul(Vv, -1), N)); inside = 0;
            maxb += (b < 8);
            continue;
        }
        Ls = add(Ls, vm(thr, add(direct_b(&m, P, N, Ng, Ngw, Vv, Vw, 1, 1, GI_LBUDGET, rng), m.emis)));
        if (b == maxb - 1) break;
        if (b >= 1) {                                                     // Russian roulette
            float q = clampf(maxf(thr.x, maxf(thr.y, thr.z)), 0.05f, 0.95f);
            if (rnd(rng) > q) break;
            thr = mul(thr, 1.0f / q);
        }
        V3 L; V3 wgt = bsdf_sample(&m, N, Ng, Vv, 1, rnd(rng), rnd(rng), rnd(rng), &L);
        if (lum(wgt) <= 0) break;
        thr = vm(thr, wgt);
        o = add(P, mul(Ngw, e)); d = r2w(P, L); inside = 0;
    }
    float l = lum(Ls);
    if (l > GI_CLAMP) Ls = mul(Ls, GI_CLAMP / l);                     // the rare stray bright path
    return Ls;
}
// what the last depth-0 shade() saw, for the denoiser: bounce light it added, the reflectance it was divided by, normal
// v27 BINOCULAR MATERIALS.  They only make sense with optics on (each repeat seen from its own eye):
// THIN FILM (soap film, oil on water, mother-of-pearl, beetle shell): the reflected colour is the interference of the
// film's two faces, sin^2(pi * 2 n d cos(theta_t) / lambda) per wavelength.  It turns with the angle of view, so the
// two eyes see the same point in slightly different hues: the binocular colour lustre of a real pearl.
static V3 thinfilm(float cosv, float d_nm) {
    const float nf = 1.33f; float st2 = (1 - cosv * cosv) / (nf * nf), ct = sqrtf(maxf(0, 1 - st2)), opd = 2 * nf * d_nm * ct;
    float r = sinf(PI * opd / 650.0f), g = sinf(PI * opd / 532.0f), b = sinf(PI * opd / 450.0f);
    return V(r * r, g * g, b * b);
}
// GLITTER (metal flake, mica, frost, sequins, wet sand): the surface carries small mirror flakes, each tilted its own
// way (a die rolled on the flake's cell of the canonical thing, so every repeat has the same flakes).  A flake flashes
// when it throws the light at the eye; the next repeat's eye stands elsewhere, so other flakes flash for it.  Fused,
// the glints belong to one eye each: sparkle, as on the real thing (two eyes never see the same glints).
static V3 glitter(const Geo *g, const MatS *m, V3 N, V3 Vv, V3 sunvis, V3 lp, V3 li) {
    float fs = m->glit_px * DET_K * (D + maxf(g->P.z, 0)) / D;           // a flake, in engine units
    V3 q = mul(g->Pc, 1.0f / fs);
    int cx = (int)floorf(q.x), cy = (int)floorf(q.y), cz = (int)floorf(q.z);
    uint32_t h = hash32((uint32_t)cx * 73856093u ^ (uint32_t)cy * 19349663u ^ (uint32_t)cz * 83492791u ^ 0x51ed27u);
    float u0 = (h & 0xffff) / 65536.0f; if (u0 > m->glit) return V(0, 0, 0);                 // this cell holds no flake
    uint32_t h2 = hash32(h + 1), h3 = hash32(h + 2);
    float u1 = (h2 & 0xffff) / 65536.0f, u2 = (h2 >> 16) / 65536.0f;
    V3 t, b; basis(N, &t, &b);
    float tilt = 0.45f * sqrtf(u1), ph = 2 * PI * u2;                    // flakes lie within about 25 degrees of the surface
    V3 nf = nrm(add(N, add(mul(t, tanf(tilt) * cosf(ph)), mul(b, tanf(tilt) * sinf(ph)))));
    if (dot(nf, Vv) <= 0) return V(0, 0, 0);
    V3 tint = mix3(V(1, 1, 1), m->alb, 0.5f + 0.5f * m->metal);
    if (m->film > 0) tint = vm(tint, add(V(0.15f, 0.15f, 0.15f), mul(thinfilm(dot(nf, Vv), m->film * (0.7f + 0.6f * ((h3 & 0xff) / 255.0f))), 1.7f)));
    V3 out = V(0, 0, 0);
    if (lum(sunvis) > 1e-4f && lum(SUN_C) > 0) out = add(out, vm(vm(SUN_C, sunvis), spec_only_f(nf, Vv, SUN_D, m->glit_ro)));
    if (lum(li) > 1e-6f) out = add(out, vm(li, spec_only_f(nf, Vv, nrm(sub(lp, g->P)), m->glit_ro)));
    out = vm(out, tint);
    float l = lum(out), cap = 12.0f; if (l > cap) out = mul(out, cap / l);
    return out;
}
static V3 AUX_IND, AUX_ALB, AUX_N;
#pragma omp threadprivate(AUX_IND, AUX_ALB, AUX_N)


// full shading of a point (depth 0 = seen directly; deeper = seen in a reflection / through glass / as bounce light)
// Vv: the real direction toward the viewer (see DEPTH COMPRESSION)
static V3 shade(const Geo *g, V3 Vv, int depth, Rng *rng) {
    V3 P = g->P, Vw = r2w(P, Vv);
    MatS m; V3 Nw; mat_eval(g->mat, g, &m, &Nw, Vw);
    V3 N, Ng; real_normals(g, Nw, &N, &Ng);
    V3 Ngw = g->Ng;
    if (depth == 0) { AUX_IND = V(0, 0, 0); AUX_ALB = V(0, 0, 0); AUX_N = Ng; REC_RO = -1; }
    if (m.type == MT_EMIT) return m.emis;
    float ksgn = dot(Ng, Vv) < 0 ? -1.0f : 1.0f;            // seen from behind, a convex face is a concave mirror
    if (dot(Ng, Vv) < 0 && m.type != MT_GLASS) { Ng = mul(Ng, -1); N = mul(N, -1); }
    if (dot(Ngw, Vw) < 0 && m.type != MT_GLASS) Ngw = mul(Ngw, -1);
    if (dot(N, Vv) < 0.02f && m.type != MT_GLASS) N = nrm(add(N, mul(Vv, 0.02f - dot(N, Vv))));
    float e = eps_at(P);
    if (m.type == MT_GLASS) {        // glass: Fresnel split, refraction, absorption inside
        V3 I = mul(Vv, -1);
        int entering = dot(I, Ng) < 0;
        V3 n = entering ? N : mul(N, -1);
        if (IOR_SPLIT && m.disp > 0) m.ior += IOR_SHIFT;
        float eta = entering ? 1.0f / m.ior : m.ior;
        float ci = -dot(I, n), k = 1 - eta * eta * (1 - ci * ci);
        float f0 = (1 - m.ior) / (1 + m.ior); f0 *= f0;
        float F = f0 + (1 - f0) * powf(1 - ci, 5);
        V3 out = V(0, 0, 0);
        if (depth > 7) return sky_irr(n);
        V3 nw = n2w(P, n);
        V3 Pr = add(P, mul(nw, e)), Pt = add(P, mul(nw, -e));
        V3 rd = refl(I, n);
        if (k < 0) F = 1;
        int sec = depth > 0 && FOOT_SEC;
        float wi = sec ? FOOT_W : (D + maxf(P.z, 0)) / D, spi = sec ? CUR_SP : 1.0f / D;
        float kap = (entering ? 1.0f : -1.0f) * g->curv, fh = wi / maxf(ci, 0.2f);       // curvature as the ray meets it
        float sp_r = spi + 2 * kap * fh, sp_t = spi * eta - kap * fh * (1 - eta);
        NEXT_ON = 1; NEXT_F0 = wi; NEXT_SP = sp_r;
        V3 rc = trace_rad(Pr, r2w(P, rd), depth + 1, rng, 0);
        V3 Fc = V(F, F, F);
        if (m.film > 0 && k >= 0) { V3 tf = thinfilm(ci, m.film); Fc = V(minf(1, 4 * F * tf.x + 0.02f), minf(1, 4 * F * tf.y + 0.02f), minf(1, 4 * F * tf.z + 0.02f)); }
        out = vm(rc, Fc);
        if (k >= 0 && m.disp > 0 && !IOR_SPLIT && depth == 0) {
            // DISPERSION: red, green and blue each take their own path through the glass (index - d/2, index, + d/2),
            // and so does each eye: the colours of a prism or a cut stone lie at their own depths.
            IOR_SPLIT = 1;
            for (int ch = 0; ch < 3; ch++) {
                IOR_SHIFT = (ch - 1) * 0.5f * m.disp;
                float ior = m.ior + IOR_SHIFT, et = entering ? 1.0f / ior : ior, kk = 1 - et * et * (1 - ci * ci);
                if (kk < 0) continue;
                V3 td = nrm(add(mul(I, et), mul(n, et * ci - sqrtf(kk)))), tdw = r2w(P, td);
                NEXT_ON = 1; NEXT_F0 = wi; NEXT_SP = sp_t;
                Rng r3 = *rng; float tt; V3 tc = trace_rad(Pt, tdw, depth + 1, &r3, &tt);
                if (entering && tt < 1e29f) tc = vm(tc, V(expf(-m.absorb.x * tt), expf(-m.absorb.y * tt), expf(-m.absorb.z * tt)));
                if (ch == 0) out.x += tc.x * (1 - Fc.x); else if (ch == 1) out.y += tc.y * (1 - Fc.y); else out.z += tc.z * (1 - Fc.z);
            }
            IOR_SHIFT = 0; IOR_SPLIT = 0;
        } else if (k >= 0) {
            V3 td = nrm(add(mul(I, eta), mul(n, eta * ci - sqrtf(k)))), tdw = r2w(P, td);
            NEXT_ON = 1; NEXT_F0 = wi; NEXT_SP = sp_t;
            float tt; V3 tc = trace_rad(Pt, tdw, depth + 1, rng, &tt);
            if (WARP && tt < 1e29f) tt = real_len(Pt, add(Pt, mul(tdw, tt)));
            if (entering && tt < 1e29f) tc = vm(tc, V(expf(-m.absorb.x * tt), expf(-m.absorb.y * tt), expf(-m.absorb.z * tt)));
            out = add(out, vm(tc, sub(V(1, 1, 1), Fc)));
        }
        // the sun's glint on the glass
        float nl = dot(n, SUN_D);
        if (nl > 0 && lum(SUN_C) > 0) {
            V3 Hh = nrm(add(Vv, SUN_D)); float a2 = 0.0004f;
            float spec = D_ggx(maxf(dot(n, Hh), 0), a2) * 0.25f * F;
            if (lum(shadow(Pr, r2w(P, SUN_D), 1e9f)) > 0) out = add(out, mul(SUN_C, minf(spec * nl, 40.0f) * dapple_at(P)));
        }
        return add(out, m.emis);
    }
    if (m.type == MT_MIRROR) {        // a mirror surface met by a secondary ray: a plain mirror over its body colour
        Mir mr = mirror_of(g->mat, P.y);
        V3 under = vm(mr.body, sky_irr(V(0, -1, 0)));
        if (depth > 7) return under;
        float F = mirror_F(&mr, Vv, N);
        { int sec = depth > 0 && FOOT_SEC; NEXT_ON = 1; NEXT_F0 = sec ? FOOT_W : (D + maxf(P.z, 0)) / D; NEXT_SP = (sec ? CUR_SP : 1.0f / D) + 2 * ksgn * g->curv * NEXT_F0; }
        V3 L = trace_rad(add(P, mul(Ngw, e)), r2w(P, refl(mul(Vv, -1), N)), depth + 1, rng, 0);
        return add(add(mul(vm(L, mr.tint), F), mul(under, 1 - F)), m.emis);
    }
    if (m.film > 0) {         // a thin film over the surface colours what it reflects
        V3 tf = add(V(0.12f, 0.12f, 0.12f), mul(thinfilm(maxf(dot(N, Vv), 0), m.film), 1.5f));
        if (m.metal > 0.5f) m.alb = V(minf(1, m.alb.x * tf.x), minf(1, m.alb.y * tf.y), minf(1, m.alb.z * tf.z));
        else { m.metal = 0.6f; m.alb = mix3(m.alb, V(minf(1, tf.x), minf(1, tf.y), minf(1, tf.z)), 0.6f); }
    }
    int ns_sun = depth == 0 ? NS_SUN : (depth == 1 ? 3 : 1);
    int ns_l = depth == 0 ? NS_LIGHT : 1;
    if (depth == 0) { REC_SPEC = 1; REC_RO = m.rough; REC_F0 = m.f0; REC_ME = m.metal; REC_AL = m.alb; REC_SV = V(0, 0, 0); REC_LI = V(0, 0, 0); REC_LP = V(0, 0, 0); }
    V3 col = depth == 0 ? direct(&m, P, N, Ng, Ngw, Vv, Vw, ns_sun, ns_l, rng)
                        : direct_b(&m, P, N, Ng, Ngw, Vv, Vw, ns_sun, ns_l, SEC_LBUDGET, rng);
    if (m.glit > 0 && depth == 0) col = add(col, glitter(g, &m, N, Vv, REC_SV, REC_LP, REC_LI));
    REC_SPEC = 0;
    // sky light and bounce light: path traced.  Where the glossy reflection below traces the shiny lobe itself, the
    // paths take only the diffuse lobe; on rougher surfaces they take both.
    V3 Po = add(P, mul(Ngw, e));
    V3 kd = mul(m.alb, 1 - m.metal);
    if (NPH > 0 && m.metal < 0.99f) col = add(col, vm(mul(kd, 1.0f / PI), caustic_E(P, Ng)));      // light focused by glass and mirrors
    int gloss_traced = m.rough < 0.35f && depth < 3;
    int ngi = depth == 0 ? NS_AO : (depth <= 3 ? 1 : 0);
    if (depth > 0 && FOOT_SEC && WL_DICE) ngi = 0;        // seen in a mirror or through a lens: quiet sky light, no one-sample bounce (its grain would differ per eye)
    int maxb = depth == 0 ? GI_BOUNCES : 1;
    V3 gi = V(0, 0, 0), galb = V(0, 0, 0);
    if (ngi > 0) {
        float o1 = rnd(rng), o2 = rnd(rng);
        for (int i = 0; i < ngi; i++) {
            float u, v; r2(i, o1, o2, &u, &v);
            V3 L; V3 wgt = bsdf_sample(&m, N, Ng, Vv, !gloss_traced, u, v, (i + rnd(rng)) / ngi, &L);
            if (lum(wgt) <= 0) continue;
            gi = add(gi, vm(wgt, gi_path(Po, r2w(P, L), maxb, rng)));
        }
        gi = mul(gi, 1.0f / ngi);
        float nv = maxf(dot(N, Vv), 1e-3f);
        V3 F0g = mix3(V(m.f0, m.f0, m.f0), m.alb, m.metal), Fv = F_sch(F0g, nv);
        galb = add(mul(vm(m.alb, sub(V(1, 1, 1), Fv)), 1 - m.metal), gloss_traced ? V(0, 0, 0) : Fv);
    } else {
        gi = vm(kd, mul(sky_irr(N), 0.75f));
    }
    col = add(col, gi);
    if (depth == 0) { AUX_IND = gi; AUX_ALB = galb; AUX_N = N; }
    // glossy / mirror reflection of the surroundings
    float fspec = m.f0 + (1 - m.f0) * powf(1 - maxf(dot(N, Vv), 0), 5);
    V3 F0 = mix3(V(m.f0, m.f0, m.f0), m.alb, m.metal);
    if (gloss_traced) {
        int ng = depth == 0 ? NS_GLOSS : 1;
        V3 acc = V(0, 0, 0); V3 t, b; basis(N, &t, &b);
        float a = maxf(m.rough * m.rough, 0.001f); float o1 = rnd(rng), o2 = rnd(rng);
        // v27: a mirror each eye looks into for itself.  Polished (rough <= 0.05): a true mirror, one ray.  Rougher: the
        // lobe's dice belong to the surface (a cell of the canonical world), not to the pixel, so both eyes meet the
        // same micro-surface and its grain fuses as a finish lying on the metal instead of fighting between the eyes.
        int eyed = OPTICS && OPTW && (depth > 0 ? FOOT_SEC : 1) && WL_DICE, perfect = eyed && m.rough <= 0.05f;
        if (perfect) ng = 1;
        else if (eyed) {
            float cs = exp2f(ceilf(log2f(maxf(2 * foot_px(P), 1e-3f))));
            uint32_t hh = hash32((uint32_t)(int)floorf(g->Pc.x / cs) * 73856093u ^ (uint32_t)(int)floorf(g->Pc.y / cs) * 19349663u ^ (uint32_t)(int)floorf(g->Pc.z / cs) * 83492791u ^ 0x7f4a7c15u);
            o1 = (hh & 0xffff) / 65536.0f; o2 = (hash32(hh + 1) & 0xffff) / 65536.0f;
        }
        for (int i = 0; i < ng; i++) {
            float u, v; r2(i, o1, o2, &u, &v);
            if (eyed) u = minf(u, 0.96f);                                // no far tail: it only makes fireflies
            float ct = sqrtf((1 - u) / (1 + (a * a - 1) * u)), stt = sqrtf(maxf(0, 1 - ct * ct)), ph = 2 * PI * v;
            V3 Hh = add(add(mul(t, stt * cosf(ph)), mul(b, stt * sinf(ph))), mul(N, ct));
            if (perfect) Hh = N;
            V3 rd = refl(mul(Vv, -1), Hh);
            if (dot(rd, Ng) <= 0) rd = refl(mul(Vv, -1), N);
            V3 F = F_sch(F0, maxf(dot(Vv, Hh), 0));
            int keep = SKIP_EMIT_T; SKIP_EMIT_T = m.rough > 0.15f;
            { int sec = depth > 0 && FOOT_SEC; NEXT_ON = 1; NEXT_F0 = sec ? FOOT_W : (D + maxf(P.z, 0)) / D;
              NEXT_SP = (sec ? CUR_SP : 1.0f / D) + 2 * ksgn * g->curv * NEXT_F0 / maxf(dot(N, Vv), 0.2f) + 0.5f * a; }      // a: the lobe's own width
            V3 L = trace_rad(Po, r2w(P, rd), depth + 1, rng, 0);
            SKIP_EMIT_T = keep;
            float lL = lum(L), cap = 4.0f; if (lL > cap) L = mul(L, cap / lL);      // clamp the rare stray highlight
            acc = add(acc, vm(F, L));
        }
        col = add(col, mul(acc, 1.0f / ng));
    } else if (ngi == 0) {                   // deep in a chain of reflections: the sky alone
        V3 rd = refl(mul(Vv, -1), N);
        V3 L = sky_dir(rd, 0);
        float occl = 0.5f + 0.5f * clampf(-rd.y * 3, 0, 1);
        col = add(col, mul(vm(F_sch(F0, maxf(dot(N, Vv), 0)), L), (1 - m.rough) * 0.6f * occl * (m.metal > 0.5f ? 1 : fspec * 4)));
    }
    return add(col, m.emis);
}

// ------------------------------------------------------------------------------------------------------------------
