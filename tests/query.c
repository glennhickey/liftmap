/* query -- check lmap_query_a / lmap_query_b and the cursor against a brute-force oracle.
 *
 * in: binary {int64 a; int64 b; int64 len; int64 strand; int32 amem; int32 bmem} x N,
 *     grouped by amem with a increasing within a member.
 * Axis-a member ids are remapped (reversed) before writing, so the input no longer
 * arrives in id order and the writer's dir.a sort is exercised.
 * The oracle maps a window to the other axis via the explicit base pairing
 * pair(i) = strand ? other+len-1-i : other+i, not via the library's clip formula. */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L          /* pread, pthread barriers, clock_gettime */
#endif
#include "../src/lmap_file.h"
#include "../src/lmap_io.h"
#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>
#include <zlib.h>

typedef struct { int64_t a,b,len,strand; int32_t am,bm; } inrec;

static int cmp_a(const void *x, const void *y) {
    const lmap_hit *p=x,*q=y; return (p->a>q->a)-(p->a<q->a);
}
static int cmp_b(const void *x, const void *y) {
    const lmap_hit *p=x,*q=y;
    if (p->b!=q->b) return (p->b>q->b)-(p->b<q->b);
    if (p->a_member!=q->a_member) return (p->a_member>q->a_member)-(p->a_member<q->a_member);
    return (p->a>q->a)-(p->a<q->a);
}

/* cursor order: key position, other member, other position, len, strand */
static int cur_axis;
static int cmp_cur(const void *x, const void *y) {
    const lmap_hit *p=x,*q=y; int K=cur_axis;
    int64_t kp=K?p->b:p->a, kq=K?q->b:q->a;
    if (kp!=kq) return (kp>kq)-(kp<kq);
    uint32_t mp=K?p->a_member:p->b_member, mq=K?q->a_member:q->b_member;
    if (mp!=mq) return (mp>mq)-(mp<mq);
    int64_t op=K?p->a:p->b, oq=K?q->a:q->b;
    if (op!=oq) return (op>oq)-(op<oq);
    if (p->len!=q->len) return (p->len>q->len)-(p->len<q->len);
    return (int)p->strand-(int)q->strand;
}
static int same_hit(const lmap_hit *x, const lmap_hit *y) {
    return x->a==y->a && x->b==y->b && x->len==y->len && x->strand==y->strand &&
           x->a_member==y->a_member && x->b_member==y->b_member;
}
static void as_hit(const inrec *r, lmap_hit *h) {
    h->a=r->a; h->b=r->b; h->len=r->len; h->strand=(uint8_t)r->strand;
    h->a_member=(uint32_t)r->am; h->b_member=(uint32_t)r->bm;
}

/* oracle clip, derived independently of the library */
static int oracle(const inrec *r, int axis, int64_t lo, int64_t hi, lmap_hit *h) {
    int64_t s0 = axis ? r->b : r->a, o0 = axis ? r->a : r->b;
    int64_t s = s0 > lo ? s0 : lo, e = s0 + r->len < hi ? s0 + r->len : hi;
    if (s >= e) return 0;
    int64_t i1 = s - s0, i2 = e - 1 - s0;               /* first and last offsets kept */
    int64_t p1 = r->strand ? o0 + r->len - 1 - i1 : o0 + i1;
    int64_t p2 = r->strand ? o0 + r->len - 1 - i2 : o0 + i2;
    int64_t other = p1 < p2 ? p1 : p2;
    if (axis) { h->b = s; h->a = other; } else { h->a = s; h->b = other; }
    h->len = e - s; h->strand = (uint8_t)r->strand;
    h->a_member = (uint32_t)r->am; h->b_member = (uint32_t)r->bm;
    return 1;
}

static uint64_t rng = 88172645463325252ULL;
static uint64_t xr(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }

/* ======================================================= runs stored as pieces
 *
 * query long DIR     any build: runs longer than 2^32 - 1, through the real writer.
 * query pieces DIR   test builds (-DLMAP_TEST_RUN_CAP): the cap lowered at run time, so
 *                    tiny runs of cap-1, cap, cap+1, 2cap, 2cap+1 and many times the cap,
 *                    both strands, at member ends and next to runs that abut on one axis
 *                    only, through every writer path, and pieces split elsewhere by the
 *                    test hook (another writer).
 *
 * Each file is checked against the logical runs (the truth): verify, the stored runs
 * (none past the cap, a piece alone in its chunk, spans within the cap), full scans on
 * both axes, and at every stored run's ends (so at every split point) and one base either
 * side, on both axes: point lookups, cursor windows (all, and filtered), and the one-shot
 * queries, each against a brute-force answer from the truth. */

typedef struct { lmap_hit *p; long n, cap; } hvec;
static void hv_push(hvec *v, const lmap_hit *h) {
    if (v->n == v->cap) { v->cap = v->cap ? v->cap * 2 : 256; v->p = realloc(v->p, (size_t)v->cap * sizeof *v->p); }
    v->p[v->n++] = *h;
}
static int pk_qa(const void *x, const void *y) {          /* lmap_query_a's order */
    const lmap_hit *p=x,*q=y;
    if (p->a!=q->a) return (p->a>q->a)-(p->a<q->a);
    if (p->b!=q->b) return (p->b>q->b)-(p->b<q->b);
    if (p->len!=q->len) return (p->len>q->len)-(p->len<q->len);
    return (int)p->strand-(int)q->strand;
}
static int pk_a_order(const void *x, const void *y) {     /* truth, by member then a */
    const lmap_hit *p=x,*q=y;
    if (p->a_member!=q->a_member) return (p->a_member>q->a_member)-(p->a_member<q->a_member);
    return pk_qa(x, y);
}
static int same_list(const lmap_hit *x, long nx, const lmap_hit *y, long ny) {
    if (nx != ny) return 0;
    for (long k = 0; k < nx; k++) if (!same_hit(&x[k], &y[k])) return 0;
    return 1;
}
static int as_rec(const lmap_hit *h, inrec *r) {
    r->a=h->a; r->b=h->b; r->len=h->len; r->strand=h->strand; r->am=(int32_t)h->a_member; r->bm=(int32_t)h->b_member;
    return 1;
}

/* Check the file at path against truth t[0..n), every run of it within cap. */
static long check_file(const char *path, const lmap_hit *t, long n, int64_t cap, int expect_pieces, long *nchecks) {
    long bad = 0, ck = 0;
#define FAILF(...) do { if (bad < 8) { fprintf(stderr, "%s: ", path); fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); } bad++; } while (0)
    lmap_file *f = lmap_open(path);
    if (!f) { fprintf(stderr, "%s: open failed\n", path); return 1; }
    ck++; if (lmap_verify(f) != 0) FAILF("lmap_verify failed");
    ck++; if (lmap_has_pieces(f) != expect_pieces) FAILF("has_pieces %d, want %d", lmap_has_pieces(f), expect_pieces);

    /* the runs as stored, and their ends on both axes: the probe points */
    hvec probe = {0};
    lmap_file_stats fs; lmap_get_stats(f, &fs);
    uint64_t stored = 0;
    for (uint32_t ci = 0; ci < lmap_n_chunks(f); ci++) {
        const lmap_chunk *c = lmap_chunk_at(f, ci);
        lmap_run *rr = malloc((size_t)c->n_runs * sizeof *rr);
        ck++; if (lmap_read_chunk(f, ci, rr) != 0) { FAILF("read_chunk %u", ci); free(rr); continue; }
        ck++; if (c->a_span > (uint64_t)cap || c->b_span > (uint64_t)cap) FAILF("chunk %u spans %u/%u past the cap", ci, c->a_span, c->b_span);
        for (uint32_t k = 0; k < c->n_runs; k++) {
            const lmap_run *r = &rr[k];
            stored++;
            ck++; if (r->len > cap) FAILF("chunk %u stores a run of %lld", ci, (long long)r->len);
            /* a stored run that is part of a longer truth run is a piece: alone in its chunk */
            int piece = 1;
            for (long i = 0; i < n; i++)
                if (t[i].a_member == c->a_member && t[i].b_member == c->b_member && t[i].strand == r->strand &&
                    t[i].a == r->a && t[i].len == r->len && t[i].b == r->b) { piece = 0; break; }
            ck++; if (piece && c->n_runs != 1) FAILF("chunk %u: a piece shares its chunk with %u runs", ci, c->n_runs - 1);
            lmap_hit p = { c->a_member, c->b_member, r->a, r->b, r->len, (uint8_t)piece };   /* strand: is a piece */
            if (piece || stored % 4 == 0) hv_push(&probe, &p);       /* every piece; some others */
        }
        free(rr);
    }
    ck++; if (stored != fs.runs) FAILF("stats say %llu runs, %llu stored", (unsigned long long)fs.runs, (unsigned long long)stored);
    uint64_t nread = 0;
    ck++; if (lmap_count_runs(f, &nread) != 0 || nread != (uint64_t)n)
        FAILF("lmap_count_runs says %llu, want %ld", (unsigned long long)nread, n);

    lmap_hit *exp = malloc((size_t)(n + 1) * sizeof *exp), *got = malloc((size_t)(n + 1) * sizeof *got);
    /* full scans, every member of both axes, streaming and caching */
    for (int K = 0; K < 2; K++)
        for (uint32_t m = 0; m < lmap_n_members(f, K); m++) {
            long ne = 0;
            for (long i = 0; i < n; i++) if ((K ? t[i].b_member : t[i].a_member) == m) exp[ne++] = t[i];
            cur_axis = K; qsort(exp, (size_t)ne, sizeof *exp, cmp_cur);
            for (int bud = 0; bud < 2; bud++) {
                lmap_cursor *c = lmap_cursor_open(f, K, m, NULL, 0, bud ? LMAP_CACHE_ALL : 0);
                long ng = 0; lmap_hit h;
                int rc = c ? lmap_cursor_seek(c, 0, (int64_t)lmap_member_at(f, K, m)->length) : -1;
                while (rc == 0 && (rc = lmap_cursor_next(c, &h)) == 1) { rc = 0; if (ng <= n) got[ng] = h; ng++; }
                ck++; if (rc != 0 || !same_list(got, ng, exp, ne)) FAILF("scan axis %c member %u: rc %d, %ld runs, want %ld", K ? 'b' : 'a', m, rc, ng, ne);
                lmap_cursor_close(c);
            }
        }

    /* at every stored run's ends, and either side */
    for (long pi = 0; pi < probe.n; pi++)
        for (int K = 0; K < 2; K++) {
            const lmap_hit *pr = &probe.p[pi];
            uint32_t m = K ? pr->b_member : pr->a_member, O1 = K ? pr->a_member : pr->b_member;
            int64_t mlen = (int64_t)lmap_member_at(f, K, m)->length;
            int64_t ends[2] = { K ? pr->b : pr->a, (K ? pr->b : pr->a) + pr->len };
            lmap_cursor *c = lmap_cursor_open(f, K, m, NULL, 0, (pi & 1) ? LMAP_CACHE_ALL : 0);
            lmap_cursor *cf = lmap_cursor_open(f, K, m, &O1, 1, 0);         /* filtered: one other member */
            if (!c || !cf) { FAILF("cursor_open"); lmap_cursor_close(c); lmap_cursor_close(cf); continue; }
            for (int e = 0; e < 2; e++)
                for (int64_t d = -1; d <= 1; d++) {
                    if (d > 0 && ends[e] > INT64_MAX - d) continue;          /* at the top of the range */
                    int64_t pos = ends[e] + d;
                    if (pos < 0 || pos >= mlen) continue;
                    long ne = 0;                                           /* point */
                    for (long i = 0; i < n; i++) {
                        int64_t s = K ? t[i].b : t[i].a;
                        if ((K ? t[i].b_member : t[i].a_member) == m && s <= pos && pos < s + t[i].len) exp[ne++] = t[i];
                    }
                    cur_axis = K; qsort(exp, (size_t)ne, sizeof *exp, cmp_cur);
                    int np = lmap_cursor_point(c, pos, got, (int)(n + 1));
                    ck++; if (np < 0 || !same_list(got, np, exp, ne)) FAILF("point axis %c m %u pos %lld: %d hits, want %ld", K ? 'b' : 'a', m, (long long)pos, np, ne);
                    for (int64_t w = 1; w <= 3; w += 2) {                    /* windows */
                        int64_t lo = pos - w < 0 ? 0 : pos - w, hi = pos > INT64_MAX - w ? INT64_MAX : pos + w;
                        for (int filt = 0; filt < (w == 1 ? 2 : 1); filt++) {
                            ne = 0;
                            for (long i = 0; i < n; i++) {
                                int64_t s = K ? t[i].b : t[i].a;
                                if ((K ? t[i].b_member : t[i].a_member) != m || s >= hi || s + t[i].len <= lo) continue;
                                if (filt && (K ? t[i].a_member : t[i].b_member) != O1) continue;
                                exp[ne++] = t[i];
                            }
                            cur_axis = K; qsort(exp, (size_t)ne, sizeof *exp, cmp_cur);
                            lmap_cursor *cc = filt ? cf : c;
                            long ng = 0; lmap_hit h;
                            int rc = lmap_cursor_seek(cc, lo, hi);
                            while (rc == 0 && (rc = lmap_cursor_next(cc, &h)) == 1) { rc = 0; if (ng <= n) got[ng] = h; ng++; }
                            ck++; if (rc != 0 || !same_list(got, ng, exp, ne))
                                FAILF("window axis %c m %u [%lld,%lld) filt %d: %ld hits, want %ld", K ? 'b' : 'a', m, (long long)lo, (long long)hi, filt, ng, ne);
                        }
                        if (w != 1) continue;
                        ne = 0;                                            /* one-shot query, clipped */
                        for (long i = 0; i < n; i++) {
                            inrec r;
                            if ((K ? t[i].b_member : t[i].a_member) == m && as_rec(&t[i], &r) && oracle(&r, K, lo, hi, &exp[ne])) ne++;
                        }
                        qsort(exp, (size_t)ne, sizeof *exp, K ? cmp_b : pk_qa);
                        lmap_hit *q; size_t nq;
                        int rc = K ? lmap_query_b(f, m, lo, hi, &q, &nq, NULL) : lmap_query_a(f, m, lo, hi, &q, &nq, NULL);
                        ck++; if (rc != 0 || !same_list(q, (long)nq, exp, ne))
                            FAILF("query_%c m %u [%lld,%lld): %zu hits, want %ld", K ? 'b' : 'a', m, (long long)lo, (long long)hi, nq, ne);
                        if (rc == 0) free(q);
                        lmap_lifted *lf; size_t nl;                        /* lift: one piece per run */
                        lmap_lift_opts lo_ = LMAP_LIFT_OPTS_DEFAULT;
                        rc = lmap_lift(f, K, m, lo, hi, &lo_, &lf, &nl);
                        ck++; if (rc != 0 || (long)nl != ne) FAILF("lift %c m %u [%lld,%lld): %zu, want %ld", K ? 'b' : 'a', m, (long long)lo, (long long)hi, nl, ne);
                        if (rc == 0) free(lf);
                    }
                }
            lmap_cursor_close(c); lmap_cursor_close(cf);
        }
    free(exp); free(got); free(probe.p);
    lmap_close(f);
    *nchecks += ck;
#undef FAILF
    return bad;
}

/* A writer's or builder's refusal of a long run outside order a (SPEC 1.2a). */
static int is_order_refusal(const char *why) { return why && strstr(why, "which only order a allows") != NULL; }

/* The builder fed truth t as fragments: abutting, in order (presorted), or shuffled with
 * overlapping repeats (merged in memory, or spilled with mem 1).  Long runs exist only
 * once the builder has merged them.  Returns the builder's canonical run count, -2 if it
 * refused a long run in order b, -1 on another error. */
static long build_from(const char *path, const lmap_hit *t, long n, const uint64_t *len[2], const uint32_t nm[2],
                       int mode, int overlap, int64_t frag) {
    lmap_builder *b = lmap_builder_open(path, "hal.branch", mode == 2 ? 1 : 0, NULL);
    if (!b) return -1;
    char nmb[32];
    for (int ax = 0; ax < 2; ax++)
        for (uint32_t i = 0; i < nm[ax]; i++) { snprintf(nmb, sizeof nmb, "%c%u", ax ? 'b' : 'a', i); lmap_builder_add_member(b, ax, nmb, len[ax][i]); }
    lmap_builder_allow_overlap(b, overlap);
    if (mode == 3 && lmap_builder_set_presorted(b, 1)) return -1;
    hvec fr = {0};
    for (long i = 0; i < n; i++) {
        for (int64_t o = 0; o < t[i].len; ) {
            int64_t l = 1 + (int64_t)(xr() % (uint64_t)frag);
            if (l > t[i].len - o) l = t[i].len - o;
            lmap_hit h = t[i];
            h.a = t[i].a + o; h.len = l;
            h.b = t[i].strand ? t[i].b + t[i].len - o - l : t[i].b + o;
            hv_push(&fr, &h);
            if (mode != 3 && xr() % 4 == 0) {                  /* an overlapping repeat */
                int64_t s = (int64_t)(xr() % (uint64_t)l), e = s + 1 + (int64_t)(xr() % (uint64_t)(l - s));
                lmap_hit g = h; g.a = h.a + s; g.len = e - s;
                g.b = h.strand ? h.b + h.len - e : h.b + s;
                hv_push(&fr, &g);
            }
            o += l;
        }
    }
    while (mode == 2 && fr.n && fr.n < 3000) {                 /* enough records to spill */
        lmap_hit g = fr.p[xr() % (uint64_t)fr.n];
        int64_t s = (int64_t)(xr() % (uint64_t)g.len);
        g.b = g.strand ? g.b : g.b + s; g.a += s; g.len -= s;    /* a tail: still inside the run */
        hv_push(&fr, &g);
    }
    if (mode == 3) qsort(fr.p, (size_t)fr.n, sizeof *fr.p, pk_a_order);
    else for (long i = fr.n - 1; i > 0; i--) { long j = (long)(xr() % (uint64_t)(i + 1)); lmap_hit x = fr.p[i]; fr.p[i] = fr.p[j]; fr.p[j] = x; }
    for (long i = 0; i < fr.n; i++)
        if (lmap_builder_add_run(b, fr.p[i].a_member, fr.p[i].b_member, fr.p[i].a, fr.p[i].b, fr.p[i].len, fr.p[i].strand)) {
            int r = is_order_refusal(lmap_builder_error(b)) ? -2 : -1;
            if (r == -1) fprintf(stderr, "%s: %s\n", path, lmap_builder_error(b));
            free(fr.p); lmap_builder_abort(b); return r;
        }
    free(fr.p);
    lmap_build_stats st;
    if (lmap_builder_close(b, &st)) {
        if (is_order_refusal(st.error)) return -2;
        fprintf(stderr, "%s: %s\n", path, st.error); return -1;
    }
    if (mode == 2 && !st.spill_segments) { fprintf(stderr, "%s: did not spill\n", path); return -1; }
    return (long)st.runs;
}

/* The raw writer, truth in a order: order a, or order b (with A_OVERLAP if overlap),
 * chunks of `count` runs (0: the default) stored with `codec`.  -2 if it refused a long
 * run in order b, which must leave the writer usable: the other runs are then written, and
 * the file must hold exactly them, without bit 2 (*refused counts the refusals). */
static int write_raw_with(const char *path, const lmap_hit *t, long n, const uint64_t *len[2], const uint32_t nm[2],
                          int order, int overlap, uint32_t count, int codec, long *refused) {
    lmap_writer *w = lmap_writer_open(path, "hal.branch");
    if (!w || lmap_writer_set_order(w, order) || (overlap && lmap_writer_set_a_overlap(w)) ||
        (count && lmap_writer_set_params(w, count, 1000000, codec))) { lmap_writer_abort(w); return -1; }
    char nmb[32];
    for (int ax = 0; ax < 2; ax++)
        for (uint32_t i = 0; i < nm[ax]; i++) { snprintf(nmb, sizeof nmb, "%c%u", ax ? 'b' : 'a', i); lmap_writer_add_member(w, ax, nmb, len[ax][i]); }
    long nref = 0;
    for (long i = 0; i < n; i++)
        if (lmap_writer_add_run(w, t[i].a_member, t[i].b_member, t[i].a, t[i].b, t[i].len, t[i].strand)) {
            if (order == LMAP_ORDER_B && t[i].len > (int64_t)LMAP_RUN_MAX && is_order_refusal(lmap_writer_error(w))) { nref++; continue; }
            fprintf(stderr, "%s: add_run %ld refused: %s\n", path, i, lmap_writer_error(w)); lmap_writer_abort(w); return -1;
        }
    if (refused) *refused = nref;
    int rc = lmap_writer_close(w);
    return rc ? rc : nref ? -2 : 0;
}
#ifdef LMAP_TEST_RUN_CAP
static int write_raw(const char *path, const lmap_hit *t, long n, const uint64_t *len[2], const uint32_t nm[2],
                     int order, int overlap) {
    return write_raw_with(path, t, n, len, nm, order, overlap, 0, 0, NULL);
}
#endif

/* Truth t without its runs longer than the cap: what a writer that refused them holds. */
static long short_runs(const lmap_hit *t, long n, lmap_hit *out) {
    long k = 0;
    for (long i = 0; i < n; i++) if (t[i].len <= (int64_t)LMAP_RUN_MAX) out[k++] = t[i];
    return k;
}

/* Run the paths over truth t and check each file.  Pieces are order a's alone (SPEC 1.2a):
 * every path that stores in order b -- the raw writer in order b, and the builder when axis
 * a overlaps -- must refuse a truth with a run over the cap, saying why.  The raw writer
 * stays usable after it: what it wrote must be exactly the other runs. */
static long check_all(const char *dir, const char *tag, const lmap_hit *t, long n, const uint64_t *len[2],
                      const uint32_t nm[2], int64_t cap, int64_t frag, int overlap, long *nfiles, long *nchecks) {
    long bad = 0;
    int pieces = 0;
    for (long i = 0; i < n; i++) if (t[i].len > cap) pieces = 1;
    char path[1024];
    static const char *mname[] = { "raw-a", "raw-b", "built-spilled", "built-presorted", "built" };
    for (int mode = 0; mode < 5; mode++) {
        if (overlap && mode == 0) continue;                    /* order a cannot overlap */
        if (overlap && mode == 3) continue;                    /* presorted overlap: order b, same as raw-b */
        int order_b = mode == 1 || overlap;
        snprintf(path, sizeof path, "%s/%s.%s.lmap", dir, tag, mname[mode]);
        int ok;
        if (mode < 2) {
            long nref = 0;
            int rc = write_raw_with(path, t, n, len, nm, mode ? LMAP_ORDER_B : LMAP_ORDER_A, overlap, 0, 0, &nref);
            (*nchecks)++;
            if (rc == -2 && pieces && order_b) {               /* refused: the file holds the rest */
                lmap_hit *rest = malloc((size_t)(n ? n : 1) * sizeof *rest);
                long nr = short_runs(t, n, rest);
                if (nr + nref != n) { fprintf(stderr, "%s: refused %ld runs, want %ld\n", path, nref, n - nr); bad++; }
                bad += check_file(path, rest, nr, cap, 0, nchecks);
                free(rest);
                (*nfiles)++;
                continue;
            }
            ok = rc == 0 && !(pieces && order_b);
            if (rc == 0 && pieces && order_b) fprintf(stderr, "%s: order b stored a run over the cap\n", path);
        } else {
            long runs = build_from(path, t, n, len, nm, mode == 4 ? 0 : mode, overlap, frag);
            (*nchecks)++;
            if (runs == -2 && pieces && order_b) continue;    /* refused, saying why */
            ok = runs == n;
            if (runs >= 0 && runs != n) fprintf(stderr, "%s: builder made %ld canonical runs, want %ld\n", path, runs, n);
            if (runs == -2) fprintf(stderr, "%s: the builder refused a long run in order a\n", path);
        }
        if (!ok) { bad++; continue; }
        bad += check_file(path, t, n, cap, pieces, nchecks);
        (*nfiles)++;
    }
    return bad;
}

#ifdef LMAP_TEST_RUN_CAP
/* A truth: maximal runs on three a members, each a function of a (or, with overlap, a
 * second layer far off on b), lengths drawn around the cap. */
static long gen_truth(lmap_hit **out, uint64_t *len[2], uint32_t nm[2], int64_t cap, int64_t big, int overlap, long nper) {
    hvec v = {0};
    nm[0] = 3; nm[1] = 3;
    const int64_t menu[] = { cap - 1, cap, cap + 1, 2 * cap, 2 * cap + 1, big * cap + 5 };
    int64_t bspace = 8 * cap + 1000;
    for (uint32_t am = 0; am < nm[0]; am++) {
        int64_t a = am == 0 ? 0 : (int64_t)(xr() % 7);
        for (long i = 0; i < nper; i++) {
            lmap_hit h;
            int pick = (int)(xr() % 8);
            h.len = pick < 6 ? menu[pick] : 1 + (int64_t)(xr() % (uint64_t)(3 * cap));
            if (h.len < 1) h.len = 1;
            h.a_member = am; h.b_member = (uint32_t)(xr() % nm[1]); h.strand = (uint8_t)(xr() & 1);
            h.a = a;
            const lmap_hit *pv = v.n ? &v.p[v.n - 1] : NULL;
            int kind = (int)(xr() % 6);
            if (i == 0) h.b = 0;                                           /* member starts */
            else if (kind == 0 && pv && pv->a_member == am) {              /* abuts on b only */
                h.b_member = pv->b_member; h.strand = pv->strand;
                h.b = pv->strand ? pv->b - h.len : pv->b + pv->len;
                if (h.b < 0) h.b = pv->b + pv->len;
                h.a += 1 + (int64_t)(xr() % 3);
            } else if (kind == 1 && pv && pv->a_member == am && pv->a + pv->len == a) {   /* abuts on both, other strand */
                h.b_member = pv->b_member; h.strand = !pv->strand;
                h.b = pv->strand ? (pv->b - h.len >= 0 ? pv->b - h.len : pv->b + pv->len) : pv->b + pv->len;
            } else h.b = (int64_t)(xr() % (uint64_t)bspace);
            hv_push(&v, &h);
            a = h.a + h.len + ((xr() % 3) ? 0 : 1 + (int64_t)(xr() % (uint64_t)cap));   /* often abuts on a */
        }
    }
    if (overlap)                                       /* a second layer over a0, far off on b */
        for (long i = 0, k = v.n; i < k; i++) {
            if (v.p[i].a_member != 0 || xr() % 2) continue;
            lmap_hit h = v.p[i];
            h.b += (int64_t)1 << 30; h.strand = (uint8_t)(xr() & 1);   /* no diagonal shared with the first */
            hv_push(&v, &h);
        }
    /* canonical: join what happens to continue a run on its diagonal (same members, strand) */
    qsort(v.p, (size_t)v.n, sizeof *v.p, pk_a_order);
    long w = 0;
    for (long i = 0; i < v.n; i++) {
        lmap_hit *h = &v.p[i];
        long j = -1;
        for (long k = w - 1; k >= 0 && v.p[k].a_member == h->a_member && k >= w - 64; k--) {
            lmap_hit *p = &v.p[k];
            if (p->b_member == h->b_member && p->strand == h->strand && p->a + p->len == h->a &&
                (h->strand ? h->b + h->len == p->b : p->b + p->len == h->b)) { j = k; break; }
        }
        if (j >= 0) { v.p[j].len += h->len; if (h->strand) v.p[j].b = h->b; }
        else v.p[w++] = *h;
    }
    v.n = w;
    for (int ax = 0; ax < 2; ax++) {
        len[ax] = calloc(nm[ax], sizeof *len[ax]);
        for (long i = 0; i < v.n; i++) {
            uint32_t m = ax ? v.p[i].b_member : v.p[i].a_member;
            uint64_t e = (uint64_t)((ax ? v.p[i].b : v.p[i].a) + v.p[i].len);
            if (e > len[ax][m]) len[ax][m] = e;                 /* some run ends at its member's end */
        }
        for (uint32_t m = 0; m < nm[ax]; m++) if (!len[ax][m]) len[ax][m] = 1;
    }
    *out = v.p;
    return v.n;
}
#endif

/* Byte identity.  Fixed inputs, stored verbatim (codec 0, so that zlib's version cannot
 * matter), must give exactly these files: a change to any of them changes what the writer
 * writes.  The two without pieces are byte for byte what liftmap wrote before pieces existed
 * (db95a22).  If a change is meant, update the numbers and say so. */
static uint32_t file_crc(const char *path, long *size) {
    FILE *fp = fopen(path, "rb");
    uint8_t buf[65536]; size_t k; uLong c = crc32(0L, Z_NULL, 0);
    *size = 0;
    if (!fp) return 0;
    while ((k = fread(buf, 1, sizeof buf, fp)) > 0) { c = crc32(c, buf, (uInt)k); *size += (long)k; }
    fclose(fp);
    return (uint32_t)c;
}

static long fixed_files(const char *dir, const lmap_hit *lt, long ln, const uint64_t *llen[2], const uint32_t lnm[2]) {
    /* 600 runs on three axis-a members and two axis-b members, from arithmetic alone */
    enum { NF = 600 };
    lmap_hit *t = malloc(NF * sizeof *t);
    long k = 0;
    for (uint32_t am = 0; am < 3; am++)
        for (long i = 0; i < NF / 3; i++, k++) {
            lmap_hit h = { am, (uint32_t)((k / 50) % 2), 1000 * i + k % 7, (k * 7919) % 50000, 1 + (k * 31) % 400,
                           (uint8_t)((k * 13) % 5 == 0) };
            t[k] = h;
        }
    uint32_t nm[2] = { 3, 2 };
    uint64_t la[3] = { 200000, 200000, 200000 }, lb[2] = { 60000, 60000 };
    const uint64_t *len[2] = { la, lb };
    static const struct { const char *what; uint32_t crc; long size; } want[] = {
        { "600 runs, order a",                                   0x66b4d42a, 5752 },
        { "600 runs, order b",                                   0xf3211931, 5368 },
        { "the long runs, order a, pieces at the real cap",      0x6033df09, 2232 },
    };
    long bad = 0;
    char path[1024];
    for (int i = 0; i < 3; i++) {
        snprintf(path, sizeof path, "%s/fixed%d.lmap", dir, i);
        int rc = i < 2 ? write_raw_with(path, t, NF, len, nm, i ? LMAP_ORDER_B : LMAP_ORDER_A, 0, 8192, LMAP_CODEC_NONE, NULL)
                       : write_raw_with(path, lt, ln, llen, lnm, LMAP_ORDER_A, 0, 8192, LMAP_CODEC_NONE, NULL);
        long size;
        uint32_t crc = file_crc(path, &size);
        if (rc != 0 || crc != want[i].crc || size != want[i].size) {
            fprintf(stderr, "FAIL fixed file %d (%s): crc %08x size %ld, want %08x size %ld\n",
                    i, want[i].what, crc, size, want[i].crc, want[i].size);
            bad++;
        }
    }
    free(t);
    printf("byte identity of 3 fixed files: %ld failures\n", bad);
    return bad;
}

static int long_main(const char *dir) {
    /* real cap: runs past 2^32 - 1, through the writer and both builder paths */
    const int64_t G = (int64_t)1 << 32;
    lmap_hit t[] = {
        { 0, 0, 0,          5,             G + 5,         0 },    /* one split, at the start */
        { 0, 0, G + 5,      (int64_t)1 << 36, 1000,       0 },    /* abuts on a only */
        { 0, 1, G + 1005,   1 << 20,       3 * G + 7,     1 },    /* reverse, three full pieces and 10 */
        { 0, 1, 4 * G + 1012, (1 << 20) + 3 * G + 7, G - 1, 0 },  /* exactly the cap; abuts it on both axes, other strand */
        { 1, 0, 0,          G + 5,         2 * G - 2,     1 },    /* two full pieces exactly */
        { 1, 1, 2 * G,      0,             G,             0 },    /* the cap plus one */
    };
    long n = (long)(sizeof t / sizeof *t);
    uint32_t nm[2] = { 2, 2 };
    uint64_t la[2] = { 6 * G, 3 * G }, lb[2] = { (uint64_t)1 << 37, (uint64_t)1 << 35 };
    const uint64_t *len[2] = { la, lb };
    long nfiles = 0, nchecks = 0;
    long bad = check_all(dir, "long", t, n, len, nm, (int64_t)0xFFFFFFFF, (int64_t)1 << 31, 0, &nfiles, &nchecks);
    printf("long runs (cap 2^32 - 1): %ld files, %ld checks, %ld failures\n", nfiles, nchecks, bad);
    long fb = fixed_files(dir, t, n, len, nm);
    return bad || fb ? 1 : 0;
}

#ifdef LMAP_TEST_RUN_CAP
static int64_t piece_mode;
static int64_t test_piece(int64_t len, int64_t done, int64_t cap) {
    int64_t left = len - done;
    switch (piece_mode) {
    case 1: return 1 + (int64_t)(xr() % (uint64_t)(left < cap ? left : cap));   /* anywhere */
    case 2: return left > cap ? (left + 1) / 2 < cap ? (left + 1) / 2 : cap : left;   /* halves */
    case 3: return cap > 1 ? cap - 1 : 1;                                        /* one short */
    default: return 0;
    }
}


/* ======================================================= hostile files
 *
 * A file's fields edited in place and every CRC re-sealed (dir.crc's pages, each section,
 * the footer, the header), so that only a reader's own checks stand between the edit and
 * a wrong answer.  Sizes never change, so section offsets stay put. */

typedef struct { char id[256]; uint64_t off, len; size_t crcpos; } lsec;
typedef struct { uint8_t *b; size_t n; int nsec; lsec sec[64]; uint64_t foot_off, foot_len, nchunks; } lmed;

static uint64_t g64(const uint8_t *p) { uint64_t v = 0; for (int i = 7; i >= 0; i--) v = v << 8 | p[i]; return v; }
static uint32_t g32(const uint8_t *p) { return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24; }
static void p64(uint8_t *p, uint64_t v) { for (int i = 0; i < 8; i++) p[i] = (uint8_t)(v >> 8 * i); }
static void p32(uint8_t *p, uint32_t v) { for (int i = 0; i < 4; i++) p[i] = (uint8_t)(v >> 8 * i); }

static lsec *led_sec(lmed *e, const char *id) {
    for (int i = 0; i < e->nsec; i++) if (!strcmp(e->sec[i].id, id)) return &e->sec[i];
    fprintf(stderr, "no section %s\n", id); exit(2);
}
static void led_load(lmed *e, const char *path) {
    memset(e, 0, sizeof *e);
    FILE *fp = fopen(path, "rb");
    if (!fp) { perror(path); exit(2); }
    fseek(fp, 0, SEEK_END); long sz = ftell(fp); fseek(fp, 0, SEEK_SET);
    e->b = malloc((size_t)sz); e->n = (size_t)sz;
    if (!e->b || fread(e->b, 1, (size_t)sz, fp) != (size_t)sz) { perror(path); exit(2); }
    fclose(fp);
    e->foot_off = g64(e->b + sz - 32); e->foot_len = g64(e->b + sz - 24);
    const uint8_t *p = e->b + e->foot_off;
    e->nsec = (int)g32(p); p += 4;
    if (e->nsec > 64) { fprintf(stderr, "%s: %d sections\n", path, e->nsec); exit(2); }
    for (int i = 0; i < e->nsec; i++) {          /* u8 id_len, id, u64 off, len, raw, u8 codec, flags, u32 crc */
        int idl = *p++;
        memcpy(e->sec[i].id, p, (size_t)idl); e->sec[i].id[idl] = 0; p += idl;
        e->sec[i].off = g64(p); e->sec[i].len = g64(p + 8);
        e->sec[i].crcpos = (size_t)(p + 26 - e->b);
        p += 30;
    }
    e->nchunks = g64(e->b + led_sec(e, "dir.crc")->off + 8);
}
/* dir.a entry i (72 bytes): a_member 0, b_member 4, a_min 8, a_span 16, b_span 20, b_min 24 */
static uint8_t *led_dira(lmed *e, uint64_t i) { return e->b + led_sec(e, "dir.a")->off + 72 * i; }
/* mem.a / mem.b entry i (40 bytes): length at 8 */
static uint8_t *led_mem(lmed *e, int ax, uint32_t i) { return e->b + led_sec(e, ax ? "mem.b" : "mem.a")->off + 8 + 40 * (uint64_t)i; }

/* Recompute what depends on the edited fields -- dir.a.max and dir.b's running maxima
 * (the order of dir.b is kept), then every CRC -- and write the file to path. */
static void led_save(lmed *e, const char *path) {
    uint8_t *b = e->b;
    lsec *da = led_sec(e, "dir.a"), *dx = led_sec(e, "dir.a.max"), *db = led_sec(e, "dir.b"), *dc = led_sec(e, "dir.crc");
    uint64_t n = e->nchunks, run = 0;
    uint32_t prev = UINT32_MAX;
    for (uint64_t i = 0; i < n; i++) {
        const uint8_t *x = b + da->off + 72 * i;
        uint64_t end = g64(x + 8) + g32(x + 16);
        if (g32(x) != prev) { run = 0; prev = g32(x); }
        if (end > run) run = end;
        p64(b + dx->off + 8 * i, run);
    }
    run = 0; prev = UINT32_MAX;
    for (uint64_t i = 0; i < n; i++) {
        uint8_t *y = b + db->off + 12 * i;
        const uint8_t *x = b + da->off + 72 * (uint64_t)g32(y);
        uint64_t end = g64(x + 24) + g32(x + 20);
        if (g32(x + 4) != prev) { run = 0; prev = g32(x + 4); }
        if (end > run) run = end;
        p64(y + 4, run);
    }
    uint64_t np = (n + 4095) / 4096;
    const lsec *ds[3] = { da, dx, db };
    const uint64_t es[3] = { 72, 8, 12 };
    for (int k = 0; k < 3; k++)
        for (uint64_t pg = 0; pg < np; pg++) {
            uint64_t first = pg * 4096, cnt = n - first < 4096 ? n - first : 4096;
            p32(b + dc->off + 32 + 4 * (k * np + pg), (uint32_t)crc32(0L, b + ds[k]->off + first * es[k], (uInt)(cnt * es[k])));
        }
    for (int i = 0; i < e->nsec; i++)
        p32(b + e->sec[i].crcpos, (uint32_t)crc32(0L, b + e->sec[i].off, (uInt)e->sec[i].len));
    p32(b + e->n - 16, (uint32_t)crc32(0L, b + e->foot_off, (uInt)e->foot_len));
    p32(b + e->n - 12, (uint32_t)crc32(0L, b, 64));
    FILE *fp = fopen(path, "wb");
    if (!fp || fwrite(b, 1, e->n, fp) != e->n || fclose(fp)) { perror(path); exit(2); }
}

/* Every run of member m on axis K through one cursor, in cursor order: how many, or -1 if
 * the cursor cannot be opened or fails. */
static long scan_member(lmap_file *f, int K, uint32_t m, lmap_hit *out, long max) {
    lmap_cursor *c = lmap_cursor_open(f, K, m, NULL, 0, 0);
    if (!c) return -1;
    long n = 0; lmap_hit h;
    int rc = lmap_cursor_seek(c, 0, (int64_t)lmap_member_at(f, K, m)->length);
    while (rc == 0 && (rc = lmap_cursor_next(c, &h)) == 1) { rc = 0; if (n < max) out[n] = h; n++; }
    lmap_cursor_close(c);
    return rc == 0 ? n : -1;
}

/* scan_member on both axes equals want[0..nw) (any order) */
static int reads_as(lmap_file *f, const lmap_hit *want, long nw) {
    lmap_hit exp[16], got[16];
    if (nw > 16) return 0;
    for (int K = 0; K < 2; K++) {
        memcpy(exp, want, (size_t)nw * sizeof *exp);
        cur_axis = K; qsort(exp, (size_t)nw, sizeof *exp, cmp_cur);
        long ng = scan_member(f, K, 0, got, 16);
        if (ng < 0 || !same_list(got, ng, exp, nw)) return 0;
    }
    return 1;
}

/* Every member of both axes, each through one cursor, reads as want[0..nw): the runs
 * keyed on it, in cursor order. */
static int reads_all(lmap_file *f, const lmap_hit *want, long nw) {
    lmap_hit exp[32], got[32];
    for (int K = 0; K < 2; K++)
        for (uint32_t m = 0; m < lmap_n_members(f, K); m++) {
            long ne = 0;
            for (long i = 0; i < nw; i++)
                if ((K ? want[i].b_member : want[i].a_member) == m && ne < 32) exp[ne++] = want[i];
            cur_axis = K; qsort(exp, (size_t)ne, sizeof *exp, cmp_cur);
            long ng = scan_member(f, K, m, got, 32);
            if (ng < 0 || !same_list(got, ng, exp, ne)) return 0;
        }
    return 1;
}

static long hostile_tests(const char *dir, long *nchecks) {
    long bad = 0;
#define HCHECK(what, cond) do { (*nchecks)++; if (!(cond)) { fprintf(stderr, "FAIL %s\n", what); bad++; } } while (0)
    char p0[1024], p1[1024];
    lmap_test_run_cap = 10; lmap_test_piece_len = NULL;
    /* three runs of one member pair: 35 bases as pieces in chunks 0-3, 25 reverse in 4-6, 5 in
     * 7; axis-b member b1 has no runs */
    lmap_hit t[] = { { 0, 0, 0, 0, 35, 0 }, { 0, 0, 100, 200, 25, 1 }, { 0, 0, 200, 50, 5, 0 } };
    uint32_t nm[2] = { 1, 2 };
    uint64_t la[1] = { 1000 }, lb[2] = { 1000, 1000 };
    const uint64_t *len[2] = { la, lb };
    snprintf(p0, sizeof p0, "%s/hostile.lmap", dir);
    snprintf(p1, sizeof p1, "%s/hostile.ed.lmap", dir);
    HCHECK("hostile: the file is written", write_raw(p0, t, 3, len, nm, LMAP_ORDER_A, 0) == 0);
    bad += check_file(p0, t, 3, 10, 1, nchecks);
    lmed e;
    lmap_file *f;
    led_load(&e, p0);
    HCHECK("hostile: 8 chunks", e.nchunks == 8);
    free(e.b);

    /* two pieces of one member pair overlap on axis a, although bit 0 is clear: chunk 1,
     * (10,10,10), moved to start at 9 (its run moves with it, so it is still a piece) */
    led_load(&e, p0); p64(led_dira(&e, 1) + 8, 9); led_save(&e, p1); free(e.b);
    f = lmap_open(p1);
    HCHECK("overlapping pieces: the file opens (the damage is in the directory)", f != NULL);
    lmap_hit got[16];
    HCHECK("overlapping pieces: a cursor keyed on axis a fails", f && scan_member(f, 0, 0, got, 16) < 0);
    HCHECK("overlapping pieces: a cursor keyed on axis b fails", f && scan_member(f, 1, 0, got, 16) < 0);
    HCHECK("overlapping pieces: verify refuses", f && lmap_verify(f) != 0);
    {
        /* filtered cursors: one that selects the member's chunks fails like the others; one
         * whose filter selects none of them has nothing to read, so it opens, empty */
        uint32_t b0 = 0, b1 = 1, a0 = 0;
        lmap_cursor *c0 = f ? lmap_cursor_open(f, 0, 0, &b0, 1, 0) : NULL;
        lmap_cursor *c1 = f ? lmap_cursor_open(f, 0, 0, &b1, 1, 0) : NULL;
        lmap_cursor *c2 = f ? lmap_cursor_open(f, 1, 0, &a0, 1, 0) : NULL;
        lmap_hit h; int r1 = c1 ? (lmap_cursor_seek(c1, 0, 1000) == 0 ? lmap_cursor_next(c1, &h) : -1) : -1;
        HCHECK("overlapping pieces: a filtered cursor keyed on a0, filtered to b0, fails", f && !c0);
        HCHECK("overlapping pieces: a filtered cursor keyed on b0, filtered to a0, fails", f && !c2);
        HCHECK("overlapping pieces: a cursor keyed on a0 filtered to b1 (none of its chunks) opens, empty", c1 && r1 == 0);
        lmap_cursor_close(c0); lmap_cursor_close(c1); lmap_cursor_close(c2);
    }
    lmap_close(f);

    /* a one-run chunk whose run is not its extents is no piece: chunk 3, (30,30,5), given
     * extents of 6.  Read as stored, so the 35 reads as 30 + 5; verify refuses it. */
    led_load(&e, p0); p32(led_dira(&e, 3) + 16, 6); p32(led_dira(&e, 3) + 20, 6); led_save(&e, p1); free(e.b);
    f = lmap_open(p1);
    lmap_hit loose[] = { { 0, 0, 0, 0, 30, 0 }, { 0, 0, 30, 30, 5, 0 }, t[1], t[2] };
    HCHECK("a loose one-run chunk: read as stored, on both axes", f && reads_as(f, loose, 4));
    HCHECK("a loose one-run chunk: verify refuses it in a file with bit 2", f && lmap_verify(f) != 0);
    lmap_close(f);

    /* member lengths: 2^63 - 1 at most */
    for (int ax = 0; ax < 2; ax++) {
        led_load(&e, p0); p64(led_mem(&e, ax, 0) + 8, (uint64_t)1 << 63); led_save(&e, p1); free(e.b);
        errno = 0;
        f = lmap_open(p1);
        HCHECK(ax ? "a member of 2^63 on axis b: refused at open, EINVAL" : "a member of 2^63 on axis a: refused at open, EINVAL",
               !f && errno == EINVAL);
        lmap_close(f);
    }
    lmap_writer *w = lmap_writer_open(p1, "test");
    HCHECK("the writer refuses a member of 2^63", w && lmap_writer_add_member(w, 0, "m", (uint64_t)1 << 63) == -1 &&
           strstr(lmap_writer_error(w), "2^63 - 1") && lmap_writer_add_member(w, 0, "m", (uint64_t)INT64_MAX) == 0);
    lmap_writer_abort(w);

    /* bit 2 is valid in order a alone: with bit 0, or bits 0 and 1, the header is refused */
    {
        lmap_hit sh[] = { { 0, 0, 0, 0, 8, 0 }, { 0, 0, 50, 60, 9, 1 }, { 0, 0, 55, 0, 4, 0 } };
        for (int how = 0; how < 3; how++) {
            int ovl = how == 2;
            HCHECK("a file without pieces is written", write_raw(p0, sh, ovl ? 3 : 2, len, nm, how ? LMAP_ORDER_B : LMAP_ORDER_A, ovl) == 0);
            led_load(&e, p0); p64(e.b + 16, g64(e.b + 16) | 4); led_save(&e, p1); free(e.b);
            errno = 0;
            f = lmap_open(p1);
            if (how == 0) {
                HCHECK("bit 2 set on an order-a file of maximal runs: opens, verifies, reads the same",
                       f && lmap_has_pieces(f) && lmap_verify(f) == 0 && reads_as(f, sh, 2));
            } else
                HCHECK(how == 1 ? "bit 2 with bit 0 (order b): refused at open, EINVAL"
                                : "bit 2 with bits 0 and 1 (order b, axis-a overlap): refused at open, EINVAL", !f && errno == EINVAL);
            lmap_close(f);
        }
    }

    /* the top of the range: members of 2^63 - 1, a chain ending at the last position */
    {
        const int64_t M = INT64_MAX;
        lmap_hit tt[] = { { 0, 0, M - 60, M - 60, 30, 1 }, { 0, 0, M - 25, M - 25, 25, 0 } };
        uint64_t ta[1] = { (uint64_t)M }, tb[1] = { (uint64_t)M };
        const uint64_t *tlen[2] = { ta, tb };
        uint32_t tnm[2] = { 1, 1 };
        HCHECK("top of the range: written", write_raw(p0, tt, 2, tlen, tnm, LMAP_ORDER_A, 0) == 0);
        bad += check_file(p0, tt, 2, 10, 1, nchecks);
        led_load(&e, p0);
        uint64_t last = e.nchunks - 1;             /* (M-5, M-5, 5) */
        free(e.b);
        for (int how = 0; how < 3; how++) {
            led_load(&e, p0);
            uint8_t *x = led_dira(&e, last);
            if (how == 0) p64(x + 8, g64(x + 8) + 1);            /* a_min + a_span = 2^63 */
            if (how == 1) p64(x + 24, g64(x + 24) + 1);          /* b_min + b_span = 2^63 */
            if (how == 2) p64(x + 8, UINT64_MAX - 2);             /* wraps a u64 */
            led_save(&e, p1); free(e.b);
            f = lmap_open(p1);
            static const char *what[] = { "an extent ending at 2^63 on axis a", "an extent ending at 2^63 on axis b",
                                          "an extent wrapping 2^64 on axis a" };
            char msg[160];
            snprintf(msg, sizeof msg, "%s: the file opens, cursors keyed on either axis fail, verify refuses", what[how]);
            HCHECK(msg, f && scan_member(f, 0, 0, got, 16) < 0 && scan_member(f, 1, 0, got, 16) < 0 && lmap_verify(f) != 0);
            lmap_close(f);
        }
    }

    /* candidates that abut, same strand, but of different member pairs never link: each run
     * is alone in its chunk (chunks of one run), and every one reads as written */
    {
        lmap_hit dp[] = {
            { 0, 0, 0, 0, 10, 0 },        /* P */
            { 0, 1, 10, 10, 10, 0 },      /* continues P on both axes, but on b1 */
            { 1, 0, 10, 10, 10, 0 },      /* continues P on both axes, but from a1 */
            { 0, 0, 100, 100, 10, 1 },    /* reverse */
            { 0, 1, 110, 90, 10, 1 },     /* continues it in reverse, but on b1 */
            { 1, 1, 200, 200, 25, 0 },    /* a long run: pieces, so bit 2 is set */
        };
        uint32_t dnm[2] = { 2, 2 };
        uint64_t dl[2] = { 1000, 1000 };
        const uint64_t *dlen[2] = { dl, dl };
        HCHECK("pairs: written, a run per chunk", write_raw_with(p0, dp, 6, dlen, dnm, LMAP_ORDER_A, 0, 1, LMAP_CODEC_NONE, NULL) == 0);
        f = lmap_open(p0);
        HCHECK("abutting candidates of different member pairs, same strand: not joined, on either axis; verify passes",
               f && lmap_has_pieces(f) && reads_all(f, dp, 6) && lmap_verify(f) == 0);
        lmap_close(f);

        /* a damaged mem.a range that opens: a0's range one chunk short, a1's one longer.
         * Cursors check only their key member's range, so a cursor on a0 and the cursors on
         * axis b both succeed and disagree; a1's fails; only verify sees it all.  Cursors on
         * the two axes agree in files verify accepts (SPEC 1.2a). */
        led_load(&e, p0);
        uint8_t *m0 = led_mem(&e, 0, 0), *m1 = led_mem(&e, 0, 1);
        p32(m0 + 36, g32(m0 + 36) - 1); p32(m1 + 32, g32(m1 + 32) - 1); p32(m1 + 36, g32(m1 + 36) + 1);
        led_save(&e, p1); free(e.b);
        f = lmap_open(p1);
        long na = f ? scan_member(f, 0, 0, got, 16) : -1, nb0 = f ? scan_member(f, 1, 0, got, 16) : -1;
        long nb1 = f ? scan_member(f, 1, 1, got, 16) : -1;
        long n_a0 = 0;
        for (int i = 0; i < 6; i++) n_a0 += dp[i].a_member == 0;
        HCHECK("a shrunk mem.a range: opens; a0's cursor succeeds one run short, axis b's read every run",
               f && na == n_a0 - 1 && nb0 + nb1 == 6);
        HCHECK("... a1's cursor fails, and verify refuses the file", f && scan_member(f, 0, 1, got, 16) < 0 && lmap_verify(f) != 0);
        {
            /* filtered to b0 and b1, a0's cursor finds its chunks through their ranges, so it
             * reads the chunk its own range lost: a third view, also succeeding */
            uint32_t ob[2] = { 0, 1 };
            lmap_cursor *c = f ? lmap_cursor_open(f, 0, 0, ob, 2, 0) : NULL;
            lmap_hit h; long nf = 0;
            if (c && lmap_cursor_seek(c, 0, 1000) == 0)
                while (lmap_cursor_next(c, &h) == 1) nf++;
            HCHECK("... a0's cursor filtered to b0 and b1 succeeds, reading every a0 run", c && nf == n_a0);
            lmap_cursor_close(c);
        }
        lmap_close(f);
    }

    /* lmap_cursor_n_chunks counts the pieces' chunks; first-use decodes count as decoded */
    {
        snprintf(p0, sizeof p0, "%s/hostile.lmap", dir);
        HCHECK("rewritten", write_raw(p0, t, 3, len, nm, LMAP_ORDER_A, 0) == 0);
        f = lmap_open(p0);
        lmap_cursor *c = f ? lmap_cursor_open(f, 0, 0, NULL, 0, 0) : NULL;
        lmap_cursor_stats st0, st1;
        lmap_cursor_get_stats(c, &st0);
        lmap_hit h; long nh = 0;
        if (c && lmap_cursor_seek(c, 0, 1000) == 0) while (lmap_cursor_next(c, &h) == 1) nh++;
        lmap_cursor_get_stats(c, &st1);
        /* 7 pieces, each decoded once to find them; then only chunk 7 is opened */
        HCHECK("n_chunks counts every chunk of the key member, pieces included", c && lmap_cursor_n_chunks(c) == 8);
        HCHECK("finding the pieces decodes each of them once", st0.chunks_decoded == 7);
        HCHECK("a scan opens only the chunk that is no piece, and examines all 8", nh == 3 &&
               st1.chunks_decoded == 8 && st1.chunks_examined == 8);
        lmap_cursor_close(c);
        c = f ? lmap_cursor_open(f, 0, 0, NULL, 0, 0) : NULL;
        lmap_cursor_get_stats(c, &st0);
        HCHECK("a second cursor finds them already found", c && st0.chunks_decoded == 0);
        lmap_cursor_close(c);
        lmap_close(f);
    }
#undef HCHECK
    return bad;
}

/* Files where every chunk is a candidate, one run per chunk, and one long run (3 pieces):
 *   - 100000 that abut on axis a but not on axis b: none is decoded to find the pieces;
 *   - 200000 that continue each other on both axes, strands alternating: the worst legal
 *     case, where every candidate is placed to continue the next and so is decoded, and
 *     none links.
 * Finding the pieces sorts the directory once and decodes each candidate at most once; the
 * quadratic scan it replaced took seconds at these sizes. */
static long timing_test(const char *dir, long *nchecks) {
    long bad = 0;
    lmap_test_run_cap = 1000;
    for (int worst = 0; worst < 2; worst++) {
        const long N = worst ? 200000 : 100000;
        lmap_hit *t = malloc((size_t)(N + 1) * sizeof *t);
        for (long i = 0; i < N; i++) {
            lmap_hit h = { 0, 0, 5 * i, worst ? 5 * i : 7 * i, 5, (uint8_t)(worst ? i & 1 : 0) };
            t[i] = h;
        }
        int64_t ea = 5 * N + 10, eb = (worst ? 5 : 7) * N + 10;
        lmap_hit L = { 0, 0, ea, eb, 2500, 0 };
        t[N] = L;
        uint32_t nm[2] = { 1, 1 };
        uint64_t la[1] = { (uint64_t)(ea + 2500) }, lb[1] = { (uint64_t)(eb + 2500) };
        const uint64_t *len[2] = { la, lb };
        char path[1024];
        snprintf(path, sizeof path, "%s/candidates%d.lmap", dir, worst);
        (*nchecks)++;
        if (write_raw_with(path, t, N + 1, len, nm, LMAP_ORDER_A, 0, 1, LMAP_CODEC_NONE, NULL) != 0) {
            fprintf(stderr, "FAIL candidates: not written\n"); free(t); return bad + 1;
        }
        uint64_t want_dec = worst ? (uint64_t)N + 3 : 3;
        lmap_file *f = lmap_open(path);
        for (int K = 0; K < 2; K++) {
            struct timespec t0, t1;
            clock_gettime(CLOCK_MONOTONIC, &t0);
            lmap_cursor *c = f ? lmap_cursor_open(f, K, 0, NULL, 0, 0) : NULL;
            clock_gettime(CLOCK_MONOTONIC, &t1);
            double sec = (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec);
            lmap_cursor_stats st; lmap_cursor_get_stats(c, &st);
            long nh = 0; lmap_hit h;
            if (c && lmap_cursor_seek(c, 0, (int64_t)lmap_member_at(f, K, 0)->length) == 0)
                while (lmap_cursor_next(c, &h) == 1) nh++;
            (*nchecks)++;
            if (!c || sec > 2.0 || st.chunks_decoded != want_dec || nh != N + 1) {
                fprintf(stderr, "FAIL candidates%d, axis %c: %.3f s to find the pieces (at most 2), %llu decoded (want %llu), "
                        "%ld runs (want %ld)\n", worst, K ? 'b' : 'a', sec, (unsigned long long)st.chunks_decoded,
                        (unsigned long long)want_dec, nh, N + 1);
                bad++;
            } else
                printf("  %ld candidates%s, axis %c: pieces found in %.3f s, %llu chunks decoded\n", N + 1,
                       worst ? " (each placed to continue the next)" : "", K ? 'b' : 'a', sec, (unsigned long long)want_dec);
            lmap_cursor_close(c);
        }
        lmap_close(f);
        free(t);
    }
    return bad;
}

/* One shared file, read through a backend that can fail the runs section's reads (the
 * directory still loads, so piece finding itself fails); then threads that all use the
 * pieces first at once.  A failure must not be remembered, and every thread must see the
 * same runs as a separately opened file. */
static int fl_fd;
static int64_t fl_lo, fl_hi;
static int fl_failing;
static int64_t fl_read(void *ctx, void *buf, int64_t off, int64_t len) {
    (void)ctx;
    if (__atomic_load_n(&fl_failing, __ATOMIC_SEQ_CST) && off < fl_hi && off + len > fl_lo) return -1;
    return (int64_t)pread(fl_fd, buf, (size_t)len, (off_t)off);
}
static void fl_close(void *ctx) { (void)ctx; }
static const lmap_io_backend FLAKY = { "flaky", fl_read, fl_close };

typedef struct { lmap_file *f; pthread_barrier_t *bar; int id; uint64_t *ref; long fails; } thr_arg;

static uint64_t scan_hash(lmap_file *f, int K, uint32_t m, int *err) {
    lmap_cursor *c = lmap_cursor_open(f, K, m, NULL, 0, (m & 1) ? LMAP_CACHE_ALL : 0);
    uint64_t h = 1469598103934665603ull;
    lmap_hit x; int g = -1;
    if (c && lmap_cursor_seek(c, 0, (int64_t)lmap_member_at(f, K, m)->length) == 0)
        while ((g = lmap_cursor_next(c, &x)) == 1) {
            uint64_t v[6] = { x.a_member, x.b_member, (uint64_t)x.a, (uint64_t)x.b, (uint64_t)x.len, x.strand };
            for (int i = 0; i < 6; i++) h = (h ^ v[i]) * 1099511628211ull;
        }
    lmap_cursor_close(c);
    *err = g != 0;
    return h;
}

static void *thr_main(void *p) {
    thr_arg *a = p;
    uint32_t n0 = lmap_n_members(a->f, 0), n1 = lmap_n_members(a->f, 1), n = n0 + n1;
    pthread_barrier_wait(a->bar);
    for (uint32_t k = 0; k < n; k++) {
        uint32_t j = (k + (uint32_t)a->id) % n;
        int K = j >= n0, err;
        uint64_t h = scan_hash(a->f, K, K ? j - n0 : j, &err);
        if (err || h != a->ref[j]) a->fails++;
    }
    return NULL;
}

static long thread_tests(const char *dir, long *nchecks) {
    long bad = 0;
    char path[1024];
    snprintf(path, sizeof path, "%s/cap7.built.lmap", dir);
    lmed e; led_load(&e, path);
    fl_lo = (int64_t)led_sec(&e, "runs")->off; fl_hi = fl_lo + (int64_t)led_sec(&e, "runs")->len;
    int64_t size = (int64_t)e.n;
    free(e.b);
    lmap_file *ref = lmap_open(path);
    fl_fd = open(path, O_RDONLY);
    lmap_io *io = fl_fd >= 0 ? lmap_io_open_backend(&FLAKY, NULL, size) : NULL;
    lmap_file *f = io ? lmap_open_io(io, 1) : NULL;
    (*nchecks)++;
    if (!ref || !f) { fprintf(stderr, "FAIL threads: cannot open %s\n", path); lmap_close(ref); lmap_close(f); return 1; }
    uint32_t n0 = lmap_n_members(f, 0), n = n0 + lmap_n_members(f, 1);
    uint64_t *rh = calloc(n, sizeof *rh);
    for (uint32_t j = 0; j < n; j++) { int err; rh[j] = scan_hash(ref, j >= n0, j >= n0 ? j - n0 : j, &err); if (err) bad++; }

    /* every read of a chunk fails: piece finding fails, on every member that has pieces */
    __atomic_store_n(&fl_failing, 1, __ATOMIC_SEQ_CST);
    long opened = 0, failed_open = 0;
    for (uint32_t j = 0; j < n; j++) {
        int K = j >= n0;
        lmap_cursor *c = lmap_cursor_open(f, K, K ? j - n0 : j, NULL, 0, 0);
        if (c) opened++; else failed_open++;
        lmap_cursor_close(c);
    }
    (*nchecks)++;
    if (!failed_open) { fprintf(stderr, "FAIL threads: no piece finding failed while reads failed\n"); bad++; }
    __atomic_store_n(&fl_failing, 0, __ATOMIC_SEQ_CST);

    /* now 8 threads at once, each starting on a different member */
    enum { NT = 8 };
    pthread_t th[NT]; thr_arg ta[NT];
    pthread_barrier_t bar;
    pthread_barrier_init(&bar, NULL, NT);
    for (int i = 0; i < NT; i++) {
        ta[i].f = f; ta[i].bar = &bar; ta[i].id = i; ta[i].ref = rh; ta[i].fails = 0;
        pthread_create(&th[i], NULL, thr_main, &ta[i]);
    }
    long tf = 0;
    for (int i = 0; i < NT; i++) { pthread_join(th[i], NULL); tf += ta[i].fails; }
    pthread_barrier_destroy(&bar);
    (*nchecks)++;
    if (tf) { fprintf(stderr, "FAIL threads: %ld scans differ from a separately opened file, or failed\n", tf); bad++; }
    else printf("  threads: %ld of %u cursors failed while reads failed; then %d threads x %u members all match\n",
                failed_open, n, NT, n);
    free(rh);
    lmap_close(f); lmap_close(ref);
    close(fl_fd);
    return bad;
}

static int pieces_main(const char *dir) {
    long bad = 0, nfiles = 0, nchecks = 0;
    const int64_t caps[] = { 1, 2, 7, 64, 1000 };
    for (int ci = 0; ci < 5; ci++)
        for (int overlap = 0; overlap < 2; overlap++) {
            int64_t cap = caps[ci];
            lmap_test_run_cap = cap; lmap_test_piece_len = NULL;
            lmap_hit *t; uint64_t *len[2]; uint32_t nm[2];
            long n = gen_truth(&t, len, nm, cap, cap < 10 ? 13 : 37, overlap, cap < 10 ? 30 : 60);
            const uint64_t *clen[2] = { len[0], len[1] };
            char tag[64];
            snprintf(tag, sizeof tag, "cap%lld%s", (long long)cap, overlap ? ".ovl" : "");
            int64_t frag = cap > 2 ? cap / 2 : 1;
            bad += check_all(dir, tag, t, n, clen, nm, cap, frag, overlap, &nfiles, &nchecks);
            if (overlap) { free(t); free(len[0]); free(len[1]); continue; }   /* order b: refused above */
            /* other writers: the same runs cut elsewhere, or under another cap, read the same */
            for (piece_mode = 1; piece_mode <= 3; piece_mode++) {
                lmap_test_piece_len = test_piece;
                char path[1024];
                snprintf(path, sizeof path, "%s/%s.other%lld.lmap", dir, tag, (long long)piece_mode);
                int pieces = 0;
                for (long i = 0; i < n; i++) if (t[i].len > cap) pieces = 1;
                if (write_raw(path, t, n, clen, nm, LMAP_ORDER_A, 0) != 0) { bad++; continue; }
                bad += check_file(path, t, n, cap, pieces, &nchecks); nfiles++;
            }
            lmap_test_piece_len = NULL;
            if (cap > 2) {
                char path[1024];
                lmap_test_run_cap = cap / 3 + 1;
                snprintf(path, sizeof path, "%s/%s.cap%lld.lmap", dir, tag, (long long)lmap_test_run_cap);
                int pieces = 0;
                for (long i = 0; i < n; i++) if (t[i].len > lmap_test_run_cap) pieces = 1;
                if (write_raw(path, t, n, clen, nm, LMAP_ORDER_A, 0) != 0) bad++;
                else { bad += check_file(path, t, n, lmap_test_run_cap, pieces, &nchecks); nfiles++; }
                lmap_test_run_cap = cap;
            }
            /* coarsen (max_gap 0) reads the pieces whole and writes them as pieces again */
            for (int K = 0; K < 2; K++) {
                char in[1024], path[1024];
                snprintf(in, sizeof in, "%s/%s.built.lmap", dir, tag);
                snprintf(path, sizeof path, "%s/%s.coarsen%c.lmap", dir, tag, K ? 'b' : 'a');
                lmap_file *f = lmap_open(in);
                lmap_builder *b = f ? lmap_builder_open(path, "hal.branch", 0, NULL) : NULL;
                lmap_coarsen_stats cs; lmap_build_stats st;
                if (!b || lmap_builder_set_order(b, lmap_order(f)) || lmap_builder_copy_layout(b, f) ||
                    lmap_coarsen(f, b, K, 0, &cs) || lmap_builder_close(b, &st)) {
                    fprintf(stderr, "%s: coarsen failed\n", path); bad++; lmap_close(f); continue;
                }
                lmap_close(f);
                int pieces = 0;
                for (long i = 0; i < n; i++) if (t[i].len > cap) pieces = 1;
                if ((long)cs.runs_in != n) { fprintf(stderr, "%s: coarsen read %llu runs, want %ld\n", path, (unsigned long long)cs.runs_in, n); bad++; }
                bad += check_file(path, t, n, cap, pieces, &nchecks); nfiles++;
            }
            free(t); free(len[0]); free(len[1]);
        }
    printf("pieces (caps 1, 2, 7, 64, 1000; order a; order b and overlap refused; other writers): "
           "%ld files, %ld checks, %ld failures\n", nfiles, nchecks, bad);
    long hb = 0, hc = 0;
    hb += hostile_tests(dir, &hc);
    hb += timing_test(dir, &hc);
    hb += thread_tests(dir, &hc);
    printf("pieces in hostile files, piece-finding time, threads and I/O failure: %ld checks, %ld failures\n", hc, hb);
    return bad || hb ? 1 : 0;
}
#endif

int main(int argc, char **argv) {
    if (argc == 3 && !strcmp(argv[1], "long")) return long_main(argv[2]);
    if (argc == 3 && !strcmp(argv[1], "pieces")) {
#ifdef LMAP_TEST_RUN_CAP
        return pieces_main(argv[2]);
#else
        fprintf(stderr, "query pieces needs a test build (bin/cap/query)\n"); return 2;
#endif
    }
    if (argc != 4 && argc != 5) { fprintf(stderr,"usage: query runs.bin out.lmap nqueries [a|b] | query long DIR | query pieces DIR\n"); return 2; }
    int order = (argc == 5 && argv[4][0] == 'b') ? LMAP_ORDER_B : LMAP_ORDER_A;
    FILE *fp = fopen(argv[1],"rb"); if (!fp) { perror("runs"); return 2; }
    fseek(fp,0,SEEK_END); long sz=ftell(fp); fseek(fp,0,SEEK_SET);
    long n = sz/(long)sizeof(inrec);
    inrec *r = malloc((size_t)n*sizeof *r);
    if (fread(r,sizeof *r,(size_t)n,fp)!=(size_t)n) return 2;
    fclose(fp);
    int32_t na=0, nb=0;
    for (long i=0;i<n;i++){ if(r[i].am+1>na) na=r[i].am+1; if(r[i].bm+1>nb) nb=r[i].bm+1; }
    for (long i=0;i<n;i++) r[i].am = na-1-r[i].am;          /* remap: ids no longer in input order */

    lmap_writer *w = lmap_writer_open(argv[2], "hal2.edge");
    if (lmap_writer_set_order(w, order) != 0) { fprintf(stderr,"set_order failed\n"); return 1; }
    char nm[64];
    for (int32_t i=0;i<na;i++){ snprintf(nm,sizeof nm,"a%d",i); lmap_writer_add_member(w,0,nm,1ULL<<40); }
    for (int32_t i=0;i<nb;i++){ snprintf(nm,sizeof nm,"b%d",i); lmap_writer_add_member(w,1,nm,1ULL<<40); }
    for (long i=0;i<n;i++)
        if (lmap_writer_add_run(w,(uint32_t)r[i].am,(uint32_t)r[i].bm,r[i].a,r[i].b,r[i].len,(uint8_t)r[i].strand)) {
            fprintf(stderr,"add_run %ld failed\n",i); return 1; }
    if (lmap_writer_close(w)) { fprintf(stderr,"close failed\n"); return 1; }
    lmap_file *f = lmap_open(argv[2]);
    if (!f) { fprintf(stderr,"open failed (invariant check?)\n"); return 1; }
    if (lmap_order(f) != order) { fprintf(stderr,"order not round-tripped\n"); return 1; }

    /* index input runs by member on each axis, for the oracle */
    long *ca = calloc((size_t)na+1,sizeof *ca), *cb = calloc((size_t)nb+1,sizeof *cb);
    for (long i=0;i<n;i++){ ca[r[i].am+1]++; cb[r[i].bm+1]++; }
    for (int32_t i=0;i<na;i++) ca[i+1]+=ca[i];
    for (int32_t i=0;i<nb;i++) cb[i+1]+=cb[i];
    long *ia = malloc((size_t)n*sizeof *ia), *ib = malloc((size_t)n*sizeof *ib);
    long *fa = calloc((size_t)na,sizeof *fa), *fb = calloc((size_t)nb,sizeof *fb);
    for (long i=0;i<n;i++){ ia[ca[r[i].am]+fa[r[i].am]++]=i; ib[cb[r[i].bm]+fb[r[i].bm]++]=i; }

    const int64_t widths[] = { 1, 37, 1000, 100000, 5000000 };
    const int NW = 5;
    long nq = atol(argv[3]), fails = 0, total_hits = 0;
    double dec_sum[2][5] = {{0}}; long dec_n[2][5] = {{0}};
    long expcap = 1L << 20;
    lmap_hit *exp = malloc((size_t)expcap * sizeof *exp);

    for (long q=0; q<nq; q++) {
        long i = (long)(xr() % (uint64_t)n);
        int axis = (int)(xr() & 1);
        int wi = (int)(xr() % NW);
        int64_t c = (axis ? r[i].b : r[i].a) + (int64_t)(xr() % (uint64_t)r[i].len);
        int64_t lo = c - widths[wi], hi = c + widths[wi];
        if (lo < 0) lo = 0;
        if (q % 7 == 0) { lo = axis ? r[i].b : r[i].a; hi = lo + r[i].len; }   /* exact run */
        if (q % 11 == 0) { hi = lo; }                                        /* empty window */
        uint32_t m = (uint32_t)(axis ? r[i].bm : r[i].am);

        long ne = 0;
        long *idx = axis ? ib : ia; long *cc = axis ? cb : ca;
        for (long k = cc[m]; k < cc[m+1]; k++) {
            if (ne == expcap) { expcap *= 2; exp = realloc(exp, (size_t)expcap*sizeof *exp); }
            if (oracle(&r[idx[k]], axis, lo, hi, &exp[ne])) ne++;
        }
        qsort(exp, (size_t)ne, sizeof *exp, axis ? cmp_b : cmp_a);

        lmap_hit *got; size_t ng; lmap_query_stats st;
        int rc = axis ? lmap_query_b(f,m,lo,hi,&got,&ng,&st) : lmap_query_a(f,m,lo,hi,&got,&ng,&st);
        int ok = rc == 0 && (long)ng == ne;
        for (long k = 0; ok && k < ne; k++)
            ok = got[k].a==exp[k].a && got[k].b==exp[k].b && got[k].len==exp[k].len &&
                 got[k].strand==exp[k].strand && got[k].a_member==exp[k].a_member &&
                 got[k].b_member==exp[k].b_member;
        if (!ok) {
            if (fails < 5) fprintf(stderr,"MISMATCH q=%ld axis=%c m=%u [%lld,%lld): rc=%d got %zu want %ld\n",
                                   q, axis?'b':'a', m, (long long)lo, (long long)hi, rc, ng, ne);
            fails++;
        }
        if (hi > lo && q % 7 && q % 11) { dec_sum[axis][wi] += st.chunks_decoded; dec_n[axis][wi]++; }
        total_hits += ne;
        free(got);
    }
    printf("order %c: %ld queries, %ld hits compared, %ld mismatches\n", order ? 'b' : 'a', nq, total_hits, fails);
    printf("mean chunks decoded per query, by half-width:\n  %-9s", "");
    for (int k=0;k<NW;k++) printf("%10lld", (long long)widths[k]);
    for (int ax=0; ax<2; ax++) {
        printf("\n  axis %c   ", ax?'b':'a');
        for (int k=0;k<NW;k++) printf("%10.2f", dec_n[ax][k] ? dec_sum[ax][k]/dec_n[ax][k] : 0);
    }
    printf("\n");

    /* ---- cursor: whole runs in key order, other-axis filters, point lookups, reuse */
    long cfails = 0, chits = 0, cq = nq / 2 + 1;
    uint8_t *keep = malloc((size_t)(na > nb ? na : nb));
    uint32_t *flt = malloc((size_t)(na > nb ? na : nb) * sizeof *flt);
    lmap_hit *got = malloc((size_t)expcap * sizeof *got);
    long gotcap = expcap;
    for (long q=0; q<cq; q++) {
        long i = (long)(xr() % (uint64_t)n);
        int axis = (int)(xr() & 1), O = 1 - axis;
        uint32_t m = (uint32_t)(axis ? r[i].bm : r[i].am);
        int32_t no = O ? nb : na;
        int filtered = (int)(xr() % 3) == 0;
        uint32_t nf = 0;
        if (filtered) {                             /* keep ~half the other members, and i's */
            for (int32_t k=0;k<no;k++) { keep[k] = (uint8_t)(xr() & 1); }
            keep[O ? r[i].bm : r[i].am] = 1;
            for (int32_t k=0;k<no;k++) if (keep[k]) flt[nf++] = (uint32_t)k;
        }
        size_t budget = (size_t[]){ 0, 1u << 20, LMAP_CACHE_ALL }[xr() % 3];
        lmap_cursor *c = lmap_cursor_open(f, axis, m, filtered ? flt : NULL, nf, budget);
        if (!c) { fprintf(stderr,"cursor_open failed\n"); return 1; }
        long *idx = axis ? ib : ia; long *cc = axis ? cb : ca;
        for (int pass = 0; pass < 2; pass++) {       /* two seeks on one cursor */
            int wi = (int)(xr() % NW);
            int64_t ctr = (axis ? r[i].b : r[i].a) + (int64_t)(xr() % (uint64_t)r[i].len);
            int64_t lo = ctr - widths[wi], hi = ctr + widths[wi];
            if (lo < 0) lo = 0;
            long ne = 0;
            for (long k = cc[m]; k < cc[m+1]; k++) {
                const inrec *x = &r[idx[k]];
                int64_t s0 = axis ? x->b : x->a;
                if (s0 >= hi || s0 + x->len <= lo) continue;
                if (filtered && !keep[O ? x->bm : x->am]) continue;
                if (ne == expcap) { expcap *= 2; exp = realloc(exp, (size_t)expcap*sizeof *exp); }
                as_hit(x, &exp[ne++]);
            }
            cur_axis = axis;
            qsort(exp, (size_t)ne, sizeof *exp, cmp_cur);
            long ng = 0; int rc = lmap_cursor_seek(c, lo, hi);
            lmap_hit h;
            while (rc == 0 && (rc = lmap_cursor_next(c, &h)) == 1) {
                rc = 0;
                if (ng == gotcap) { gotcap *= 2; got = realloc(got, (size_t)gotcap*sizeof *got); }
                got[ng++] = h;
            }
            int ok = rc == 0 && ng == ne;
            for (long k = 0; ok && k < ne; k++) ok = same_hit(&got[k], &exp[k]);
            if (!ok) {
                if (cfails < 5) fprintf(stderr,"CURSOR MISMATCH q=%ld axis=%c m=%u filt=%d [%lld,%lld): got %ld want %ld\n",
                                        q, axis?'b':'a', m, filtered, (long long)lo, (long long)hi, ng, ne);
                cfails++;
            }
            chits += ne;
        }
        /* point lookups */
        for (int t = 0; t < 4; t++) {
            int64_t pos = (axis ? r[i].b : r[i].a) + (int64_t)(xr() % (uint64_t)r[i].len);
            long ne = 0;
            for (long k = cc[m]; k < cc[m+1]; k++) {
                const inrec *x = &r[idx[k]];
                int64_t s0 = axis ? x->b : x->a;
                if (pos < s0 || pos >= s0 + x->len) continue;
                if (filtered && !keep[O ? x->bm : x->am]) continue;
                as_hit(x, &exp[ne++]);
            }
            cur_axis = axis;
            qsort(exp, (size_t)ne, sizeof *exp, cmp_cur);
            int np = lmap_cursor_point(c, pos, got, (int)gotcap);
            int ok = np == ne;
            for (long k = 0; ok && k < ne; k++) ok = same_hit(&got[k], &exp[k]);
            if (!ok) {
                if (cfails < 5) fprintf(stderr,"POINT MISMATCH q=%ld axis=%c m=%u pos=%lld: got %d want %ld\n",
                                        q, axis?'b':'a', m, (long long)pos, np, ne);
                cfails++;
            }
            if (np > 0 && np > 1) {              /* a short buffer still reports the total */
                int n1 = lmap_cursor_point(c, pos, got, 1);
                if (n1 != np) { if (cfails < 5) fprintf(stderr,"POINT cap=1 returned %d, want %d\n", n1, np); cfails++; }
            }
        }
        lmap_cursor_close(c);
    }

    /* streaming full scans: every run of the member, in order, holding only what overlaps */
    long sfails = 0; size_t worst_peak = 0, worst_total = 0;
    for (int axis = 0; axis < 2; axis++) {
        uint32_t nm = lmap_n_members(f, axis);
        for (uint32_t t = 0; t < 4 && t < nm; t++) {
            uint32_t m = (uint32_t)(xr() % nm);
            long want = (axis ? cb : ca)[m+1] - (axis ? cb : ca)[m];
            lmap_cursor *c = lmap_cursor_open(f, axis, m, NULL, 0, 0);
            lmap_hit h, prev = {0}; long ng = 0; int rc = lmap_cursor_seek(c, 0, (int64_t)1 << 40), ordered = 1;
            while (rc == 0 && (rc = lmap_cursor_next(c, &h)) == 1) {
                rc = 0;
                cur_axis = axis;
                if (ng && cmp_cur(&prev, &h) > 0) ordered = 0;
                prev = h; ng++;
            }
            lmap_cursor_stats cs; lmap_cursor_get_stats(c, &cs);
            if (rc != 0 || ng != want || !ordered || cs.cached_bytes != 0) {
                fprintf(stderr,"SCAN axis=%c m=%u: rc=%d got %ld want %ld ordered=%d cached_after=%zu\n",
                        axis?'b':'a', m, rc, ng, want, ordered, cs.cached_bytes);
                sfails++;
            }
            if (cs.peak_cached_bytes > worst_peak) { worst_peak = cs.peak_cached_bytes; worst_total = (size_t)want * 32; }
            lmap_cursor_close(c);
        }
    }
    printf("cursor: %ld windows+points checked (%ld hits), %ld mismatches; 8 streaming scans, %ld failures; "
           "largest scan peak cache %zu bytes for %zu bytes of runs\n",
           cq, chits, cfails, sfails, worst_peak, worst_total);
    fails += cfails + sfails;
    free(got); free(keep); free(flt);
    lmap_close(f);
    free(exp); free(ia); free(ib); free(fa); free(fb); free(ca); free(cb); free(r);
    return fails ? 1 : 0;
}
