/* sections -- application sections, member-name prefix ranges, errno from a failed open,
 * and the writer's reasons. */
#include "../src/lmap_file.h"
#include "../src/lmap_io.h"
#include <errno.h>
#include <zlib.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* lmap_chain's scan without its early break, as lmap_chain_full: "chaining" compares the
 * two on random spans */
#define LMAP_CHAIN_FULL_SCAN
#define lmap_chain lmap_chain_full
#define lmap_chain_select lmap_chain_select_full
#include "../src/lmap_chain.c"
#undef lmap_chain
#undef lmap_chain_select
#undef LMAP_CHAIN_FULL_SCAN

static int fails = 0;

/* a fixed-seed generator, so a failure is reproducible */
static uint64_t rng_state = 88172645463325252ull;
static uint64_t rng(void) {
    rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17;
    return rng_state;
}
static int64_t rnd(int64_t n) { return (int64_t)(rng() % (uint64_t)n); }
#define CHECK(what, cond) do { if (!(cond)) { printf("  FAIL %s\n", what); fails++; } \
                               else printf("  ok   %s\n", what); } while (0)

/* a source whose reads fail with EIO, or succeed from a buffer */
static const uint8_t *io_data; static int64_t io_len; static int io_fail;
static int64_t io_read(void *ctx, void *buf, int64_t off, int64_t len) {
    (void)ctx;
    if (io_fail) { errno = EIO; return -1; }
    if (off >= io_len) return 0;
    if (len > io_len - off) len = io_len - off;
    memcpy(buf, io_data + off, (size_t)len);
    return len;
}
static void io_close(void *ctx) { (void)ctx; }
static const lmap_io_backend FAILING = { "failing", io_read, io_close };

static void put_file(const char *path, const uint8_t *b, long n) {
    FILE *fp = fopen(path, "wb"); fwrite(b, 1, (size_t)n, fp); fclose(fp);
}
static void fix_header_crc(uint8_t *b, long sz) {
    uint32_t c = (uint32_t)crc32(0L, b, 64);
    for (int k = 0; k < 4; k++) b[sz - 32 + 20 + k] = (uint8_t)(c >> (8 * k));
}

int main(int argc, char **argv) {
    const char *path = argc > 1 ? argv[1] : "/tmp/lmap_sections_test.lmap";
    lmap_writer *w = lmap_writer_open(path, "test");
    const char *names[] = { "g2.x", "g1.chr2", "g10.chrA", "g1.chr1", "h.y" };
    for (int i = 0; i < 5; i++) lmap_writer_add_member(w, 0, names[i], 1000);
    lmap_writer_add_member(w, 1, "column", 100000);
    for (int i = 0; i < 5; i++) lmap_writer_add_run(w, i, 0, 10, 100 * i, 5, 0);

    const char meta[] = "T\t100000\nmax_gap\t0\n";
    uint8_t bin[300]; for (int i = 0; i < 300; i++) bin[i] = (uint8_t)(i * 7);
    printf("writer:\n");
    CHECK("adds a text section",           lmap_writer_add_section(w, "x.tui.meta", meta, strlen(meta)) == 0);
    CHECK("adds a binary section",         lmap_writer_add_section(w, "x.tui.anchor", bin, sizeof bin) == 0);
    CHECK("adds an empty section",         lmap_writer_add_section(w, "x.empty", NULL, 0) == 0);
    CHECK("refuses a duplicate id",        lmap_writer_add_section(w, "x.tui.meta", "z", 1) != 0);
    CHECK("refuses an id outside x.*",     lmap_writer_add_section(w, "dir.a", "z", 1) != 0);
    CHECK("closes",                        lmap_writer_close(w) == 0);

    lmap_file *f = lmap_open(path);
    printf("reader:\n");
    CHECK("opens", f != NULL);
    if (!f) return 1;
    uint8_t *p; size_t n;
    CHECK("reads the text section back",   lmap_read_section(f, "x.tui.meta", &p, &n) == 0 &&
                                           n == strlen(meta) && !memcmp(p, meta, n));
    if (n == strlen(meta)) free(p);
    CHECK("reads the binary section back", lmap_read_section(f, "x.tui.anchor", &p, &n) == 0 &&
                                           n == sizeof bin && !memcmp(p, bin, n));
    free(p);
    CHECK("reads the empty section",       lmap_read_section(f, "x.empty", &p, &n) == 0 && n == 0);
    free(p);
    CHECK("reports an absent section",     lmap_read_section(f, "x.nope", &p, &n) == 1);

    uint32_t r0, cnt;
    CHECK("prefix g1. = g1.chr1, g1.chr2 only (not g10.*)",
          lmap_member_prefix(f, 0, "g1.", &r0, &cnt) == 0 && cnt == 2 &&
          !strcmp(lmap_member_at(f, 0, lmap_member_by_rank(f, 0, r0))->name, "g1.chr1") &&
          !strcmp(lmap_member_at(f, 0, lmap_member_by_rank(f, 0, r0 + 1))->name, "g1.chr2"));
    CHECK("prefix g10. = g10.chrA",
          lmap_member_prefix(f, 0, "g10.", &r0, &cnt) == 0 && cnt == 1 &&
          !strcmp(lmap_member_at(f, 0, lmap_member_by_rank(f, 0, r0))->name, "g10.chrA"));
    CHECK("absent prefix gives an empty range", lmap_member_prefix(f, 0, "zz.", &r0, &cnt) == 0 && cnt == 0);
    CHECK("empty prefix covers every member",   lmap_member_prefix(f, 0, "", &r0, &cnt) == 0 && r0 == 0 && cnt == 5);
    CHECK("out-of-range rank refused",          lmap_member_by_rank(f, 0, 5) == -1);
    lmap_close(f);

    /* corrupt one byte inside the binary section: the section must fail its checksum */
    FILE *fp = fopen(path, "r+b");
    fseek(fp, 0, SEEK_END); long sz = ftell(fp); rewind(fp);
    uint8_t *all = malloc((size_t)sz);
    if (fread(all, 1, (size_t)sz, fp) != (size_t)sz) return 1;
    uint8_t *hit = memmem(all, (size_t)sz, bin, sizeof bin);
    if (hit) { hit[150] ^= 0xFF; rewind(fp); fwrite(all, 1, (size_t)sz, fp); }
    fclose(fp); free(all);
    f = lmap_open(path);
    printf("corruption:\n");
    CHECK("file with a corrupt app section still opens (loaded lazily)", f != NULL);
    CHECK("the corrupt section fails its checksum on read",
          f && hit && lmap_read_section(f, "x.tui.anchor", &p, &n) == -1);
    CHECK("an intact section still reads", f && lmap_read_section(f, "x.tui.meta", &p, &n) == 0);
    if (f) { free(p); lmap_close(f); }

    /* writer contract: runs must lie inside both members and not overlap on axis a */
    printf("run contract:\n");
    w = lmap_writer_open(path, "test");
    lmap_writer_add_member(w, 0, "s", 100);
    lmap_writer_add_member(w, 1, "column", 1000);
    CHECK("refuses a run past the axis-a member end", lmap_writer_add_run(w, 0, 0, 95, 0, 10, 0) != 0);
    CHECK("refuses a run past the axis-b member end", lmap_writer_add_run(w, 0, 0, 0, 995, 10, 1) != 0);
    CHECK("accepts a run ending exactly at both ends", lmap_writer_add_run(w, 0, 0, 90, 990, 10, 0) == 0);
    CHECK("refuses a run overlapping the last on axis a", lmap_writer_add_run(w, 0, 0, 95, 0, 1, 0) != 0);
    lmap_writer_abort(w);

    /* A_OVERLAP: axis a may overlap, order b only */
    printf("axis-a overlap:\n");
    w = lmap_writer_open(path, "test");
    CHECK("refused under order a",  lmap_writer_set_a_overlap(w) != 0);
    lmap_writer_set_order(w, LMAP_ORDER_B);
    CHECK("accepted under order b", lmap_writer_set_a_overlap(w) == 0);
    CHECK("order a is then refused", lmap_writer_set_order(w, LMAP_ORDER_A) != 0);
    lmap_writer_add_member(w, 0, "s", 100);
    lmap_writer_add_member(w, 1, "column", 1000);
    CHECK("an overlapping run is accepted",
          lmap_writer_add_run(w, 0, 0, 10, 500, 20, 0) == 0 &&
          lmap_writer_add_run(w, 0, 0, 15, 100, 10, 1) == 0 &&
          lmap_writer_add_run(w, 0, 0,  5, 800, 3, 0) == 0);
    CHECK("closes", lmap_writer_close(w) == 0);
    f = lmap_open(path);
    CHECK("reopens and reports the overlap", f && lmap_a_overlap(f) == 1);
    lmap_hit *hh = NULL; size_t hn = 0;
    CHECK("query_a returns every overlapping run, sorted by (a, b)",
          f && lmap_query_a(f, 0, 0, 100, &hh, &hn, NULL) == 0 && hn == 3 &&
          hh[0].a == 5 && hh[1].a == 10 && hh[1].b == 500 && hh[2].a == 15 && hh[2].strand == 1);
    free(hh);
    CHECK("query_a at a doubly-covered base returns both",
          f && lmap_query_a(f, 0, 17, 18, &hh, &hn, NULL) == 0 && hn == 2 &&
          hh[0].b == 107 && hh[1].b == 507);   /* tie on a: by b */
    free(hh);
    if (f) lmap_close(f);

    printf("names:\n");
    remove(path);
    w = lmap_writer_open(path, "test");
    lmap_writer_add_member(w, 0, "dup", 10); lmap_writer_add_member(w, 0, "dup", 10);
    lmap_writer_add_member(w, 1, "column", 100);
    CHECK("refuses duplicate member names at close", lmap_writer_close(w) != 0);
    { FILE *t = fopen(path, "rb"); char pp[4096]; snprintf(pp, sizeof pp, "%s.partial", path);
      FILE *q = fopen(pp, "rb");
      CHECK("a failed close leaves neither the file nor a partial", !t && !q);
      if (t) fclose(t);
      if (q) fclose(q); }

    printf("builder:\n");
    {
        lmap_builder *bd = lmap_builder_open(path, "test", 0, NULL);
        lmap_builder_add_member(bd, 0, "s", 100);
        lmap_builder_add_member(bd, 1, "t", 100);
        CHECK("refuses a run on an undeclared member", lmap_builder_add_run(bd, 0, 5, 0, 0, 10, 0) != 0 &&
              strstr(lmap_builder_error(bd), "not declared") != NULL);
        lmap_builder_abort(bd);
        bd = lmap_builder_open(path, "test", 0, NULL);
        lmap_builder_add_member(bd, 0, "s", 100);
        lmap_builder_add_member(bd, 1, "t", 100);
        CHECK("refuses a run past a member end", lmap_builder_add_run(bd, 0, 0, 95, 0, 10, 0) != 0 &&
              strstr(lmap_builder_error(bd), "outside") != NULL);
        lmap_builder_abort(bd);
        bd = lmap_builder_open(path, "test", 0, NULL);
        lmap_builder_add_member(bd, 0, "s", 100);
        lmap_builder_add_member(bd, 1, "t", 100);
        /* one stretch in pieces, out of order, with a duplicate: one canonical run */
        lmap_builder_add_run(bd, 0, 0, 20, 30, 5, 0);
        lmap_builder_add_run(bd, 0, 0, 10, 20, 10, 0);
        lmap_builder_add_run(bd, 0, 0, 12, 22, 3, 0);
        lmap_builder_add_run(bd, 0, 0, 50, 40, 5, 1);     /* reverse: 50..55 <-> 44..40 */
        lmap_builder_add_run(bd, 0, 0, 55, 35, 5, 1);     /* continues it: 55..60 <-> 39..35 */
        lmap_build_stats bs;
        CHECK("closes", lmap_builder_close(bd, &bs) == 0 && bs.error[0] == 0);
        CHECK("5 pieces -> 2 maximal runs, order a", bs.input_runs == 5 && bs.runs == 2 && bs.order == LMAP_ORDER_A);
        f = lmap_open(path);
        lmap_hit *hh; size_t hn;
        CHECK("the runs are [10,25)->[20,35) and [50,60)->[35,45) reversed",
              f && lmap_query_a(f, 0, 0, 100, &hh, &hn, NULL) == 0 && hn == 2 &&
              hh[0].a == 10 && hh[0].b == 20 && hh[0].len == 15 && hh[0].strand == 0 &&
              hh[1].a == 50 && hh[1].b == 35 && hh[1].len == 10 && hh[1].strand == 1);
        free(hh); lmap_close(f);
        bd = lmap_builder_open(path, "test", 0, NULL);
        lmap_builder_add_member(bd, 0, "s", 100);
        lmap_builder_add_member(bd, 1, "t", 100);
        lmap_builder_add_run(bd, 0, 0, 10, 20, 10, 0);
        lmap_builder_add_run(bd, 0, 0, 15, 60, 10, 0);
        CHECK("axis-a overlap fails close unless allowed, with a reason",
              lmap_builder_close(bd, &bs) != 0 && bs.overlapping_runs == 1 && strstr(bs.error, "overlap"));
        bd = lmap_builder_open(path, "test", 0, NULL);
        lmap_builder_add_member(bd, 0, "s", 100);
        lmap_builder_add_member(bd, 1, "t", 100);
        lmap_builder_allow_overlap(bd, 1);
        lmap_builder_add_run(bd, 0, 0, 10, 20, 10, 0);
        lmap_builder_add_run(bd, 0, 0, 15, 60, 10, 0);
        CHECK("allowed: written in order b with the overlap flag",
              lmap_builder_close(bd, &bs) == 0 && bs.order == LMAP_ORDER_B &&
              (f = lmap_open(path)) != NULL && lmap_a_overlap(f) == 1);
        if (f) lmap_close(f);
    }

    printf("builder, pre-sorted:\n");
    {
        lmap_build_stats bs;
        lmap_builder *bd = lmap_builder_open(path, "test", 0, NULL);
        lmap_builder_add_member(bd, 0, "s", 100); lmap_builder_add_member(bd, 0, "u", 100);
        lmap_builder_add_member(bd, 1, "t", 1000);
        CHECK("switches to pre-sorted before the first run", lmap_builder_set_presorted(bd, 1) == 0);
        lmap_builder_add_run(bd, 0, 0, 0, 100, 10, 0);
        lmap_builder_add_run(bd, 0, 0, 10, 110, 5, 0);   /* continues: merged */
        lmap_builder_add_run(bd, 0, 0, 20, 500, 5, 1);
        lmap_builder_add_run(bd, 1, 0, 0, 0, 5, 0);
        CHECK("closes; the continuation is merged", lmap_builder_close(bd, &bs) == 0 &&
              bs.input_runs == 4 && bs.runs == 3 && bs.order == LMAP_ORDER_A);
        f = lmap_open(path);
        lmap_hit *hh; size_t hn;
        CHECK("reads back", f && lmap_query_a(f, 0, 0, 100, &hh, &hn, NULL) == 0 && hn == 2 &&
              hh[0].len == 15 && hh[1].strand == 1);
        free(hh); if (f) lmap_close(f);

        bd = lmap_builder_open(path, "test", 0, NULL);
        lmap_builder_add_member(bd, 0, "s", 100); lmap_builder_add_member(bd, 0, "u", 100);
        lmap_builder_add_member(bd, 1, "t", 1000);
        lmap_builder_set_presorted(bd, 1);
        lmap_builder_add_run(bd, 0, 0, 0, 100, 10, 0);
        lmap_builder_add_run(bd, 1, 0, 0, 0, 5, 0);
        CHECK("refuses a member revisited", lmap_builder_add_run(bd, 0, 0, 50, 300, 5, 0) != 0 &&
              strstr(lmap_builder_error(bd), "contiguous"));
        lmap_builder_abort(bd);

        bd = lmap_builder_open(path, "test", 0, NULL);
        lmap_builder_add_member(bd, 0, "s", 100); lmap_builder_add_member(bd, 1, "t", 1000);
        lmap_builder_set_presorted(bd, 1);
        lmap_builder_add_run(bd, 0, 0, 20, 100, 10, 0);
        CHECK("refuses a run going backwards", lmap_builder_add_run(bd, 0, 0, 5, 300, 5, 0) != 0 &&
              strstr(lmap_builder_error(bd), "backwards"));
        lmap_builder_abort(bd);

        bd = lmap_builder_open(path, "test", 0, NULL);
        lmap_builder_add_member(bd, 0, "s", 100); lmap_builder_add_member(bd, 1, "t", 1000);
        lmap_builder_set_presorted(bd, 1);
        lmap_builder_allow_overlap(bd, 1);
        lmap_builder_add_run(bd, 0, 0, 20, 100, 10, 0);
        lmap_builder_add_run(bd, 0, 0, 25, 300, 10, 0);
        CHECK("overlap allowed: order b, flag set, overlap counted",
              lmap_builder_close(bd, &bs) == 0 && bs.order == LMAP_ORDER_B && bs.overlapping_runs == 1 &&
              (f = lmap_open(path)) != NULL && lmap_a_overlap(f) == 1);
        if (f) lmap_close(f);
    }

    printf("chaining:\n");
    {
        /* three collinear forward spans, one far off (beyond max_gap), one on the other
         * strand, and a paralog of the first two (same q, elsewhere on t) */
        lmap_span sp[6] = {
            { 0, 0,   0, 100, 1000, 1100, 0, 100 },   /* gaps of 20 + 20: cost 40 < 100 */
            { 0, 0, 120, 220, 1120, 1220, 0, 100 },
            { 0, 0, 240, 340, 1240, 1340, 0, 100 },
            { 0, 0, 900000, 900100, 1400, 1500, 0, 100 },
            { 0, 0, 500, 600, 5000, 5100, 1, 100 },
            { 0, 0,  20, 180, 8000, 8160, 0, 160 },
        };
        lmap_chain_params cp = { 0, 1, 10000 };
        int64_t cid[6]; lmap_chain_info *ci; size_t nci;
        CHECK("chains", lmap_chain(sp, 6, &cp, cid, &ci, &nci) == 0);
        CHECK("the collinear three form one chain", cid[0] == cid[1] && cid[1] == cid[2]);
        CHECK("a span past max_gap, the other strand and the paralog stand apart",
              cid[3] != cid[0] && cid[4] != cid[0] && cid[5] != cid[0] && cid[3] != cid[4]);
        CHECK("best chain first, scored 300 - gaps (20+20 + 20+20)", nci == 4 && ci[0].id == cid[0] && ci[0].score == 300 - 80 &&
              ci[0].n_spans == 3 && ci[0].bp == 300);
        uint8_t keep[8] = {0};
        CHECK("select", lmap_chain_select(sp, 6, cid, ci, nci, 0.0, 0, keep, sizeof keep) == 0);
        CHECK("strict: the paralog (q 20-180 inside the kept chain) drops, the rest stay",
              keep[cid[0]] && !keep[cid[5]] && keep[cid[3]] && keep[cid[4]]);
        memset(keep, 0, sizeof keep);
        lmap_chain_select(sp, 6, cid, ci, nci, 1.0, 0, keep, sizeof keep);
        CHECK("overlap_frac 1 keeps everything", keep[cid[0]] && keep[cid[5]] && keep[cid[3]] && keep[cid[4]]);
        int64_t cid2[6]; lmap_chain_info *ci2; size_t nci2;
        lmap_span rev[6]; for (int i = 0; i < 6; i++) rev[i] = sp[5 - i];
        lmap_chain(rev, 6, &cp, cid2, &ci2, &nci2);
        int same = 1; for (int i = 0; i < 6; i++) same &= cid2[5 - i] == cid[i];
        CHECK("chain ids do not depend on input order", same);
        free(ci); free(ci2);

        /* the early break against the full scan: random spans, crowded so that gaps,
         * overlaps and ties are common, under parameters of every sign the break tests
         * (chain_extend < 0 and 0, chain_open < 0, max_gap 0); scores of length or random,
         * zero and negative included */
        const lmap_chain_params ps[] = { LMAP_CHAIN_PARAMS_DEFAULT, { 0, 1, 40 }, { 7, 2, 500 }, { -20, 1, 1000 },
                                         { 0, 0, 1000 }, { 30, 0, 1000 }, { 5, -1, 1000 }, { 0, 1, 0 } };
        enum { TRIALS = 300, MAXN = 400 };
        lmap_span *rs = malloc(MAXN * sizeof *rs);
        int64_t *ca = malloc(MAXN * sizeof *ca), *cb = malloc(MAXN * sizeof *cb);
        int differ = 0, linked = 0;
        for (size_t k = 0; k < sizeof ps / sizeof ps[0]; k++)
            for (int t = 0; t < TRIALS; t++) {
                size_t n = 1 + (size_t)rnd(MAXN);
                int64_t span = 200 + rnd(4000), qs = 0, ts = 0;
                for (size_t i = 0; i < n; i++) {
                    lmap_span *x = &rs[i];
                    int64_t len = 1 + rnd(60);
                    if (i == 0 || rnd(4) == 0) {   /* a new series, or a stray span */
                        qs = rnd(span); ts = rnd(span);
                        x->q_member = (uint32_t)rnd(2); x->t_member = (uint32_t)rnd(3); x->strand = (uint8_t)rnd(2);
                    } else {                       /* the last one's series, past it on both by a gap */
                        *x = rs[i - 1];            /* (on the reverse strand, q runs down) */
                        int64_t qg = rnd(3) == 0 ? rnd(200) : rnd(25);
                        qs = x->strand ? x->q_start - qg - len : x->q_end + qg;
                        ts = x->t_end + (rnd(3) == 0 ? rnd(200) : rnd(25));
                    }
                    x->q_start = qs; x->q_end = qs + len;
                    x->t_start = ts; x->t_end = ts + len + (rnd(4) == 0 ? rnd(9) - 4 : 0);
                    if (x->t_end <= x->t_start) x->t_end = x->t_start + 1;
                    x->score = rnd(5) == 0 ? rnd(140) - 20 : len;
                }
                lmap_chain_info *ia = NULL, *ib = NULL; size_t na = 0, nb = 0;
                int ra = lmap_chain(rs, n, &ps[k], ca, &ia, &na), rb = lmap_chain_full(rs, n, &ps[k], cb, &ib, &nb);
                int ok = ra == 0 && rb == 0 && na == nb && memcmp(ca, cb, n * sizeof *ca) == 0;
                for (size_t i = 0; ok && i < na; i++)
                    ok = ia[i].id == ib[i].id && ia[i].score == ib[i].score && ia[i].bp == ib[i].bp && ia[i].n_spans == ib[i].n_spans;
                differ += !ok;
                linked += ok && na < n;
                free(ia); free(ib);
            }
        printf("  (%d of %d random sets with a chain of two or more)\n", linked, (int)(TRIALS * (sizeof ps / sizeof ps[0])));
        CHECK("the early break changes nothing: chain ids and chains as the full scan's, 2400 random sets", differ == 0);
        free(rs); free(ca); free(cb);
    }

    /* metadata and groups */
    printf("metadata and groups:\n");
    w = lmap_writer_open(path, "test");
    CHECK("sets a key",                     lmap_writer_set_meta(w, "tui.format", "0.4") == 0);
    CHECK("replaces a key",                 lmap_writer_set_meta(w, "tui.format", "0.5") == 0);
    CHECK("keeps tabs and newlines in values", lmap_writer_set_meta(w, "axis.a", "seq\tuence\nx") == 0);
    CHECK("refuses an empty key",           lmap_writer_set_meta(w, "", "v") != 0);
    lmap_writer_set_meta(w, "axis.b", "column");
    const char *seqs[] = { "gB.chr2", "gA.chr1", "gB.chr1", "loose", "gA.chr10" };
    const uint64_t lens[] = { 200, 100, 300, 50, 400 };
    for (int i = 0; i < 5; i++) lmap_writer_add_member(w, 0, seqs[i], lens[i]);
    lmap_writer_add_member(w, 1, "column", 100000);
    int32_t gB = lmap_writer_add_group(w, 0, "gB"), gA = lmap_writer_add_group(w, 0, "gA");
    CHECK("groups get ids in declaration order", gB == 0 && gA == 1);
    CHECK("refuses a duplicate group name", lmap_writer_add_group(w, 0, "gA") < 0);
    CHECK("refuses a member id out of range", lmap_writer_set_member_group(w, 0, 9, 0) != 0);
    CHECK("refuses a group id out of range",  lmap_writer_set_member_group(w, 0, 0, 7) != 0);
    lmap_writer_set_member_group(w, 0, 0, (uint32_t)gB); lmap_writer_set_member_group(w, 0, 2, (uint32_t)gB);
    lmap_writer_set_member_group(w, 0, 1, (uint32_t)gA); lmap_writer_set_member_group(w, 0, 4, (uint32_t)gA);
    for (int i = 0; i < 5; i++) lmap_writer_add_run(w, (uint32_t)i, 0, 0, 1000 * i, 10, 0);
    CHECK("closes", lmap_writer_close(w) == 0);
    f = lmap_open(path);
    CHECK("reopens", f != NULL);
    if (!f) return 1;
    CHECK("reads a key back (latest value)", lmap_meta_get(f, "tui.format") && !strcmp(lmap_meta_get(f, "tui.format"), "0.5"));
    CHECK("value keeps tab and newline", lmap_meta_get(f, "axis.a") && !strcmp(lmap_meta_get(f, "axis.a"), "seq\tuence\nx"));
    CHECK("absent key is NULL", lmap_meta_get(f, "nope") == NULL);
    const char *k0, *k2;
    CHECK("enumerates 3 keys in key order", lmap_meta_count(f) == 3 && lmap_meta_at(f, 0, &k0, NULL) == 0 &&
          lmap_meta_at(f, 2, &k2, NULL) == 0 && !strcmp(k0, "axis.a") && !strcmp(k2, "tui.format"));
    CHECK("2 groups on axis a, none on b", lmap_n_groups(f, 0) == 2 && lmap_n_groups(f, 1) == 0);
    CHECK("group names and lookup", !strcmp(lmap_group_name(f, 0, 0), "gB") && lmap_group_by_name(f, 0, "gA") == 1 &&
          lmap_group_by_name(f, 0, "gC") == -1);
    const uint32_t *mm; uint32_t nmm; uint64_t tl;
    CHECK("members in name order, with total length",
          lmap_group_members(f, 0, 1, &mm, &nmm, &tl) == 0 && nmm == 2 && tl == 500 &&
          !strcmp(lmap_member_at(f, 0, mm[0])->name, "gA.chr1") && !strcmp(lmap_member_at(f, 0, mm[1])->name, "gA.chr10"));
    CHECK("member -> group, and -1 for none",
          lmap_member_group(f, 0, (uint32_t)lmap_member_by_name(f, 0, "gB.chr1")) == 0 &&
          lmap_member_group(f, 0, (uint32_t)lmap_member_by_name(f, 0, "loose")) == -1);
    lmap_cursor *gc = lmap_cursor_open(f, 1, 0, mm, nmm, 0);
    lmap_hit gh; int ngh = 0; int only_a = 1;
    lmap_cursor_seek(gc, 0, 100000);
    while (lmap_cursor_next(gc, &gh) == 1) { ngh++; if (lmap_member_group(f, 0, gh.a_member) != 1) only_a = 0; }
    CHECK("a cursor restricted to a group sees only its members", ngh == 2 && only_a);
    lmap_cursor_close(gc);
    lmap_close(f);

    /* errno from a failed open: ENOTSUP only for a newer writer's file (a later major, or a
     * feature bit this reader does not know, its header CRC fixed), EINVAL for damage */
    printf("open errors:\n");
    {
        FILE *fp = fopen(path, "rb");
        fseek(fp, 0, SEEK_END); long sz = ftell(fp); fseek(fp, 0, SEEK_SET);
        uint8_t *orig = malloc((size_t)sz);
        CHECK("reads the file", fread(orig, 1, (size_t)sz, fp) == (size_t)sz);
        fclose(fp);
        uint8_t *b = malloc((size_t)sz);
        /* how: 0 feature bit 3, 1 major 4, 2 major 2, 3 bit 3 without fixing the CRC, 4 magic */
        const char *what[] = { "an unknown feature bit (CRC fixed): ENOTSUP", "major 4: ENOTSUP",
                               "major 2: EINVAL", "an unknown feature bit, CRC not fixed (damage): EINVAL",
                               "a damaged magic: EINVAL" };
        const int want[] = { ENOTSUP, ENOTSUP, EINVAL, EINVAL, EINVAL };
        for (int how = 0; how < 5; how++) {
            memcpy(b, orig, (size_t)sz);
            if (how == 0 || how == 3) b[16] |= 8;
            if (how == 1) b[8] = 4;
            if (how == 2) b[8] = 2;
            if (how == 4) b[1] ^= 0x20;
            if (how <= 2) {
                uint32_t c = (uint32_t)crc32(0L, b, 64);
                for (int k = 0; k < 4; k++) b[sz - 32 + 20 + k] = (uint8_t)(c >> (8 * k));
            }
            fp = fopen(path, "wb"); fwrite(b, 1, (size_t)sz, fp); fclose(fp);
            errno = 0;
            lmap_file *g = lmap_open(path);
            CHECK(what[how], !g && errno == want[how]);
            lmap_close(g);
        }
        fp = fopen(path, "wb"); fwrite(orig, 1, (size_t)sz, fp); fclose(fp);
        errno = 0;
        f = lmap_open(path);
        CHECK("control: the file as written opens", f != NULL);
        lmap_close(f);
        CHECK("a missing file: ENOENT", !lmap_open("/nonexistent/liftmap/file") && errno == ENOENT);

        /* a damaged major against a genuine later one: the header CRC decides, when there
         * is a version-3 trailer to hold it */
        memcpy(b, orig, (size_t)sz); b[8] ^= 0x80;                      /* one flipped bit */
        put_file(path, b, sz); errno = 0; f = lmap_open(path);
        CHECK("one flipped bit in the major, CRC not fixed (damage): EINVAL", !f && errno == EINVAL);
        lmap_close(f);
        memcpy(b, orig, (size_t)sz); b[8] = 4; memset(b + sz - 8, 0, 8);   /* no version-3 trailer */
        put_file(path, b, sz); errno = 0; f = lmap_open(path);
        CHECK("major 4 with no version-3 trailer (a later layout): ENOTSUP", !f && errno == ENOTSUP);
        lmap_close(f);
        put_file(path, b, 64); errno = 0; f = lmap_open(path);
        CHECK("major 4, the header alone: ENOTSUP", !f && errno == ENOTSUP);
        lmap_close(f);
        memcpy(b, orig, (size_t)sz); memset(b + sz - 8, 0, 8);
        put_file(path, b, sz); errno = 0; f = lmap_open(path);
        CHECK("major 3 with a damaged trailer: EINVAL", !f && errno == EINVAL);
        lmap_close(f);
        put_file(path, orig, 40); errno = 0; f = lmap_open(path);
        CHECK("a truncated header: EINVAL", !f && errno == EINVAL);
        lmap_close(f);
        /* bit 2 (pieces) is order a's alone (SPEC 1.2a): with bit 0 it is invalid, not newer */
        for (int how = 0; how < 2; how++) {
            memcpy(b, orig, (size_t)sz); b[16] |= how ? (1 | 2 | 4) : (1 | 4);
            fix_header_crc(b, sz);
            put_file(path, b, sz); errno = 0; f = lmap_open(path);
            CHECK(how ? "bits 0, 1 and 2 (CRC fixed): EINVAL, invalid, not newer" : "bits 0 and 2 (CRC fixed): EINVAL, invalid, not newer",
                  !f && errno == EINVAL);
            lmap_close(f);
        }
        /* an I/O failure is reported as itself */
        io_data = orig; io_len = sz; io_fail = 1;
        lmap_io *io = lmap_io_open_backend(&FAILING, NULL, sz);
        errno = 0; f = io ? lmap_open_io(io, 1) : NULL;
        CHECK("a read that fails at open: EIO", io && !f && errno == EIO);
        lmap_close(f);
        io_fail = 0;
        io = lmap_io_open_backend(&FAILING, NULL, sz);
        f = io ? lmap_open_io(io, 1) : NULL;
        CHECK("control: the same source, reading, opens", f != NULL);
        lmap_close(f);
        put_file(path, orig, sz);
        free(orig); free(b);
    }

    /* the writer says why a call failed, and the reason is always the latest call's */
    printf("writer reasons:\n");
    w = lmap_writer_open(path, "test");
    CHECK("no reason before a failure", !strcmp(lmap_writer_error(w), ""));
    CHECK("an ordinary member is added", lmap_writer_add_member(w, 0, "m", 10) == 0);
    CHECK("a section id outside x.* is refused, saying so",
          lmap_writer_add_section(w, "y.z", "z", 1) != 0 && strstr(lmap_writer_error(w), "x."));
    CHECK("a call that succeeds clears the reason",
          lmap_writer_add_member(w, 1, "n", 1000) == 0 && !strcmp(lmap_writer_error(w), ""));
    CHECK("the section refused again", lmap_writer_add_section(w, "y.z", "z", 1) != 0);
    CHECK("a run past the end of its member: refused with its own reason, not the section's",
          lmap_writer_add_run(w, 0, 0, 5, 0, 6, 0) != 0 && strstr(lmap_writer_error(w), "past the end") &&
          !strstr(lmap_writer_error(w), "x."));
    CHECK("a member of 2^63: refused with its own reason",
          lmap_writer_add_member(w, 0, "big", (uint64_t)1 << 63) != 0 && strstr(lmap_writer_error(w), "2^63 - 1"));
    CHECK("a second group of one name: refused with its own reason",
          lmap_writer_add_group(w, 0, "g") == 0 && lmap_writer_add_group(w, 0, "g") != 0 &&
          strstr(lmap_writer_error(w), "second group"));
    CHECK("a run in order: written", lmap_writer_add_run(w, 0, 0, 5, 0, 5, 0) == 0 && !strcmp(lmap_writer_error(w), ""));
    CHECK("a run that goes backwards fails the writer, saying where",
          lmap_writer_add_run(w, 0, 0, 2, 10, 1, 0) != 0 && strstr(lmap_writer_error(w), "before 10"));
    CHECK("every later call fails, giving that reason",
          lmap_writer_add_run(w, 0, 0, 9, 20, 1, 0) != 0 && strstr(lmap_writer_error(w), "failed earlier") &&
          strstr(lmap_writer_error(w), "before 10"));
#define FAILED_EARLIER(call) ((call) != 0 && strstr(lmap_writer_error(w), "failed earlier") && \
                              strstr(lmap_writer_error(w), "before 10"))
    CHECK("... add_member too", FAILED_EARLIER(lmap_writer_add_member(w, 0, "late", 10)));
    CHECK("... and set_params, set_order, set_a_overlap, add_group, set_member_group, set_meta, add_section, flush",
          FAILED_EARLIER(lmap_writer_set_params(w, 4, 0, LMAP_CODEC_NONE)) &&
          FAILED_EARLIER(lmap_writer_set_order(w, LMAP_ORDER_A)) &&
          FAILED_EARLIER(lmap_writer_set_a_overlap(w)) &&
          FAILED_EARLIER(lmap_writer_add_group(w, 1, "late")) &&
          FAILED_EARLIER(lmap_writer_set_member_group(w, 0, 0, 0)) &&
          FAILED_EARLIER(lmap_writer_set_meta(w, "k", "v")) &&
          FAILED_EARLIER(lmap_writer_add_section(w, "x.late", "", 0)) &&
          FAILED_EARLIER(lmap_writer_flush(w)));
#undef FAILED_EARLIER
    lmap_writer_abort(w);

    /* a run over the cap is stored as pieces in order a only: order b refuses it, saying
     * why, and the writer goes on (SPEC 1.2a) */
    printf("long runs in order b:\n");
    w = lmap_writer_open(path, "test");
    const int64_t G = (int64_t)1 << 32;
    CHECK("order b", lmap_writer_set_order(w, LMAP_ORDER_B) == 0 &&
          lmap_writer_add_member(w, 0, "a", (uint64_t)(4 * G)) == 0 && lmap_writer_add_member(w, 1, "b", (uint64_t)(4 * G)) == 0);
    CHECK("a run of 2^32 bases in order b: refused, saying only order a stores it",
          lmap_writer_add_run(w, 0, 0, 0, 0, G, 0) != 0 && strstr(lmap_writer_error(w), "only order a allows"));
    CHECK("the writer goes on: runs of 2^32 - 1 and 10 are written",
          lmap_writer_add_run(w, 0, 0, G, G, G - 1, 1) == 0 && lmap_writer_add_run(w, 0, 0, 3 * G, 3 * G, 10, 0) == 0);
    CHECK("and closes", lmap_writer_close(w) == 0);
    f = lmap_open(path);
    uint64_t nr = 0;
    CHECK("the file holds those two runs, without bit 2",
          f && !lmap_has_pieces(f) && lmap_verify(f) == 0 && lmap_count_runs(f, &nr) == 0 && nr == 2);
    lmap_close(f);

    printf("%s (%d failures)\n", fails ? "FAILURES" : "ALL PASS", fails);
    return fails ? 1 : 0;
}
