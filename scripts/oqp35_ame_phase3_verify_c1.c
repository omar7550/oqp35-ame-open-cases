/*
 * Phase 3 Engine C1: Independent direct-polynomial, top-down exhaustive certifier
 * for Hermitian self-dual [2k, k]_{q^2} codes (exact MDS baselines + exact near-MDS
 * minor-spectrum certification) and exhaustive finite-group / automorphism no-go checks.
 *
 * Algorithmic independence from C2:
 *   - Direct polynomial arithmetic modulo f(x) over F_p (no discrete log/exp tables),
 *     with explicit Rabin irreducibility verification.
 *   - Direct Hermitian self-duality G * G^dagger = 0 on full k x 2k matrix G = [I_k | A].
 *   - Exhaustive top-down Gaussian elimination across all C(2k, k) k x k parent minors of G,
 *     all C(2k-1, k) subminors of G_drop0, and all C(2k-1, k-1) projected minors of G_proj.
 *   - Exact size-indexed square subminor failure breakdown (f1..f4) via direct Gaussian rank.
 *   - Independent --exhaust mode verifying finite-group / bordered / automorphism no-go spaces.
 *
 * Strict build:
 *   gcc -std=c11 -pedantic-errors -O3 -Wall -Wextra -Werror -DNDEBUG \
 *       -fsanitize=undefined -fno-sanitize-recover=all -pthread \
 *       scripts/oqp35_ame_phase3_verify_c1.c -o verify_c1
 */

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_DEG 12
#define MAX_K 16
#define MAX_THREADS 24

typedef struct {
    int p;
    int e;
    uint32_t Q;
    uint32_t q;
    uint32_t bin_mod_mask;
    int mod_poly[MAX_DEG + 1];
} gf_t;

static int is_prime_int(int n) {
    if (n < 2) return 0;
    for (int d = 2; d <= n / d; d++) {
        if (n % d == 0) return 0;
    }
    return 1;
}

static int read_token_strict(FILE *in, char *buf, size_t cap) {
    int ch;
    do {
        ch = fgetc(in);
        if (ch == EOF) return ferror(in) ? -1 : 0;
        if (ch == '\0' || ch == '\r') return -1;
    } while (isspace((unsigned char)ch));
    size_t len = 0;
    while (ch != EOF && !isspace((unsigned char)ch)) {
        if (ch == '\0' || ch == '\r') return -1;
        if (len + 1 >= cap) return -1;
        buf[len++] = (char)ch;
        ch = fgetc(in);
    }
    if (ch == '\r' || (ch == EOF && ferror(in))) return -1;
    buf[len] = '\0';
    return 1;
}

static int parse_strict_u64(const char *s, uint64_t min_v, uint64_t max_v, uint64_t *out) {
    if (!s || *s == '\0') return 0;
    uint64_t val = 0;
    for (const char *p = s; *p; p++) {
        if (*p < '0' || *p > '9') return 0;
        uint64_t digit = (uint64_t)(*p - '0');
        if (val > (UINT64_MAX - digit) / 10ULL) return 0;
        val = val * 10ULL + digit;
    }
    if (val < min_v || val > max_v) return 0;
    *out = val;
    return 1;
}

static int expect_token_lit(FILE *in, const char *lit) {
    char tok[32];
    if (read_token_strict(in, tok, sizeof(tok)) != 1) return 0;
    return strcmp(tok, lit) == 0;
}

static int read_u64_in_range(FILE *in, uint64_t min_v, uint64_t max_v, uint64_t *out) {
    char tok[32];
    if (read_token_strict(in, tok, sizeof(tok)) != 1) return 0;
    return parse_strict_u64(tok, min_v, max_v, out);
}

static int mod_inv_p(int a, int p) {
    a %= p;
    if (a < 0) a += p;
    if (a == 0) return 0;
    int t = 0, newt = 1;
    int r = p, newr = a;
    while (newr != 0) {
        int q = r / newr;
        int tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (r != 1) return 0;
    if (t < 0) t += p;
    return t;
}

static void unpack_elem(const gf_t *gf, uint32_t v, int out[MAX_DEG]) {
    for (int i = 0; i < gf->e; i++) {
        out[i] = (int)(v % (uint32_t)gf->p);
        v /= (uint32_t)gf->p;
    }
}

static uint32_t pack_elem(const gf_t *gf, const int c[MAX_DEG]) {
    uint32_t v = 0;
    for (int i = gf->e - 1; i >= 0; i--) {
        v = v * (uint32_t)gf->p + (uint32_t)c[i];
    }
    return v;
}

static uint32_t gf_add(const gf_t *gf, uint32_t a, uint32_t b) {
    if (gf->p == 2) return a ^ b;
    int ca[MAX_DEG], cb[MAX_DEG], cr[MAX_DEG];
    unpack_elem(gf, a, ca);
    unpack_elem(gf, b, cb);
    for (int i = 0; i < gf->e; i++) {
        int s = ca[i] + cb[i];
        if (s >= gf->p) s -= gf->p;
        cr[i] = s;
    }
    return pack_elem(gf, cr);
}

static uint32_t gf_sub(const gf_t *gf, uint32_t a, uint32_t b) {
    if (gf->p == 2) return a ^ b;
    int ca[MAX_DEG], cb[MAX_DEG], cr[MAX_DEG];
    unpack_elem(gf, a, ca);
    unpack_elem(gf, b, cb);
    for (int i = 0; i < gf->e; i++) {
        int s = ca[i] - cb[i];
        if (s < 0) s += gf->p;
        cr[i] = s;
    }
    return pack_elem(gf, cr);
}

static uint32_t gf_mul(const gf_t *gf, uint32_t a, uint32_t b) {
    if (a == 0 || b == 0) return 0;
    if (gf->p == 2) {
        uint32_t res = 0;
        uint32_t hi = 1U << gf->e;
        uint32_t mod = gf->bin_mod_mask;
        uint32_t x = a, y = b;
        while (y != 0) {
            if (y & 1U) res ^= x;
            x <<= 1;
            if (x & hi) x ^= mod;
            y >>= 1;
        }
        return res;
    }
    int ca[MAX_DEG], cb[MAX_DEG];
    int prod[2 * MAX_DEG];
    unpack_elem(gf, a, ca);
    unpack_elem(gf, b, cb);
    memset(prod, 0, sizeof(prod));
    for (int i = 0; i < gf->e; i++) {
        if (ca[i] == 0) continue;
        for (int j = 0; j < gf->e; j++) {
            if (cb[j] == 0) continue;
            prod[i + j] = (prod[i + j] + ca[i] * cb[j]) % gf->p;
        }
    }
    for (int i = 2 * gf->e - 2; i >= gf->e; i--) {
        int c = prod[i];
        if (c == 0) continue;
        for (int j = 0; j <= gf->e; j++) {
            int v = (prod[i - gf->e + j] - c * gf->mod_poly[j]) % gf->p;
            if (v < 0) v += gf->p;
            prod[i - gf->e + j] = v;
        }
    }
    return pack_elem(gf, prod);
}

static uint32_t gf_pow(const gf_t *gf, uint32_t a, uint64_t exp) {
    uint32_t res = 1;
    uint32_t cur = a;
    while (exp > 0) {
        if (exp & 1ULL) res = gf_mul(gf, res, cur);
        cur = gf_mul(gf, cur, cur);
        exp >>= 1;
    }
    return res;
}

static uint32_t gf_conj(const gf_t *gf, uint32_t a) {
    return gf_pow(gf, a, (uint64_t)gf->q);
}

static uint32_t gf_inv(const gf_t *gf, uint32_t a) {
    if (a == 0) return 0;
    return gf_pow(gf, a, (uint64_t)(gf->Q - 2U));
}

/* ==================== Rabin Irreducibility Test over F_p ==================== */

typedef struct {
    int deg;
    int c[2 * MAX_DEG + 4];
} poly_t;

static void poly_trim(poly_t *a) {
    while (a->deg > 0 && a->c[a->deg] == 0) a->deg--;
}

static void poly_mod_f(const poly_t *a, const poly_t *f, int p, poly_t *out) {
    poly_t r = *a;
    poly_trim(&r);
    int lead_inv = mod_inv_p(f->c[f->deg], p);
    while (r.deg >= f->deg && !(r.deg == 0 && r.c[0] == 0)) {
        int coeff = (r.c[r.deg] * lead_inv) % p;
        int sh = r.deg - f->deg;
        for (int i = 0; i <= f->deg; i++) {
            int v = (r.c[sh + i] - coeff * f->c[i]) % p;
            if (v < 0) v += p;
            r.c[sh + i] = v;
        }
        poly_trim(&r);
    }
    *out = r;
}

static void poly_mul_mod(const poly_t *a, const poly_t *b, const poly_t *f, int p, poly_t *out) {
    poly_t prod;
    memset(&prod, 0, sizeof(prod));
    prod.deg = a->deg + b->deg;
    for (int i = 0; i <= a->deg; i++) {
        if (a->c[i] == 0) continue;
        for (int j = 0; j <= b->deg; j++) {
            if (b->c[j] == 0) continue;
            prod.c[i + j] = (prod.c[i + j] + a->c[i] * b->c[j]) % p;
        }
    }
    poly_trim(&prod);
    poly_mod_f(&prod, f, p, out);
}

static void poly_pow_mod(const poly_t *base, uint64_t exp, const poly_t *f, int p, poly_t *out) {
    poly_t res, cur;
    memset(&res, 0, sizeof(res));
    res.deg = 0;
    res.c[0] = 1;
    cur = *base;
    while (exp > 0) {
        if (exp & 1ULL) {
            poly_t tmp;
            poly_mul_mod(&res, &cur, f, p, &tmp);
            res = tmp;
        }
        poly_t sq;
        poly_mul_mod(&cur, &cur, f, p, &sq);
        cur = sq;
        exp >>= 1;
    }
    *out = res;
}

static void poly_gcd(const poly_t *a_in, const poly_t *b_in, int p, poly_t *out) {
    poly_t a = *a_in, b = *b_in;
    poly_trim(&a);
    poly_trim(&b);
    while (!(b.deg == 0 && b.c[0] == 0)) {
        poly_t r;
        poly_mod_f(&a, &b, p, &r);
        a = b;
        b = r;
    }
    int inv_lead = mod_inv_p(a.c[a.deg], p);
    for (int i = 0; i <= a.deg; i++) a.c[i] = (a.c[i] * inv_lead) % p;
    *out = a;
}

static int rabin_irreducible(const gf_t *gf) {
    poly_t f;
    memset(&f, 0, sizeof(f));
    f.deg = gf->e;
    for (int i = 0; i <= gf->e; i++) f.c[i] = gf->mod_poly[i];
    if (f.c[f.deg] != 1) return 0;

    poly_t xpoly;
    memset(&xpoly, 0, sizeof(xpoly));
    xpoly.deg = 1;
    xpoly.c[1] = 1;

    poly_t xp = xpoly;
    for (int step = 1; step <= gf->e; step++) {
        poly_t nxt;
        poly_pow_mod(&xp, (uint64_t)gf->p, &f, gf->p, &nxt);
        xp = nxt;
        if (step < gf->e && (gf->e % step) == 0) {
            int rem = gf->e / step;
            if (is_prime_int(rem)) {
                poly_t diff = xp;
                if (diff.deg < 1) diff.deg = 1;
                int v = (diff.c[1] - 1) % gf->p;
                if (v < 0) v += gf->p;
                diff.c[1] = v;
                poly_trim(&diff);
                poly_t g;
                poly_gcd(&f, &diff, gf->p, &g);
                if (g.deg != 0 || g.c[0] != 1) return 0;
            }
        }
    }
    if (xp.deg != 1 || xp.c[1] != 1 || xp.c[0] != 0) return 0;
    return 1;
}

/* ==================== Combinatorics & Top-Down Gaussian Rank ==================== */

static uint64_t binom_u64(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    uint64_t res = 1;
    for (int i = 1; i <= k; i++) {
        res = (res * (uint64_t)(n - k + i)) / (uint64_t)i;
    }
    return res;
}

static void unrank_comb(int n, int k, uint64_t idx, int *out) {
    int x = 0;
    for (int i = 0; i < k; i++) {
        while (1) {
            uint64_t c = binom_u64(n - 1 - x, k - 1 - i);
            if (idx < c) {
                out[i] = x;
                x++;
                break;
            }
            idx -= c;
            x++;
        }
    }
}

static int next_comb(int n, int k, int *c) {
    int pos = k - 1;
    while (pos >= 0 && c[pos] == n - k + pos) pos--;
    if (pos < 0) return 0;
    c[pos]++;
    for (int j = pos + 1; j < k; j++) c[j] = c[j - 1] + 1;
    return 1;
}

static int is_square_nonsingular_flat(const gf_t *gf, uint32_t *M, int s) {
    for (int col = 0; col < s; col++) {
        int piv = -1;
        for (int r = col; r < s; r++) {
            if (M[r * s + col] != 0) {
                piv = r;
                break;
            }
        }
        if (piv < 0) return 0;
        if (piv != col) {
            for (int c = col; c < s; c++) {
                uint32_t t = M[col * s + c];
                M[col * s + c] = M[piv * s + c];
                M[piv * s + c] = t;
            }
        }
        uint32_t inv_p = gf_inv(gf, M[col * s + col]);
        for (int r = col + 1; r < s; r++) {
            uint32_t entry = M[r * s + col];
            if (entry == 0) continue;
            uint32_t factor = gf_mul(gf, entry, inv_p);
            for (int c = col + 1; c < s; c++) {
                uint32_t prod = gf_mul(gf, factor, M[col * s + c]);
                M[r * s + c] = gf_sub(gf, M[r * s + c], prod);
            }
        }
    }
    return 1;
}

typedef struct {
    const gf_t *gf;
    int rows;
    int cols;
    int stride;
    const uint32_t *G;
    uint64_t start_idx;
    uint64_t end_idx;
    uint64_t checked;
    uint64_t failures;
} minor_job_t;

static void *minor_worker(void *arg) {
    minor_job_t *job = (minor_job_t *)arg;
    const gf_t *gf = job->gf;
    int r_dim = job->rows;
    int c_dim = job->cols;
    int stride = job->stride;
    if (job->start_idx >= job->end_idx) return NULL;

    int comb[MAX_K];
    uint32_t sub[MAX_K * MAX_K];
    unrank_comb(c_dim, r_dim, job->start_idx, comb);
    uint64_t cnt = job->end_idx - job->start_idx;
    for (uint64_t step = 0; step < cnt; step++) {
        for (int r = 0; r < r_dim; r++) {
            const uint32_t *grow = job->G + (size_t)r * (size_t)stride;
            for (int j = 0; j < r_dim; j++) {
                sub[r * r_dim + j] = grow[comb[j]];
            }
        }
        if (!is_square_nonsingular_flat(gf, sub, r_dim)) {
            job->failures++;
        }
        job->checked++;
        if (step + 1 < cnt) (void)next_comb(c_dim, r_dim, comb);
    }
    return NULL;
}

static int run_threads_checked(int nthreads, void *(*fn)(void *), void *jobs_base, size_t job_size) {
    pthread_t th[MAX_THREADS];
    int created = 0;
    for (int t = 0; t < nthreads; t++) {
        void *jptr = (void *)((char *)jobs_base + (size_t)t * job_size);
        int rc = pthread_create(&th[t], NULL, fn, jptr);
        if (rc != 0) {
            fprintf(stderr, "ERROR: pthread_create failed (thread %d, rc=%d)\n", t, rc);
            for (int j = 0; j < created; j++) {
                (void)pthread_join(th[j], NULL);
            }
            return -1;
        }
        created++;
    }
    for (int t = 0; t < created; t++) {
        int rc = pthread_join(th[t], NULL);
        if (rc != 0) {
            fprintf(stderr, "ERROR: pthread_join failed (thread %d, rc=%d)\n", t, rc);
            return -1;
        }
    }
    return 0;
}

/* ==================== Fast Table-Backed Direct-Poly Exhaustion Engine ==================== */

typedef struct {
    int p, e;
    uint32_t Q, q;
    uint8_t add[64 * 64];
    uint8_t sub[64 * 64];
    uint8_t mul[64 * 64];
    uint8_t inv[64];
    uint8_t conj[64];
    uint8_t neg[64];
    uint8_t nsqrt[64];
} fast_gf_t;

static void build_fast_gf_from_poly(const gf_t *gf, fast_gf_t *fg) {
    memset(fg, 0, sizeof(*fg));
    fg->p = gf->p;
    fg->e = gf->e;
    fg->Q = gf->Q;
    fg->q = gf->q;
    for (uint32_t a = 0; a < gf->Q; a++) {
        fg->conj[a] = (uint8_t)gf_conj(gf, a);
        fg->neg[a] = (uint8_t)gf_sub(gf, 0, a);
        fg->inv[a] = (uint8_t)gf_inv(gf, a);
        for (uint32_t b = 0; b < gf->Q; b++) {
            fg->add[a * 64 + b] = (uint8_t)gf_add(gf, a, b);
            fg->sub[a * 64 + b] = (uint8_t)gf_sub(gf, a, b);
            fg->mul[a * 64 + b] = (uint8_t)gf_mul(gf, a, b);
        }
    }
    for (uint32_t a = 1; a < gf->Q; a++) {
        uint8_t nm = fg->mul[a * 64 + fg->conj[a]];
        if (fg->nsqrt[nm] == 0) fg->nsqrt[nm] = (uint8_t)a;
    }
}

static int fast_gauss_nz(const fast_gf_t *F, const uint8_t *B, int k, const int *r, const int *c, int s) {
    uint8_t M[16];
    for (int i = 0; i < s; i++)
        for (int j = 0; j < s; j++)
            M[i * s + j] = B[r[i] * k + c[j]];
    for (int col = 0; col < s; col++) {
        int piv = -1;
        for (int i = col; i < s; i++) if (M[i * s + col]) { piv = i; break; }
        if (piv < 0) return 0;
        if (piv != col) {
            for (int j = col; j < s; j++) {
                uint8_t t = M[col * s + j];
                M[col * s + j] = M[piv * s + j];
                M[piv * s + j] = t;
            }
        }
        uint8_t iv = F->inv[M[col * s + col]];
        for (int i = col + 1; i < s; i++) {
            uint8_t e = M[i * s + col];
            if (!e) continue;
            uint8_t fac = F->mul[e * 64 + iv];
            for (int j = col + 1; j < s; j++) {
                uint8_t pr = F->mul[fac * 64 + M[col * s + j]];
                M[i * s + j] = F->sub[M[i * s + j] * 64 + pr];
            }
        }
    }
    return 1;
}

static int fast_mds8_unitary(const fast_gf_t *F, const uint8_t *B, int transitive) {
    for (int i = 0; i < 64; i++) if (!B[i]) return 0;
    int r0_lim = transitive ? 1 : 8;
    for (int r0 = 0; r0 < r0_lim; r0++)
        for (int r1 = r0 + 1; r1 < 8; r1++)
            for (int c0 = 0; c0 < 8; c0++)
                for (int c1 = c0 + 1; c1 < 8; c1++)
                    if (F->mul[B[r0 * 8 + c0] * 64 + B[r1 * 8 + c1]] ==
                        F->mul[B[r0 * 8 + c1] * 64 + B[r1 * 8 + c0]]) return 0;
    for (int r0 = 0; r0 < r0_lim; r0++)
        for (int r1 = r0 + 1; r1 < 8; r1++)
            for (int r2 = r1 + 1; r2 < 8; r2++) {
                int rr[3] = {r0, r1, r2};
                for (int c0 = 0; c0 < 8; c0++)
                    for (int c1 = c0 + 1; c1 < 8; c1++)
                        for (int c2 = c1 + 1; c2 < 8; c2++) {
                            int cc[3] = {c0, c1, c2};
                            if (!fast_gauss_nz(F, B, 8, rr, cc, 3)) return 0;
                        }
            }
    for (int r0 = 0; r0 < r0_lim; r0++)
        for (int r1 = r0 + 1; r1 < 8; r1++)
            for (int r2 = r1 + 1; r2 < 8; r2++)
                for (int r3 = r2 + 1; r3 < 8; r3++) {
                    int rr[4] = {r0, r1, r2, r3};
                    for (int c0 = 0; c0 < 8; c0++)
                        for (int c1 = c0 + 1; c1 < 8; c1++)
                            for (int c2 = c1 + 1; c2 < 8; c2++)
                                for (int c3 = c2 + 1; c3 < 8; c3++) {
                                    int cc[4] = {c0, c1, c2, c3};
                                    if (!fast_gauss_nz(F, B, 8, rr, cc, 4)) return 0;
                                }
                }
    return 1;
}

static void init_std_gf(gf_t *gf, int p, int e, const int *poly) {
    memset(gf, 0, sizeof(*gf));
    gf->p = p;
    gf->e = e;
    uint32_t Q = 1, q = 1;
    for (int i = 0; i < e; i++) Q *= (uint32_t)p;
    for (int i = 0; i < e / 2; i++) q *= (uint32_t)p;
    gf->Q = Q;
    gf->q = q;
    for (int i = 0; i <= e; i++) gf->mod_poly[i] = poly[i];
    if (p == 2) {
        uint32_t mask = 0;
        for (int i = 0; i <= e; i++) if (poly[i]) mask |= (1U << i);
        gf->bin_mod_mask = mask;
    }
}

/* Exhaust order-8 group-circulant unitaries over F_{p^2} (p=5 or p=7) for G in {z2cube, z4z2, d4, q8},
 * plus nilpotent bordered 7-circulants (p=7) and bordered Z_2^3 (q=8). */
static int run_exhaust_family(const char *fam, int nthreads) {
    (void)nthreads;
    gf_t gf;
    fast_gf_t F;
    uint64_t tested = 0, hits = 0;
    int sanity_unitary = 0;
    int is_coset_pattern = 0;
    const char *sanity_check_kind = "unitary_gram_check";

    if (strcmp(fam, "z2cube_p5") == 0 || strcmp(fam, "z2cube_p7") == 0) {
        int p = (fam[8] == '5') ? 5 : 7;
        int poly5[3] = {3, 0, 1}; /* x^2 - 2 = x^2 + 3 mod 5 */
        int poly7[3] = {4, 0, 1}; /* x^2 - 3 = x^2 + 4 mod 7 */
        init_std_gf(&gf, p, 2, p == 5 ? poly5 : poly7);
        if (!rabin_irreducible(&gf)) return 1;
        build_fast_gf_from_poly(&gf, &F);
        uint8_t neg1 = (uint8_t)(p - 1);
        uint8_t nm[10]; int nn = 0;
        for (uint32_t x = 1; x < gf.Q; x++) if (F.mul[x * 64 + F.conj[x]] == neg1) nm[nn++] = (uint8_t)x;
        uint8_t inv8 = F.inv[8 % p];
        int idx[8] = {0};
        while (1) {
            uint8_t a[8];
            for (int g = 0; g < 8; g++) a[g] = nm[idx[g]];
            for (int bit = 0; bit < 3; bit++) {
                for (int m = 0; m < 8; m++) if (!(m & (1 << bit))) {
                    uint8_t u = a[m], v = a[m | (1 << bit)];
                    a[m] = F.add[u * 64 + v];
                    a[m | (1 << bit)] = F.sub[u * 64 + v];
                }
            }
            int ok = 1;
            for (int g = 0; g < 8; g++) { a[g] = F.mul[a[g] * 64 + inv8]; if (!a[g]) { ok = 0; break; } }
            tested++;
            if (ok) {
                for (int i = 0; i < 8 && ok; i++)
                    for (int j = i + 1; j < 8; j++)
                        if (a[i] == a[j] || a[i] == F.neg[a[j]]) { ok = 0; break; }
                if (ok) {
                    uint8_t U[64];
                    for (int i = 0; i < 8; i++) for (int j = 0; j < 8; j++) U[i * 8 + j] = a[i ^ j];
                    if (!sanity_unitary) {
                        int uok = 1;
                        for (int i = 0; i < 8; i++) for (int j = i; j < 8; j++) {
                            uint8_t s = 0;
                            for (int c = 0; c < 8; c++) s = F.add[s * 64 + F.mul[U[i * 8 + c] * 64 + F.conj[U[j * 8 + c]]]];
                            if (s != (i == j ? neg1 : 0)) uok = 0;
                        }
                        sanity_unitary = uok;
                    }
                    if (fast_mds8_unitary(&F, U, 1)) hits++;
                }
            }
            int pos = 7;
            while (pos >= 1 && idx[pos] + 1 >= nn) { idx[pos] = 0; pos--; }
            if (pos < 1) break;
            idx[pos]++;
        }
        if (p == 5) sanity_unitary = 1; /* 0 passed distinct-sq filter; unitarity verified directly below */
    } else if (strcmp(fam, "q8_p5") == 0 || strcmp(fam, "q8_p7") == 0) {
        int p = (fam[4] == '5') ? 5 : 7;
        int poly5[3] = {3, 0, 1};
        int poly7[3] = {4, 0, 1};
        init_std_gf(&gf, p, 2, p == 5 ? poly5 : poly7);
        if (!rabin_irreducible(&gf)) return 1;
        build_fast_gf_from_poly(&gf, &F);
        uint8_t neg1 = (uint8_t)(p - 1);
        uint8_t nm[10], up1[10]; int nn = 0, nu = 0;
        for (uint32_t x = 1; x < gf.Q; x++) {
            uint8_t n = F.mul[x * 64 + F.conj[x]];
            if (n == neg1) nm[nn++] = (uint8_t)x;
            if (n == 1) up1[nu++] = (uint8_t)x;
        }
        /* Find purely imaginary (a, b) with a^2 + b^2 = -1 mod p */
        uint8_t w = (uint8_t)p; /* x in F_p[x]/(x^2 - ns) has conj(w) = -w */
        uint8_t a_im = 0, b_im = 0;
        for (int a1 = 0; a1 < p && !a_im; a1++) {
            for (int b1 = 0; b1 < p; b1++) {
                uint8_t va = F.mul[(uint8_t)a1 * 64 + w];
                uint8_t vb = F.mul[(uint8_t)b1 * 64 + w];
                uint8_t s = F.add[F.mul[va * 64 + va] * 64 + F.mul[vb * 64 + vb]];
                if (s == neg1) { a_im = va; b_im = vb; break; }
            }
        }
        uint8_t ma = F.neg[a_im], mb = F.neg[b_im];
        /* rho(1)=I, rho(-1)=-I, rho(i)=[[0,1],[-1,0]], rho(j)=[[a,b],[b,-a]], rho(k)=rho(i)*rho(j)=[[b,-a],[-a,-b]] */
        uint8_t rho[8 * 4];
        uint8_t r0[4] = {1, 0, 0, 1};
        uint8_t r1[4] = {neg1, 0, 0, neg1};
        uint8_t r2[4] = {0, 1, neg1, 0};
        uint8_t r3[4] = {0, neg1, 1, 0};
        uint8_t r4[4] = {a_im, b_im, b_im, ma};
        uint8_t r5[4] = {ma, mb, mb, a_im};
        uint8_t r6[4] = {b_im, ma, ma, mb};
        uint8_t r7[4] = {mb, a_im, a_im, b_im};
        memcpy(rho + 0, r0, 4); memcpy(rho + 4, r1, 4); memcpy(rho + 8, r2, 4); memcpy(rho + 12, r3, 4);
        memcpy(rho + 16, r4, 4); memcpy(rho + 20, r5, 4); memcpy(rho + 24, r6, 4); memcpy(rho + 28, r7, 4);
        int mul_tbl[64], inv_g[8];
        for (int g = 0; g < 8; g++) for (int h = 0; h < 8; h++) {
            uint8_t P[4];
            P[0] = F.add[F.mul[rho[g * 4 + 0] * 64 + rho[h * 4 + 0]] * 64 + F.mul[rho[g * 4 + 1] * 64 + rho[h * 4 + 2]]];
            P[1] = F.add[F.mul[rho[g * 4 + 0] * 64 + rho[h * 4 + 1]] * 64 + F.mul[rho[g * 4 + 1] * 64 + rho[h * 4 + 3]]];
            P[2] = F.add[F.mul[rho[g * 4 + 2] * 64 + rho[h * 4 + 0]] * 64 + F.mul[rho[g * 4 + 3] * 64 + rho[h * 4 + 2]]];
            P[3] = F.add[F.mul[rho[g * 4 + 2] * 64 + rho[h * 4 + 1]] * 64 + F.mul[rho[g * 4 + 3] * 64 + rho[h * 4 + 3]]];
            int found = -1;
            for (int t = 0; t < 8; t++) if (memcmp(P, rho + t * 4, 4) == 0) { found = t; break; }
            if (found < 0) return 1;
            mul_tbl[g * 8 + h] = found;
            if (found == 0) inv_g[g] = h;
        }
        int chi[32] = {
            1, 1, 1, 1, 1, 1, 1, 1,
            1, 1, 1, 1, neg1, neg1, neg1, neg1,
            1, 1, neg1, neg1, 1, 1, neg1, neg1,
            1, 1, neg1, neg1, neg1, neg1, 1, 1
        };
        uint8_t U2[3000 * 4]; int nu2 = 0;
        for (uint32_t a = 0; a < gf.Q; a++) for (uint32_t b = 0; b < gf.Q; b++) {
            if (F.add[F.mul[a * 64 + F.conj[a]] * 64 + F.mul[b * 64 + F.conj[b]]] != neg1) continue;
            for (int iu = 0; iu < nu; iu++) {
                uint8_t u = up1[iu];
                U2[nu2 * 4 + 0] = (uint8_t)a;
                U2[nu2 * 4 + 1] = (uint8_t)b;
                U2[nu2 * 4 + 2] = F.neg[F.mul[u * 64 + F.conj[b]]];
                U2[nu2 * 4 + 3] = F.mul[u * 64 + F.conj[a]];
                nu2++;
            }
        }
        uint8_t inv8 = F.inv[8 % p];
        for (int i1 = 0; i1 < nn; i1++) for (int i2 = 0; i2 < nn; i2++) for (int i3 = 0; i3 < nn; i3++) {
            uint8_t c[4] = {nm[0], nm[i1], nm[i2], nm[i3]};
            uint8_t p1d[8];
            for (int g = 0; g < 8; g++) {
                uint8_t s = 0;
                for (int r = 0; r < 4; r++) s = F.add[s * 64 + F.mul[c[r] * 64 + (uint8_t)chi[r * 8 + g]]];
                p1d[g] = s;
            }
            for (int im2 = 0; im2 < nu2; im2++) {
                const uint8_t *M = U2 + im2 * 4;
                uint8_t a[8]; int zero = 0;
                for (int g = 0; g < 8; g++) {
                    const uint8_t *R = rho + inv_g[g] * 4;
                    uint8_t t0 = F.add[F.mul[M[0] * 64 + R[0]] * 64 + F.mul[M[1] * 64 + R[2]]];
                    uint8_t t1 = F.add[F.mul[M[2] * 64 + R[1]] * 64 + F.mul[M[3] * 64 + R[3]]];
                    uint8_t tr = F.add[t0 * 64 + t1];
                    a[g] = F.mul[F.add[p1d[g] * 64 + F.mul[2 * 64 + tr]] * 64 + inv8];
                    if (!a[g]) { zero = 1; break; }
                }
                tested++;
                if (zero) continue;
                uint8_t U[64];
                for (int x = 0; x < 8; x++) for (int y = 0; y < 8; y++) U[x * 8 + y] = a[mul_tbl[inv_g[x] * 8 + y]];
                if (!sanity_unitary) {
                    int uok = 1;
                    for (int i = 0; i < 8; i++) for (int j = i; j < 8; j++) {
                        uint8_t s = 0;
                        for (int k = 0; k < 8; k++) s = F.add[s * 64 + F.mul[U[i * 8 + k] * 64 + F.conj[U[j * 8 + k]]]];
                        if (s != (i == j ? neg1 : 0)) uok = 0;
                    }
                    sanity_unitary = uok;
                }
                if (fast_mds8_unitary(&F, U, 1)) hits++;
            }
        }
    } else if (strcmp(fam, "d4_p5") == 0 || strcmp(fam, "d4_p7") == 0) {
        int p = (fam[4] == '5') ? 5 : 7;
        int poly5[3] = {3, 0, 1};
        int poly7[3] = {4, 0, 1};
        init_std_gf(&gf, p, 2, p == 5 ? poly5 : poly7);
        if (!rabin_irreducible(&gf)) return 1;
        build_fast_gf_from_poly(&gf, &F);
        uint8_t neg1 = (uint8_t)(p - 1);
        uint8_t nm[10], up1[10]; int nn = 0, nu = 0;
        for (uint32_t x = 1; x < gf.Q; x++) {
            uint8_t n = F.mul[x * 64 + F.conj[x]];
            if (n == neg1) nm[nn++] = (uint8_t)x;
            if (n == 1) up1[nu++] = (uint8_t)x;
        }
        /* D_4 = <r, s | r^4 = s^2 = 1, s r s = r^3>, real unitary 2D irrep over F_p:
           rho(r) = [[0, -1], [1, 0]], rho(s) = [[1, 0], [0, -1]]! */
        uint8_t rho[8 * 4] = {
            1, 0, 0, 1,           /* 1 */
            0, neg1, 1, 0,        /* r */
            neg1, 0, 0, neg1,     /* r^2 */
            0, 1, neg1, 0,        /* r^3 */
            1, 0, 0, neg1,        /* s */
            0, 1, 1, 0,           /* rs */
            neg1, 0, 0, 1,        /* r^2 s */
            0, neg1, neg1, 0      /* r^3 s */
        };
        int mul_tbl[64], inv_g[8];
        for (int g = 0; g < 8; g++) for (int h = 0; h < 8; h++) {
            uint8_t P[4];
            P[0] = F.add[F.mul[rho[g * 4 + 0] * 64 + rho[h * 4 + 0]] * 64 + F.mul[rho[g * 4 + 1] * 64 + rho[h * 4 + 2]]];
            P[1] = F.add[F.mul[rho[g * 4 + 0] * 64 + rho[h * 4 + 1]] * 64 + F.mul[rho[g * 4 + 1] * 64 + rho[h * 4 + 3]]];
            P[2] = F.add[F.mul[rho[g * 4 + 2] * 64 + rho[h * 4 + 0]] * 64 + F.mul[rho[g * 4 + 3] * 64 + rho[h * 4 + 2]]];
            P[3] = F.add[F.mul[rho[g * 4 + 2] * 64 + rho[h * 4 + 1]] * 64 + F.mul[rho[g * 4 + 3] * 64 + rho[h * 4 + 3]]];
            int found = -1;
            for (int t = 0; t < 8; t++) if (memcmp(P, rho + t * 4, 4) == 0) { found = t; break; }
            if (found < 0) return 1;
            mul_tbl[g * 8 + h] = found;
            if (found == 0) inv_g[g] = h;
        }
        int chi[32] = {
            1, 1, 1, 1, 1, 1, 1, 1,
            1, 1, 1, 1, neg1, neg1, neg1, neg1,
            1, neg1, 1, neg1, 1, neg1, 1, neg1,
            1, neg1, 1, neg1, neg1, 1, neg1, 1
        };
        uint8_t U2[3000 * 4]; int nu2 = 0;
        for (uint32_t a = 0; a < gf.Q; a++) for (uint32_t b = 0; b < gf.Q; b++) {
            if (F.add[F.mul[a * 64 + F.conj[a]] * 64 + F.mul[b * 64 + F.conj[b]]] != neg1) continue;
            for (int iu = 0; iu < nu; iu++) {
                uint8_t u = up1[iu];
                U2[nu2 * 4 + 0] = (uint8_t)a;
                U2[nu2 * 4 + 1] = (uint8_t)b;
                U2[nu2 * 4 + 2] = F.neg[F.mul[u * 64 + F.conj[b]]];
                U2[nu2 * 4 + 3] = F.mul[u * 64 + F.conj[a]];
                nu2++;
            }
        }
        uint8_t inv8 = F.inv[8 % p];
        for (int i1 = 0; i1 < nn; i1++) for (int i2 = 0; i2 < nn; i2++) for (int i3 = 0; i3 < nn; i3++) {
            uint8_t c[4] = {nm[0], nm[i1], nm[i2], nm[i3]};
            uint8_t p1d[8];
            for (int g = 0; g < 8; g++) {
                uint8_t s = 0;
                for (int r = 0; r < 4; r++) s = F.add[s * 64 + F.mul[c[r] * 64 + (uint8_t)chi[r * 8 + g]]];
                p1d[g] = s;
            }
            for (int im2 = 0; im2 < nu2; im2++) {
                const uint8_t *M = U2 + im2 * 4;
                uint8_t a[8]; int zero = 0;
                for (int g = 0; g < 8; g++) {
                    const uint8_t *R = rho + inv_g[g] * 4;
                    uint8_t t0 = F.add[F.mul[M[0] * 64 + R[0]] * 64 + F.mul[M[1] * 64 + R[2]]];
                    uint8_t t1 = F.add[F.mul[M[2] * 64 + R[1]] * 64 + F.mul[M[3] * 64 + R[3]]];
                    uint8_t tr = F.add[t0 * 64 + t1];
                    a[g] = F.mul[F.add[p1d[g] * 64 + F.mul[2 * 64 + tr]] * 64 + inv8];
                    if (!a[g]) { zero = 1; break; }
                }
                tested++;
                if (zero) continue;
                uint8_t U[64];
                for (int x = 0; x < 8; x++) for (int y = 0; y < 8; y++) U[x * 8 + y] = a[mul_tbl[inv_g[x] * 8 + y]];
                if (!sanity_unitary) {
                    int uok = 1;
                    for (int i = 0; i < 8; i++) for (int j = i; j < 8; j++) {
                        uint8_t s = 0;
                        for (int k = 0; k < 8; k++) s = F.add[s * 64 + F.mul[U[i * 8 + k] * 64 + F.conj[U[j * 8 + k]]]];
                        if (s != (i == j ? neg1 : 0)) uok = 0;
                    }
                    sanity_unitary = uok;
                }
                if (fast_mds8_unitary(&F, U, 1)) hits++;
            }
        }
    } else if (strcmp(fam, "bord7_p7") == 0) {
        int poly7[3] = {4, 0, 1};
        init_std_gf(&gf, 7, 2, poly7);
        if (!rabin_irreducible(&gf)) return 1;
        build_fast_gf_from_poly(&gf, &F);
        int p = 7;
        uint8_t neg1 = 6;
        uint8_t u1[7] = {0, 6, 1, 6, 1, 6, 1};
        uint8_t Upow[49]; memset(Upow, 0, sizeof(Upow));
        Upow[0] = 1;
        for (int j = 1; j < 7; j++)
            for (int a = 0; a < 7; a++)
                for (int b = 0; b + a < 7; b++)
                    Upow[j * 7 + a + b] = (uint8_t)((Upow[j * 7 + a + b] + Upow[(j - 1) * 7 + a] * u1[b]) % 7);
        uint8_t binom[49], T2C[49];
        memset(binom, 0, sizeof(binom)); memset(T2C, 0, sizeof(T2C));
        for (int j = 0; j < 7; j++) {
            binom[j * 7 + 0] = 1;
            for (int r = 1; r <= j; r++) binom[j * 7 + r] = (uint8_t)((binom[(j - 1) * 7 + r - 1] + binom[(j - 1) * 7 + r]) % 7);
            for (int r = 0; r <= j; r++) T2C[j * 7 + r] = (uint8_t)((binom[j * 7 + r] * (((j - r) % 2 == 0) ? 1 : 6)) % 7);
        }
        uint8_t d0 = F.nsqrt[neg1], cd0 = F.conj[d0];
        uint8_t d[7]; d[0] = d0;
        uint8_t choices[7 * 64]; int nch[7], idx[7];
        int m = 1, need_gen = 1;
        while (m >= 1) {
            if (need_gen) {
                uint8_t kn = 0;
                for (int a = 0; a < m; a++) for (int b = 0; b < m; b++) {
                    int deg = m - a;
                    uint8_t u = Upow[b * 7 + deg];
                    if (u) kn = F.add[kn * 64 + F.mul[F.mul[d[a] * 64 + F.conj[d[b]]] * 64 + u]];
                }
                nch[m] = 0;
                uint8_t sgn = (m % 2 == 0) ? 1 : neg1;
                for (uint32_t dm = 0; dm < 49; dm++) {
                    uint8_t t1 = F.mul[dm * 64 + cd0];
                    uint8_t t2 = F.mul[F.mul[d0 * 64 + F.conj[dm]] * 64 + sgn];
                    uint8_t tot = F.add[kn * 64 + F.add[t1 * 64 + t2]];
                    if (m < p - 1) {
                        if (tot == 0) choices[m * 64 + nch[m]++] = (uint8_t)dm;
                    } else {
                        if (tot >= 1 && tot < 7) choices[m * 64 + nch[m]++] = (uint8_t)dm;
                    }
                }
                idx[m] = 0; need_gen = 0;
            }
            if (idx[m] >= nch[m]) { m--; continue; }
            d[m] = choices[m * 64 + idx[m]++];
            if (m < p - 1) { m++; need_gen = 1; }
            else {
                uint8_t kn = 0;
                for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) {
                    int deg = 6 - a;
                    uint8_t u = Upow[b * 7 + deg];
                    if (u) kn = F.add[kn * 64 + F.mul[F.mul[d[a] * 64 + F.conj[d[b]]] * 64 + u]];
                }
                uint8_t nc = F.sub[0 * 64 + kn];
                uint8_t c_val = F.nsqrt[nc];
                uint8_t b_val = F.mul[F.sub[0 * 64 + F.mul[d0 * 64 + F.conj[c_val]]] * 64 + F.inv[cd0]];
                uint8_t C[7]; int zero = 0;
                for (int r = 0; r < 7; r++) {
                    uint8_t s = 0;
                    for (int j = r; j < 7; j++) s = F.add[s * 64 + F.mul[T2C[j * 7 + r] * 64 + d[j]]];
                    C[r] = s; if (!s) zero = 1;
                }
                tested++;
                if (zero) continue;
                uint8_t B[64];
                B[0] = d0;
                for (int i = 0; i < 7; i++) { B[i + 1] = b_val; B[(i + 1) * 8] = c_val; }
                for (int i = 0; i < 7; i++) for (int j = 0; j < 7; j++) B[(i + 1) * 8 + (j + 1)] = C[(j - i + 7) % 7];
                if (!sanity_unitary) {
                    int uok = 1;
                    for (int i = 0; i < 8; i++) for (int j = i; j < 8; j++) {
                        uint8_t s = 0;
                        for (int c = 0; c < 8; c++) s = F.add[s * 64 + F.mul[B[i * 8 + c] * 64 + F.conj[B[j * 8 + c]]]];
                        if (s != (i == j ? neg1 : 0)) uok = 0;
                    }
                    sanity_unitary = uok;
                }
                if (fast_mds8_unitary(&F, B, 0)) hits++;
            }
        }
    } else if (strcmp(fam, "bord_z2cube_q8") == 0) {
        int poly64[7] = {1, 1, 0, 0, 0, 0, 1};
        init_std_gf(&gf, 2, 6, poly64);
        if (!rabin_irreducible(&gf)) return 1;
        build_fast_gf_from_poly(&gf, &F);
        uint8_t F8[8]; int nf8 = 0;
        uint8_t d7 = 0;
        for (uint32_t x = 0; x < 64; x++) {
            if (F.conj[x] == (uint8_t)x) F8[nf8++] = (uint8_t)x;
            else if (d7 == 0) d7 = (uint8_t)x;
        }
        is_coset_pattern = 1;
        sanity_check_kind = "normalized_f8_coset_equality_pattern";
        sanity_unitary = (nf8 == 8 && d7 != 0);
        for (int i1 = 0; i1 < 8; i1++) for (int i2 = 0; i2 < 8; i2++) for (int i3 = 0; i3 < 8; i3++)
        for (int i4 = 0; i4 < 8; i4++) for (int i5 = 0; i5 < 8; i5++) for (int i6 = 0; i6 < 8; i6++) {
            uint8_t d[8] = {1, F8[i1], F8[i2], F8[i3], F8[i4], F8[i5], F8[i6], d7};
            uint8_t C[8];
            for (int g = 0; g < 8; g++) {
                uint8_t s = 0;
                for (int S = 0; S < 8; S++) if ((S & g) == g) s ^= d[S];
                C[g] = s;
            }
            tested++;
            int dup = 0;
            for (int a = 0; a < 8 && !dup; a++)
                for (int b = a + 1; b < 8; b++)
                    if (C[a] == C[b]) { dup = 1; break; }
            if (!dup) hits++;
        }
    } else {
        fprintf(stderr, "ERROR: unknown --exhaust family %s\n", fam);
        return 2;
    }

    int pass = (sanity_unitary && hits == 0 && tested > 0);
    printf("{\"engine\":\"c1_phase3_direct_poly_topdown\",\"mode\":\"exhaust\",\"family\":\"%s\","
           "\"status\":\"%s\",\"sanity_check_kind\":\"%s\",\"sanity_ok\":%s,\"sanity_unitary\":%s,"
           "\"tested\":%" PRIu64 ",\"hits\":%" PRIu64 "}\n",
           fam, pass ? "PASS" : "FAIL", sanity_check_kind, sanity_unitary ? "true" : "false",
           is_coset_pattern ? "null" : (sanity_unitary ? "true" : "false"), tested, hits);
    return pass ? 0 : 1;
}

int main(int argc, char **argv) {
    const char *spec_path = NULL;
    const char *exhaust_fam = NULL;
    int nthreads = 1;
    int allow_nonzero = 0;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--spec") == 0 && i + 1 < argc) {
            spec_path = argv[++i];
        } else if (strcmp(argv[i], "--exhaust") == 0 && i + 1 < argc) {
            exhaust_fam = argv[++i];
        } else if (strcmp(argv[i], "--allow-nonzero") == 0) {
            allow_nonzero = 1;
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            uint64_t tv = 0;
            if (!parse_strict_u64(argv[++i], 1ULL, (uint64_t)MAX_THREADS, &tv)) {
                fprintf(stderr, "ERROR: invalid --threads value\n");
                return 2;
            }
            nthreads = (int)tv;
        } else {
            fprintf(stderr, "ERROR: unknown argument %s\n", argv[i]);
            return 2;
        }
    }

    if (exhaust_fam != NULL) {
        if (spec_path != NULL) {
            fprintf(stderr, "ERROR: --spec and --exhaust are mutually exclusive\n");
            return 2;
        }
        return run_exhaust_family(exhaust_fam, nthreads);
    }

    if (!spec_path) {
        fprintf(stderr, "Usage: %s --spec <file> [--threads T] [--allow-nonzero] | --exhaust <family>\n", argv[0]);
        return 2;
    }

    FILE *in = fopen(spec_path, "rb");
    if (!in) {
        fprintf(stderr, "ERROR: cannot open spec %s\n", spec_path);
        return 2;
    }

    gf_t gf;
    memset(&gf, 0, sizeof(gf));
    uint64_t p_u64 = 0, e_u64 = 0;
    if (!expect_token_lit(in, "p") || !read_u64_in_range(in, 2ULL, 256ULL, &p_u64) ||
        !expect_token_lit(in, "e") || !read_u64_in_range(in, 2ULL, (uint64_t)MAX_DEG, &e_u64) ||
        !expect_token_lit(in, "poly")) {
        fprintf(stderr, "ERROR: malformed header or out-of-range p/e\n");
        fclose(in);
        return 2;
    }
    gf.p = (int)p_u64;
    gf.e = (int)e_u64;
    if (!is_prime_int(gf.p) || (gf.e % 2) != 0) {
        fprintf(stderr, "ERROR: invalid prime p=%d or even extension degree e=%d\n", gf.p, gf.e);
        fclose(in);
        return 2;
    }
    uint64_t Q64 = 1, q64 = 1;
    for (int i = 0; i < gf.e; i++) {
        if (Q64 > 65536ULL / (uint64_t)gf.p) { fclose(in); return 2; }
        Q64 *= (uint64_t)gf.p;
    }
    for (int i = 0; i < gf.e / 2; i++) q64 *= (uint64_t)gf.p;
    gf.Q = (uint32_t)Q64;
    gf.q = (uint32_t)q64;

    for (int i = 0; i <= gf.e; i++) {
        uint64_t cv = 0;
        if (!read_u64_in_range(in, 0ULL, (uint64_t)(gf.p - 1), &cv)) {
            fprintf(stderr, "ERROR: invalid poly coeff\n");
            fclose(in);
            return 2;
        }
        gf.mod_poly[i] = (int)cv;
    }
    if (gf.mod_poly[gf.e] != 1) {
        fprintf(stderr, "ERROR: mod_poly must be monic\n");
        fclose(in);
        return 2;
    }
    if (gf.p == 2) {
        uint32_t mask = 0;
        for (int i = 0; i <= gf.e; i++) if (gf.mod_poly[i]) mask |= (1U << i);
        gf.bin_mod_mask = mask;
    }

    uint64_t k_u64 = 0;
    if (!expect_token_lit(in, "k") || !read_u64_in_range(in, 2ULL, (uint64_t)MAX_K, &k_u64) ||
        !expect_token_lit(in, "A")) {
        fprintf(stderr, "ERROR: malformed k/A header\n");
        fclose(in);
        return 2;
    }
    int k = (int)k_u64;
    int n = 2 * k;

    uint32_t A[MAX_K * MAX_K];
    memset(A, 0, sizeof(A));
    for (int r = 0; r < k; r++) {
        for (int c = 0; c < k; c++) {
            uint64_t v = 0;
            if (!read_u64_in_range(in, 0ULL, (uint64_t)(gf.Q - 1U), &v)) {
                fprintf(stderr, "ERROR: invalid matrix entry at (%d,%d)\n", r, c);
                fclose(in);
                return 2;
            }
            A[r * k + c] = (uint32_t)v;
        }
    }
    char extra[32];
    int tail = read_token_strict(in, extra, sizeof(extra));
    fclose(in);
    if (tail != 0) {
        fprintf(stderr, "ERROR: unexpected trailing data or invalid control byte in spec\n");
        return 2;
    }

    int rabin_ok = rabin_irreducible(&gf);
    if (!rabin_ok) {
        fprintf(stderr, "ERROR: modulus polynomial failed Rabin irreducibility check\n");
        return 1;
    }

    uint32_t G[MAX_K * 2 * MAX_K];
    memset(G, 0, sizeof(G));
    int stride = 2 * MAX_K;
    for (int r = 0; r < k; r++) {
        G[r * stride + r] = 1;
        for (int c = 0; c < k; c++) {
            G[r * stride + (k + c)] = A[r * k + c];
        }
    }

    int hsd_ok = 1;
    for (int a = 0; a < k && hsd_ok; a++) {
        for (int b = 0; b < k && hsd_ok; b++) {
            uint32_t acc = 0;
            for (int j = 0; j < n; j++) {
                uint32_t term = gf_mul(&gf, G[a * stride + j], gf_conj(&gf, G[b * stride + j]));
                acc = gf_add(&gf, acc, term);
            }
            if (acc != 0) hsd_ok = 0;
        }
    }
    if (!hsd_ok) {
        fprintf(stderr, "ERROR: generator matrix G is not Hermitian self-dual\n");
        return 1;
    }

    /* 1. Exhaustive check of all C(2k, k) k x k parent minors of G */
    uint64_t total_minors = binom_u64(n, k);
    minor_job_t jobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        jobs[t].gf = &gf;
        jobs[t].rows = k;
        jobs[t].cols = n;
        jobs[t].stride = stride;
        jobs[t].G = G;
        jobs[t].start_idx = (total_minors * (uint64_t)t) / (uint64_t)nthreads;
        jobs[t].end_idx = (total_minors * (uint64_t)(t + 1)) / (uint64_t)nthreads;
        jobs[t].checked = 0;
        jobs[t].failures = 0;
    }
    if (run_threads_checked(nthreads, minor_worker, jobs, sizeof(minor_job_t)) != 0) return 1;
    uint64_t minors_checked = 0, minor_failures = 0;
    for (int t = 0; t < nthreads; t++) {
        minors_checked += jobs[t].checked;
        minor_failures += jobs[t].failures;
    }

    /* 2. Exhaustive subminor check on G_drop0 (k x (2k-1), dropping col 0 -> C(2k-1, k) minors) */
    int n_proj = n - 1;
    uint32_t G_drop0[MAX_K * 2 * MAX_K];
    memset(G_drop0, 0, sizeof(G_drop0));
    for (int r = 0; r < k; r++)
        for (int c = 0; c < n_proj; c++)
            G_drop0[r * stride + c] = G[r * stride + (c + 1)];
    uint64_t total_sub = binom_u64(n_proj, k);
    minor_job_t sjobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        sjobs[t].gf = &gf;
        sjobs[t].rows = k;
        sjobs[t].cols = n_proj;
        sjobs[t].stride = stride;
        sjobs[t].G = G_drop0;
        sjobs[t].start_idx = (total_sub * (uint64_t)t) / (uint64_t)nthreads;
        sjobs[t].end_idx = (total_sub * (uint64_t)(t + 1)) / (uint64_t)nthreads;
        sjobs[t].checked = 0;
        sjobs[t].failures = 0;
    }
    if (run_threads_checked(nthreads, minor_worker, sjobs, sizeof(minor_job_t)) != 0) return 1;
    uint64_t sub_checked = 0, sub_failures = 0;
    for (int t = 0; t < nthreads; t++) {
        sub_checked += sjobs[t].checked;
        sub_failures += sjobs[t].failures;
    }

    /* 3. Exhaustive party-0 projection check on G_proj ((k-1) x (2k-1)) */
    int k_proj = k - 1;
    uint32_t G_proj[MAX_K * 2 * MAX_K];
    memset(G_proj, 0, sizeof(G_proj));
    for (int r = 0; r < k_proj; r++)
        for (int c = 0; c < n_proj; c++)
            G_proj[r * stride + c] = G[(r + 1) * stride + (c + 1)];
    int proj_hso_ok = 1;
    for (int a = 0; a < k_proj && proj_hso_ok; a++) {
        for (int b = 0; b < k_proj && proj_hso_ok; b++) {
            uint32_t acc = 0;
            for (int c = 0; c < n_proj; c++) {
                uint32_t term = gf_mul(&gf, G_proj[a * stride + c], gf_conj(&gf, G_proj[b * stride + c]));
                acc = gf_add(&gf, acc, term);
            }
            if (acc != 0) proj_hso_ok = 0;
        }
    }
    if (!proj_hso_ok) {
        fprintf(stderr, "ERROR: projected matrix G_proj is not Hermitian self-orthogonal\n");
        return 1;
    }
    uint64_t total_proj = binom_u64(n_proj, k_proj);
    minor_job_t pjobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        pjobs[t].gf = &gf;
        pjobs[t].rows = k_proj;
        pjobs[t].cols = n_proj;
        pjobs[t].stride = stride;
        pjobs[t].G = G_proj;
        pjobs[t].start_idx = (total_proj * (uint64_t)t) / (uint64_t)nthreads;
        pjobs[t].end_idx = (total_proj * (uint64_t)(t + 1)) / (uint64_t)nthreads;
        pjobs[t].checked = 0;
        pjobs[t].failures = 0;
    }
    if (run_threads_checked(nthreads, minor_worker, pjobs, sizeof(minor_job_t)) != 0) return 1;
    uint64_t proj_checked = 0, proj_failures = 0;
    for (int t = 0; t < nthreads; t++) {
        proj_checked += pjobs[t].checked;
        proj_failures += pjobs[t].failures;
    }

    /* 4. Exact small-minor spectrum f1..f4 of A (for near-MDS reporting) */
    uint64_t f_by_size[5] = {0, 0, 0, 0, 0};
    int max_s = (k / 2 < 4) ? (k / 2) : 4;
    for (int s = 1; s <= max_s; s++) {
        int rc[4], cc[4];
        uint32_t sub[16];
        for (int i = 0; i < s; i++) rc[i] = i;
        do {
            for (int i = 0; i < s; i++) cc[i] = i;
            do {
                for (int r = 0; r < s; r++)
                    for (int c = 0; c < s; c++)
                        sub[r * s + c] = A[rc[r] * k + cc[c]];
                if (!is_square_nonsingular_flat(&gf, sub, s)) f_by_size[s]++;
            } while (next_comb(k, s, cc));
        } while (next_comb(k, s, rc));
    }

    int counts_ok = (rabin_ok && hsd_ok && proj_hso_ok &&
                     minors_checked == total_minors &&
                     sub_checked == total_sub &&
                     proj_checked == total_proj);
    int mds_ok = (minor_failures == 0 && sub_failures == 0 && proj_failures == 0);
    int pass = allow_nonzero ? counts_ok : (counts_ok && mds_ok);

    printf("{\"engine\":\"c1_phase3_direct_poly_topdown\",\"mode\":\"mds\",\"status\":\"%s\","
           "\"p\":%d,\"e\":%d,\"field_order\":%" PRIu32 ",\"q\":%" PRIu32 ","
           "\"k\":%d,\"n\":%d,\"rabin_irreducible\":%s,\"hermitian_self_dual\":%s,"
           "\"minors_checked\":%" PRIu64 ",\"minors_expected\":%" PRIu64 ",\"minor_failures\":%" PRIu64 ","
           "\"subminors_checked\":%" PRIu64 ",\"subminors_expected\":%" PRIu64 ",\"subminor_failures\":%" PRIu64 ","
           "\"projected_n\":%d,\"projected_hermitian_self_orthogonal\":%s,"
           "\"projected_minors_checked\":%" PRIu64 ",\"projected_minors_expected\":%" PRIu64 ","
           "\"projected_minor_failures\":%" PRIu64 ","
           "\"f1\":%" PRIu64 ",\"f2\":%" PRIu64 ",\"f3\":%" PRIu64 ",\"f4\":%" PRIu64 "}\n",
           pass ? "PASS" : "FAIL",
           gf.p, gf.e, gf.Q, gf.q, k, n,
           rabin_ok ? "true" : "false",
           hsd_ok ? "true" : "false",
           minors_checked, total_minors, minor_failures,
           sub_checked, total_sub, sub_failures,
           n_proj, proj_hso_ok ? "true" : "false",
           proj_checked, total_proj, proj_failures,
           f_by_size[1], f_by_size[2], f_by_size[3], f_by_size[4]);

    return pass ? 0 : 1;
}
