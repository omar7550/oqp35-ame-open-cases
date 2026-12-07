/*
 * Phase 2 Engine C1: Independent direct-polynomial, top-down exhaustive certifier
 * for Hermitian self-dual MDS [2k, k, k+1]_{q^2} codes (AME(2k, q)) and their
 * party-0 projections [[2k-1, 0, k]]_q (AME(2k-1, q)).
 *
 * Algorithmic independence from C2:
 *   - Finite-field arithmetic via direct polynomial multiplication modulo f(x) over F_p
 *     (no discrete log/exp tables), with explicit Rabin irreducibility verification.
 *   - Direct Hermitian self-duality check G * G^dagger = 0 on full k x (2k) matrix G = [I_k | A].
 *   - Exhaustive top-down Gaussian elimination across all C(2k, k) k x k minors of G.
 *   - Exhaustive party-0 projection check across all C(2k-1, k-1) (k-1) x (k-1) minors
 *     of the projected Hermitian self-orthogonal generator matrix G_proj.
 *
 * Strict build:
 *   gcc -std=c11 -O3 -Wall -Wextra -Werror -DNDEBUG \
 *       -fsanitize=undefined -fno-sanitize-recover=all -pthread \
 *       scripts/oqp35_ame_phase2_verify_c1.c -o verify_c1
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
            int val = prod[i - gf->e + j] - c * gf->mod_poly[j];
            val %= gf->p;
            if (val < 0) val += gf->p;
            prod[i - gf->e + j] = val;
        }
    }
    return pack_elem(gf, prod);
}

static uint32_t gf_pow(const gf_t *gf, uint32_t base, uint64_t exp) {
    uint32_t res = 1;
    uint32_t cur = base;
    while (exp > 0) {
        if (exp & 1ULL) res = gf_mul(gf, res, cur);
        cur = gf_mul(gf, cur, cur);
        exp >>= 1;
    }
    return res;
}

static uint32_t gf_inv(const gf_t *gf, uint32_t a) {
    if (a == 0) return 0;
    return gf_pow(gf, a, (uint64_t)gf->Q - 2ULL);
}

static uint32_t gf_conj(const gf_t *gf, uint32_t a) {
    return gf_pow(gf, a, (uint64_t)gf->q);
}

/* Rabin irreducibility test over F_p for monic polynomial mod_poly of degree e. */
static int poly_deg_fp(const int *a, int maxd) {
    for (int i = maxd; i >= 0; i--) {
        if (a[i] != 0) return i;
    }
    return -1;
}

static void poly_mod_fp(int *a, int maxd_a, const int *b, int deg_b, int p) {
    int inv_lead = mod_inv_p(b[deg_b], p);
    for (int i = maxd_a; i >= deg_b; i--) {
        if (a[i] == 0) continue;
        int fac = (a[i] * inv_lead) % p;
        for (int j = 0; j <= deg_b; j++) {
            int v = (a[i - deg_b + j] - fac * b[j]) % p;
            if (v < 0) v += p;
            a[i - deg_b + j] = v;
        }
    }
}

static int poly_gcd_deg_fp(const int *a_in, int da_in, const int *b_in, int db_in, int p) {
    int a[MAX_DEG + 1], b[MAX_DEG + 1];
    memset(a, 0, sizeof(a));
    memset(b, 0, sizeof(b));
    for (int i = 0; i <= da_in; i++) a[i] = a_in[i];
    for (int i = 0; i <= db_in; i++) b[i] = b_in[i];
    int da = poly_deg_fp(a, MAX_DEG);
    int db = poly_deg_fp(b, MAX_DEG);
    while (db >= 0) {
        poly_mod_fp(a, da, b, db, p);
        da = poly_deg_fp(a, MAX_DEG);
        int tmp[MAX_DEG + 1];
        memcpy(tmp, a, sizeof(tmp));
        memcpy(a, b, sizeof(a));
        memcpy(b, tmp, sizeof(b));
        int dt = da; da = db; db = dt;
    }
    return da;
}

static int check_rabin_irreducible(const gf_t *gf) {
    if (gf->e < 2 || (gf->e % 2) != 0) return 0;
    if (gf->mod_poly[gf->e] != 1) return 0;
    /* Compute x^(p^k) mod f(x) iteratively via repeated p-th power in gf_t. */
    uint32_t x_elem = (uint32_t)gf->p; /* polynomial x = 0 + 1*x */
    uint32_t cur = x_elem;
    int primes[16], np = 0;
    int tmp_e = gf->e;
    for (int d = 2; d * d <= tmp_e; d++) {
        if (tmp_e % d == 0) {
            primes[np++] = d;
            while (tmp_e % d == 0) tmp_e /= d;
        }
    }
    if (tmp_e > 1) primes[np++] = tmp_e;

    for (int step = 1; step <= gf->e; step++) {
        cur = gf_pow(gf, cur, (uint64_t)gf->p);
        for (int pi = 0; pi < np; pi++) {
            if (step == gf->e / primes[pi]) {
                uint32_t diff = gf_sub(gf, cur, x_elem);
                int diff_poly[MAX_DEG + 1];
                memset(diff_poly, 0, sizeof(diff_poly));
                unpack_elem(gf, diff, diff_poly);
                int dd = poly_deg_fp(diff_poly, gf->e - 1);
                if (dd < 0) return 0;
                if (poly_gcd_deg_fp(gf->mod_poly, gf->e, diff_poly, dd, gf->p) != 0) {
                    return 0;
                }
            }
        }
    }
    return cur == x_elem;
}

static uint64_t binom_u64(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    uint64_t r = 1;
    for (int i = 1; i <= k; i++) {
        r = (r * (uint64_t)(n - k + i)) / (uint64_t)i;
    }
    return r;
}

static void unrank_comb(int n, int k, uint64_t idx, int out[MAX_K]) {
    int x = 0;
    for (int i = 0; i < k; i++) {
        while (1) {
            uint64_t c = binom_u64(n - x - 1, k - i - 1);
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

static int next_comb(int n, int k, int c[MAX_K]) {
    int i = k - 1;
    while (i >= 0 && c[i] == n - k + i) i--;
    if (i < 0) return 0;
    c[i]++;
    for (int j = i + 1; j < k; j++) c[j] = c[j - 1] + 1;
    return 1;
}

/* Top-down Gaussian elimination check: returns 1 if full rank d, 0 if singular. */
static int is_full_rank_topdown(const gf_t *gf, int d, uint32_t M[MAX_K][MAX_K]) {
    for (int col = 0; col < d; col++) {
        int piv = -1;
        for (int r = col; r < d; r++) {
            if (M[r][col] != 0) { piv = r; break; }
        }
        if (piv < 0) return 0;
        if (piv != col) {
            for (int j = col; j < d; j++) {
                uint32_t t = M[col][j];
                M[col][j] = M[piv][j];
                M[piv][j] = t;
            }
        }
        uint32_t inv_p = gf_inv(gf, M[col][col]);
        for (int r = col + 1; r < d; r++) {
            uint32_t v = M[r][col];
            if (v == 0) continue;
            uint32_t fac = gf_mul(gf, v, inv_p);
            for (int j = col + 1; j < d; j++) {
                uint32_t term = gf_mul(gf, fac, M[col][j]);
                M[r][j] = gf_sub(gf, M[r][j], term);
            }
        }
    }
    return 1;
}

typedef struct {
    const gf_t *gf;
    int rows;
    int cols;
    const uint32_t *G;
    uint64_t start_idx;
    uint64_t end_idx;
    uint64_t checked;
    uint64_t failures;
} minor_job_t;

static void *minor_worker(void *arg) {
    minor_job_t *job = (minor_job_t *)arg;
    if (job->start_idx >= job->end_idx) return NULL;
    int d = job->rows;
    int n = job->cols;
    int comb[MAX_K];
    unrank_comb(n, d, job->start_idx, comb);
    uint32_t M[MAX_K][MAX_K];
    uint64_t count = job->end_idx - job->start_idx;
    for (uint64_t step = 0; step < count; step++) {
        for (int r = 0; r < d; r++) {
            for (int c = 0; c < d; c++) {
                M[r][c] = job->G[r * (2 * MAX_K) + comb[c]];
            }
        }
        if (!is_full_rank_topdown(job->gf, d, M)) {
            job->failures++;
        }
        job->checked++;
        if (step + 1 < count) {
            if (!next_comb(n, d, comb)) break;
        }
    }
    return NULL;
}

static int run_threads_checked(int nthreads, void *(*fn)(void *), minor_job_t *jobs) {
    pthread_t th[MAX_THREADS];
    int created = 0;
    for (int t = 0; t < nthreads; t++) {
        int rc = pthread_create(&th[t], NULL, fn, &jobs[t]);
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

int main(int argc, char **argv) {
    const char *spec_path = NULL;
    int nthreads = 1;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--spec") == 0 && i + 1 < argc) {
            spec_path = argv[++i];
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
    if (!spec_path) {
        fprintf(stderr, "Usage: %s --spec <file> [--threads T]\n", argv[0]);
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
        Q64 *= (uint64_t)gf.p;
        if (i < gf.e / 2) q64 *= (uint64_t)gf.p;
        if (Q64 > 65536ULL) {
            fprintf(stderr, "ERROR: field order exceeds supported range\n");
            fclose(in);
            return 2;
        }
    }
    gf.Q = (uint32_t)Q64;
    gf.q = (uint32_t)q64;

    for (int i = 0; i <= gf.e; i++) {
        uint64_t c_u64 = 0;
        if (!read_u64_in_range(in, 0ULL, (uint64_t)(gf.p - 1), &c_u64)) {
            fprintf(stderr, "ERROR: invalid modulus polynomial coefficient\n");
            fclose(in);
            return 2;
        }
        gf.mod_poly[i] = (int)c_u64;
    }
    if (gf.p == 2) {
        uint32_t mask = 0;
        for (int i = 0; i <= gf.e; i++) {
            if (gf.mod_poly[i]) mask |= (1U << i);
        }
        gf.bin_mod_mask = mask;
    }

    uint64_t k_u64 = 0;
    if (!expect_token_lit(in, "k") || !read_u64_in_range(in, 2ULL, (uint64_t)MAX_K, &k_u64) ||
        !expect_token_lit(in, "A")) {
        fprintf(stderr, "ERROR: invalid k or missing A tag\n");
        fclose(in);
        return 2;
    }
    int k = (int)k_u64;

    uint32_t A[MAX_K][MAX_K];
    memset(A, 0, sizeof(A));
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < k; j++) {
            uint64_t v = 0;
            if (!read_u64_in_range(in, 0ULL, (uint64_t)(gf.Q - 1U), &v)) {
                fprintf(stderr, "ERROR: invalid matrix entry at (%d,%d)\n", i, j);
                fclose(in);
                return 2;
            }
            A[i][j] = (uint32_t)v;
        }
    }

    char extra[32] = {0};
    if (read_token_strict(in, extra, sizeof(extra)) != 0) {
        fprintf(stderr, "ERROR: trailing garbage token\n");
        fclose(in);
        return 2;
    }
    fclose(in);

    int rabin_ok = check_rabin_irreducible(&gf);
    if (!rabin_ok) {
        fprintf(stderr, "ERROR: modulus polynomial failed Rabin irreducibility test\n");
        return 1;
    }

    int n = 2 * k;
    uint32_t G[MAX_K * 2 * MAX_K];
    memset(G, 0, sizeof(G));
    for (int i = 0; i < k; i++) {
        G[i * (2 * MAX_K) + i] = 1;
        for (int j = 0; j < k; j++) {
            G[i * (2 * MAX_K) + (k + j)] = A[i][j];
        }
    }

    /* Verify exact Hermitian self-duality G * G^dagger == 0. */
    int hsd_ok = 1;
    for (int a = 0; a < k && hsd_ok; a++) {
        for (int b = 0; b < k && hsd_ok; b++) {
            uint32_t acc = 0;
            for (int j = 0; j < n; j++) {
                uint32_t term = gf_mul(&gf, G[a * (2 * MAX_K) + j], gf_conj(&gf, G[b * (2 * MAX_K) + j]));
                acc = gf_add(&gf, acc, term);
            }
            if (acc != 0) hsd_ok = 0;
        }
    }
    if (!hsd_ok) {
        fprintf(stderr, "ERROR: generator matrix G is not Hermitian self-dual\n");
        return 1;
    }

    /* Exhaustive check of all C(2k, k) k x k minors of G. */
    uint64_t total_minors = binom_u64(n, k);
    minor_job_t jobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        jobs[t].gf = &gf;
        jobs[t].rows = k;
        jobs[t].cols = n;
        jobs[t].G = G;
        jobs[t].start_idx = (total_minors * (uint64_t)t) / (uint64_t)nthreads;
        jobs[t].end_idx = (total_minors * (uint64_t)(t + 1)) / (uint64_t)nthreads;
        jobs[t].checked = 0;
        jobs[t].failures = 0;
    }
    if (run_threads_checked(nthreads, minor_worker, jobs) != 0) return 1;
    uint64_t minors_checked = 0, minor_failures = 0;
    for (int t = 0; t < nthreads; t++) {
        minors_checked += jobs[t].checked;
        minor_failures += jobs[t].failures;
    }

    /* Party-0 projection: rows 1..k-1 of G have 0 in column 0, so dropping col 0 and row 0
     * yields the (k-1) x (2k-1) generator matrix G_proj of the shortened Hermitian
     * self-orthogonal [2k-1, k-1, >= k+1]_{q^2} code -> [[2k-1, 0, k]]_q = AME(2k-1, q). */
    int n_proj = n - 1;
    int k_proj = k - 1;
    uint32_t G_proj[MAX_K * 2 * MAX_K];
    memset(G_proj, 0, sizeof(G_proj));
    for (int r = 0; r < k_proj; r++) {
        for (int c = 0; c < n_proj; c++) {
            G_proj[r * (2 * MAX_K) + c] = G[(r + 1) * (2 * MAX_K) + (c + 1)];
        }
    }

    int proj_hso_ok = 1;
    for (int a = 0; a < k_proj && proj_hso_ok; a++) {
        for (int b = 0; b < k_proj && proj_hso_ok; b++) {
            uint32_t acc = 0;
            for (int c = 0; c < n_proj; c++) {
                uint32_t term = gf_mul(&gf, G_proj[a * (2 * MAX_K) + c], gf_conj(&gf, G_proj[b * (2 * MAX_K) + c]));
                acc = gf_add(&gf, acc, term);
            }
            if (acc != 0) proj_hso_ok = 0;
        }
    }
    if (!proj_hso_ok) {
        fprintf(stderr, "ERROR: projected generator matrix G_proj is not Hermitian self-orthogonal\n");
        return 1;
    }

    uint64_t total_proj = binom_u64(n_proj, k_proj);
    minor_job_t pjobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        pjobs[t].gf = &gf;
        pjobs[t].rows = k_proj;
        pjobs[t].cols = n_proj;
        pjobs[t].G = G_proj;
        pjobs[t].start_idx = (total_proj * (uint64_t)t) / (uint64_t)nthreads;
        pjobs[t].end_idx = (total_proj * (uint64_t)(t + 1)) / (uint64_t)nthreads;
        pjobs[t].checked = 0;
        pjobs[t].failures = 0;
    }
    if (run_threads_checked(nthreads, minor_worker, pjobs) != 0) return 1;
    uint64_t proj_checked = 0, proj_failures = 0;
    for (int t = 0; t < nthreads; t++) {
        proj_checked += pjobs[t].checked;
        proj_failures += pjobs[t].failures;
    }

    int pass = (rabin_ok && hsd_ok && proj_hso_ok &&
                minors_checked == total_minors && minor_failures == 0 &&
                proj_checked == total_proj && proj_failures == 0);

    printf("{\"engine\":\"c1_phase2_direct_poly_topdown\",\"status\":\"%s\","
           "\"p\":%d,\"e\":%d,\"field_order\":%" PRIu32 ",\"q\":%" PRIu32 ","
           "\"k\":%d,\"n\":%d,\"rabin_irreducible\":%s,\"hermitian_self_dual\":%s,"
           "\"minors_checked\":%" PRIu64 ",\"minors_expected\":%" PRIu64 ",\"minor_failures\":%" PRIu64 ","
           "\"projected_n\":%d,\"projected_hermitian_self_orthogonal\":%s,"
           "\"projected_minors_checked\":%" PRIu64 ",\"projected_minors_expected\":%" PRIu64 ","
           "\"projected_minor_failures\":%" PRIu64 "}\n",
           pass ? "PASS" : "FAIL",
           gf.p, gf.e, gf.Q, gf.q, k, n,
           rabin_ok ? "true" : "false",
           hsd_ok ? "true" : "false",
           minors_checked, total_minors, minor_failures,
           n_proj, proj_hso_ok ? "true" : "false",
           proj_checked, total_proj, proj_failures);

    return pass ? 0 : 1;
}
