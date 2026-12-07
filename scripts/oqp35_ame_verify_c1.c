/*
 * Engine 1 (C11, direct polynomial arithmetic + Rabin irreducibility +
 * top-down Gaussian elimination + Gray-code weight enumeration) for exact
 * certification of IQOQI OQP #35 AME witnesses:
 *   --mode mds   : [2k, k, k+1]_{q^2} Hermitian self-dual MDS + projected [[2k-1, 0, k]]_q
 *   --mode graph : [[n, 0, floor(n/2)+1]]_q F_q-graph / stabilizer AME state
 *   --mode iso   : (N, 2^r, w_min) binary symplectic isotropic stabilizer subcode
 *
 * Build flags:
 *   gcc -std=c11 -O3 -Wall -Wextra -Werror -DNDEBUG \
 *       -fsanitize=undefined -fno-sanitize-recover=all -pthread \
 *       scripts/oqp35_ame_verify_c1.c -o <bin>
 */

#include <errno.h>
#include <inttypes.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_DEG 16
#define MAX_K 16
#define MAX_N 26
#define MAX_ISO_N 30
#define MAX_ISO_R 18
#define MAX_THREADS 16

typedef struct {
    int p;
    int e;
    int f_half; /* e / 2 for MDS mode; unused in graph mode */
    uint32_t order;
    uint32_t q_sub; /* p^(e/2) for MDS mode */
    int mod_poly[MAX_DEG + 1]; /* monic degree e */
} field_t;

static int fp_add(int a, int b, int p) {
    int s = a + b;
    return s >= p ? s - p : s;
}

static int fp_sub(int a, int b, int p) {
    int s = a - b;
    return s < 0 ? s + p : s;
}

static int fp_mul(int a, int b, int p) {
    return (int)(((int64_t)a * (int64_t)b) % p);
}

static int fp_inv(int a, int p) {
    if (a <= 0 || a >= p) return -1;
    int t = 0, newt = 1;
    int r = p, newr = a;
    while (newr != 0) {
        int q = r / newr;
        int tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    if (r != 1) return -1;
    if (t < 0) t += p;
    return t;
}

static int is_prime_int(int n) {
    if (n < 2) return 0;
    for (int d = 2; d * d <= n; d++) {
        if (n % d == 0) return 0;
    }
    return 1;
}

static void poly_trim(int *deg, const int *c) {
    while (*deg > 0 && c[*deg] == 0) (*deg)--;
}

static void poly_mod_mul(
    const int *a, int da, const int *b, int db,
    const int *modp, int dm, int p,
    int *out, int *dout
) {
    int tmp[2 * MAX_DEG + 4];
    memset(tmp, 0, sizeof(tmp));
    for (int i = 0; i <= da; i++) {
        if (a[i] == 0) continue;
        for (int j = 0; j <= db; j++) {
            if (b[j] == 0) continue;
            tmp[i + j] = fp_add(tmp[i + j], fp_mul(a[i], b[j], p), p);
        }
    }
    int dt = da + db;
    poly_trim(&dt, tmp);
    int inv_lead = fp_inv(modp[dm], p);
    for (int i = dt; i >= dm; i--) {
        int coeff = tmp[i];
        if (coeff == 0) continue;
        int fac = fp_mul(coeff, inv_lead, p);
        for (int j = 0; j <= dm; j++) {
            tmp[i - dm + j] = fp_sub(tmp[i - dm + j], fp_mul(fac, modp[j], p), p);
        }
    }
    int rd = dm - 1;
    if (rd < 0) rd = 0;
    poly_trim(&rd, tmp);
    memset(out, 0, (size_t)(MAX_DEG + 1) * sizeof(int));
    for (int i = 0; i <= rd; i++) out[i] = tmp[i];
    *dout = rd;
}

static void poly_gcd(
    const int *a_in, int da_in, const int *b_in, int db_in, int p,
    int *out, int *dout
) {
    int a[MAX_DEG + 2], b[MAX_DEG + 2];
    memset(a, 0, sizeof(a));
    memset(b, 0, sizeof(b));
    memcpy(a, a_in, (size_t)(da_in + 1) * sizeof(int));
    memcpy(b, b_in, (size_t)(db_in + 1) * sizeof(int));
    int da = da_in, db = db_in;
    poly_trim(&da, a);
    poly_trim(&db, b);
    while (!(db == 0 && b[0] == 0)) {
        int inv_lb = fp_inv(b[db], p);
        while (da >= db && !(da == 0 && a[0] == 0)) {
            int shift = da - db;
            int fac = fp_mul(a[da], inv_lb, p);
            for (int j = 0; j <= db; j++) {
                a[shift + j] = fp_sub(a[shift + j], fp_mul(fac, b[j], p), p);
            }
            poly_trim(&da, a);
        }
        int tmp[MAX_DEG + 2];
        memcpy(tmp, a, sizeof(a));
        memcpy(a, b, sizeof(b));
        memcpy(b, tmp, sizeof(b));
        int td = da; da = db; db = td;
    }
    if (!(da == 0 && a[0] == 0)) {
        int inv_la = fp_inv(a[da], p);
        for (int i = 0; i <= da; i++) a[i] = fp_mul(a[i], inv_la, p);
    }
    memcpy(out, a, (size_t)(da + 1) * sizeof(int));
    *dout = da;
}

/* Rabin irreducibility test for monic f of degree e over F_p */
static int rabin_is_irreducible(const int *f, int e, int p) {
    if (e < 1 || e > MAX_DEG || f[e] != 1) return 0;
    if (e == 1) return 1;
    int primes[16], nprimes = 0;
    int rem = e;
    for (int d = 2; d * d <= rem; d++) {
        if (rem % d == 0) {
            primes[nprimes++] = d;
            while (rem % d == 0) rem /= d;
        }
    }
    if (rem > 1) primes[nprimes++] = rem;

    int xp[MAX_DEG + 1];
    memset(xp, 0, sizeof(xp));
    xp[1] = 1;

    int cur[MAX_DEG + 1], dcur = 1;
    memcpy(cur, xp, sizeof(xp));

    for (int step = 1; step <= e; step++) {
        /* Raise cur to p-th power mod f via repeated squaring */
        int base[MAX_DEG + 1], dbase = dcur;
        memcpy(base, cur, sizeof(cur));
        int res[MAX_DEG + 1], dres = 0;
        memset(res, 0, sizeof(res));
        res[0] = 1;
        int exp_rem = p;
        while (exp_rem > 0) {
            if (exp_rem & 1) {
                int nxt[MAX_DEG + 1], dnxt = 0;
                poly_mod_mul(res, dres, base, dbase, f, e, p, nxt, &dnxt);
                memcpy(res, nxt, sizeof(res));
                dres = dnxt;
            }
            exp_rem >>= 1;
            if (exp_rem > 0) {
                int sq[MAX_DEG + 1], dsq = 0;
                poly_mod_mul(base, dbase, base, dbase, f, e, p, sq, &dsq);
                memcpy(base, sq, sizeof(base));
                dbase = dsq;
            }
        }
        memcpy(cur, res, sizeof(cur));
        dcur = dres;

        for (int pi = 0; pi < nprimes; pi++) {
            if (step == e / primes[pi]) {
                int diff[MAX_DEG + 1];
                memcpy(diff, cur, sizeof(diff));
                diff[1] = fp_sub(diff[1], 1, p);
                int dd = dcur > 1 ? dcur : 1;
                poly_trim(&dd, diff);
                int g[MAX_DEG + 2], dg = 0;
                poly_gcd(f, e, diff, dd, p, g, &dg);
                if (dg != 0 || g[0] != 1) return 0;
            }
        }
    }
    if (dcur != 1 || cur[0] != 0 || cur[1] != 1) return 0;
    return 1;
}

static void unpack_elem(const field_t *F, uint32_t x, int *c) {
    uint32_t v = x;
    for (int i = 0; i < F->e; i++) {
        c[i] = (int)(v % (uint32_t)F->p);
        v /= (uint32_t)F->p;
    }
}

static uint32_t pack_elem(const field_t *F, const int *c) {
    uint32_t v = 0;
    for (int i = F->e - 1; i >= 0; i--) {
        v = v * (uint32_t)F->p + (uint32_t)c[i];
    }
    return v;
}

static uint32_t f_add(const field_t *F, uint32_t a, uint32_t b) {
    if (F->p == 2) return a ^ b;
    int ca[MAX_DEG], cb[MAX_DEG], cc[MAX_DEG];
    unpack_elem(F, a, ca);
    unpack_elem(F, b, cb);
    for (int i = 0; i < F->e; i++) cc[i] = fp_add(ca[i], cb[i], F->p);
    return pack_elem(F, cc);
}

static uint32_t f_sub(const field_t *F, uint32_t a, uint32_t b) {
    if (F->p == 2) return a ^ b;
    int ca[MAX_DEG], cb[MAX_DEG], cc[MAX_DEG];
    unpack_elem(F, a, ca);
    unpack_elem(F, b, cb);
    for (int i = 0; i < F->e; i++) cc[i] = fp_sub(ca[i], cb[i], F->p);
    return pack_elem(F, cc);
}

static uint32_t f_mul(const field_t *F, uint32_t a, uint32_t b) {
    if (a == 0 || b == 0) return 0;
    int ca[MAX_DEG + 1], cb[MAX_DEG + 1], cc[MAX_DEG + 1];
    memset(ca, 0, sizeof(ca));
    memset(cb, 0, sizeof(cb));
    unpack_elem(F, a, ca);
    unpack_elem(F, b, cb);
    int da = F->e - 1, db = F->e - 1, dc = 0;
    poly_trim(&da, ca);
    poly_trim(&db, cb);
    poly_mod_mul(ca, da, cb, db, F->mod_poly, F->e, F->p, cc, &dc);
    return pack_elem(F, cc);
}

static uint32_t f_pow(const field_t *F, uint32_t a, uint64_t exp) {
    uint32_t res = 1;
    uint32_t base = a;
    while (exp > 0) {
        if (exp & 1ULL) res = f_mul(F, res, base);
        exp >>= 1;
        if (exp > 0) base = f_mul(F, base, base);
    }
    return res;
}

static uint32_t f_inv(const field_t *F, uint32_t a) {
    if (a == 0) return 0;
    return f_pow(F, a, (uint64_t)F->order - 2ULL);
}

static uint32_t f_conj(const field_t *F, uint32_t a) {
    return f_pow(F, a, (uint64_t)F->q_sub);
}

/* Fast direct-polynomial arithmetic specialization for e == 2 (w^2 + c1 w + c0 = 0)
 * and p == 2 (bit-polynomial arithmetic) — STILL pure direct polynomial arithmetic (no log/exp!).
 */
typedef struct {
    int mode; /* 0: generic, 1: p==2 bit-poly, 2: e==2 quadratic direct */
    field_t F;
    uint32_t mod_mask; /* for p==2 */
    int c0_neg, c1_neg; /* w^2 = c1_neg*w + c0_neg mod p */
    uint32_t *inv_tbl; /* optional precomputed direct-poly inverse table */
    uint32_t *conj_tbl;
} fast_poly_t;

static void init_fast_poly(fast_poly_t *fp, const field_t *F, int need_conj) {
    memset(fp, 0, sizeof(*fp));
    fp->F = *F;
    if (F->p == 2 && F->e <= 12) {
        fp->mode = 1;
        uint32_t m = 0;
        for (int i = 0; i <= F->e; i++) if (F->mod_poly[i]) m |= (1U << i);
        fp->mod_mask = m;
    } else if (F->e == 2) {
        fp->mode = 2;
        fp->c0_neg = (F->p - F->mod_poly[0]) % F->p;
        fp->c1_neg = (F->p - F->mod_poly[1]) % F->p;
    } else {
        fp->mode = 0;
    }
    fp->inv_tbl = (uint32_t *)malloc((size_t)F->order * sizeof(uint32_t));
    if (!fp->inv_tbl) { fprintf(stderr, "OOM inv_tbl\n"); exit(EXIT_FAILURE); }
    fp->inv_tbl[0] = 0;
    for (uint32_t a = 1; a < F->order; a++) fp->inv_tbl[a] = f_inv(F, a);
    if (need_conj) {
        fp->conj_tbl = (uint32_t *)malloc((size_t)F->order * sizeof(uint32_t));
        if (!fp->conj_tbl) { fprintf(stderr, "OOM conj_tbl\n"); exit(EXIT_FAILURE); }
        for (uint32_t a = 0; a < F->order; a++) fp->conj_tbl[a] = f_conj(F, a);
    }
}

static void free_fast_poly(fast_poly_t *fp) {
    free(fp->inv_tbl);
    free(fp->conj_tbl);
    fp->inv_tbl = NULL;
    fp->conj_tbl = NULL;
}

static inline uint32_t fp_fast_add(const fast_poly_t *fp, uint32_t a, uint32_t b) {
    if (fp->mode == 1) return a ^ b;
    if (fp->mode == 2) {
        uint32_t p = (uint32_t)fp->F.p;
        uint32_t a0 = a % p, a1 = a / p;
        uint32_t b0 = b % p, b1 = b / p;
        uint32_t s0 = a0 + b0; if (s0 >= p) s0 -= p;
        uint32_t s1 = a1 + b1; if (s1 >= p) s1 -= p;
        return s0 + s1 * p;
    }
    return f_add(&fp->F, a, b);
}

static inline uint32_t fp_fast_sub(const fast_poly_t *fp, uint32_t a, uint32_t b) {
    if (fp->mode == 1) return a ^ b;
    if (fp->mode == 2) {
        uint32_t p = (uint32_t)fp->F.p;
        uint32_t a0 = a % p, a1 = a / p;
        uint32_t b0 = b % p, b1 = b / p;
        uint32_t s0 = a0 >= b0 ? a0 - b0 : a0 + p - b0;
        uint32_t s1 = a1 >= b1 ? a1 - b1 : a1 + p - b1;
        return s0 + s1 * p;
    }
    return f_sub(&fp->F, a, b);
}

static inline uint32_t fp_fast_mul(const fast_poly_t *fp, uint32_t a, uint32_t b) {
    if (a == 0 || b == 0) return 0;
    if (fp->mode == 1) {
        uint32_t r = 0, aa = a, bb = b, hi = 1U << fp->F.e, mm = fp->mod_mask;
        while (bb) {
            if (bb & 1U) r ^= aa;
            aa <<= 1;
            if (aa & hi) aa ^= mm;
            bb >>= 1;
        }
        return r;
    }
    if (fp->mode == 2) {
        uint32_t p = (uint32_t)fp->F.p;
        uint64_t a0 = a % p, a1 = a / p;
        uint64_t b0 = b % p, b1 = b / p;
        uint64_t t2 = (a1 * b1) % p;
        uint64_t r0 = (a0 * b0 + t2 * (uint64_t)fp->c0_neg) % p;
        uint64_t r1 = (a0 * b1 + a1 * b0 + t2 * (uint64_t)fp->c1_neg) % p;
        return (uint32_t)(r0 + r1 * p);
    }
    return f_mul(&fp->F, a, b);
}

/* Top-down left-to-right Gaussian elimination for full row rank of R x C matrix (R <= C <= MAX_N) */
static int full_row_rank_topdown(const fast_poly_t *fp, uint32_t M[MAX_N][MAX_N], int R, int C) {
    int row = 0;
    for (int col = 0; col < C && row < R; col++) {
        int piv = -1;
        for (int r = row; r < R; r++) {
            if (M[r][col] != 0) { piv = r; break; }
        }
        if (piv < 0) continue;
        if (piv != row) {
            for (int j = col; j < C; j++) {
                uint32_t t = M[row][j]; M[row][j] = M[piv][j]; M[piv][j] = t;
            }
        }
        uint32_t inv_p = fp->inv_tbl[M[row][col]];
        for (int r = row + 1; r < R; r++) {
            uint32_t lead = M[r][col];
            if (lead == 0) continue;
            uint32_t fac = fp_fast_mul(fp, lead, inv_p);
            M[r][col] = 0;
            for (int j = col + 1; j < C; j++) {
                uint32_t prod = fp_fast_mul(fp, fac, M[row][j]);
                M[r][j] = fp_fast_sub(fp, M[r][j], prod);
            }
        }
        row++;
    }
    return row == R;
}

static uint64_t ncr_u64(int n, int r) {
    if (r < 0 || r > n) return 0;
    if (r > n - r) r = n - r;
    uint64_t res = 1;
    for (int i = 1; i <= r; i++) {
        res = (res * (uint64_t)(n - r + i)) / (uint64_t)i;
    }
    return res;
}

static void unrank_comb(int n, int r, uint64_t idx, int *out) {
    int x = 0;
    for (int i = 0; i < r; i++) {
        while (1) {
            uint64_t c = ncr_u64(n - 1 - x, r - 1 - i);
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

static int next_comb(int n, int r, int *comb) {
    int i = r - 1;
    while (i >= 0 && comb[i] == n - r + i) i--;
    if (i < 0) return 0;
    comb[i]++;
    for (int j = i + 1; j < r; j++) comb[j] = comb[j - 1] + 1;
    return 1;
}

/* ==================== MODE 1: MDS ==================== */
typedef struct {
    const fast_poly_t *fp;
    int k;
    uint32_t G[MAX_K][2 * MAX_K];
    uint64_t start_idx;
    uint64_t end_idx;
    uint64_t checked;
    uint64_t failures;
} mds_job_t;

static void *mds_worker(void *arg) {
    mds_job_t *job = (mds_job_t *)arg;
    int k = job->k;
    int n = 2 * k;
    int cols[MAX_K];
    uint32_t M[MAX_N][MAX_N];
    if (job->start_idx >= job->end_idx) return NULL;
    unrank_comb(n, k, job->start_idx, cols);
    for (uint64_t it = job->start_idx; it < job->end_idx; it++) {
        for (int r = 0; r < k; r++) {
            for (int c = 0; c < k; c++) M[r][c] = job->G[r][cols[c]];
        }
        job->checked++;
        if (!full_row_rank_topdown(job->fp, M, k, k)) job->failures++;
        if (it + 1 < job->end_idx) next_comb(n, k, cols);
    }
    return NULL;
}

typedef struct {
    const fast_poly_t *fp;
    int k;
    uint32_t G_proj[MAX_K][2 * MAX_K];
    uint64_t start_idx;
    uint64_t end_idx;
    uint64_t checked;
    uint64_t failures;
} proj_job_t;

static void *proj_worker(void *arg) {
    proj_job_t *job = (proj_job_t *)arg;
    int k = job->k;
    int n_proj = 2 * k - 1;
    int s = k - 1;
    int cols[MAX_K];
    uint32_t M[MAX_N][MAX_N];
    if (job->start_idx >= job->end_idx) return NULL;
    unrank_comb(n_proj, s, job->start_idx, cols);
    for (uint64_t it = job->start_idx; it < job->end_idx; it++) {
        for (int r = 0; r < s; r++) {
            for (int c = 0; c < s; c++) M[r][c] = job->G_proj[r][cols[c]];
        }
        job->checked++;
        if (!full_row_rank_topdown(job->fp, M, s, s)) job->failures++;
        if (it + 1 < job->end_idx) next_comb(n_proj, s, cols);
    }
    return NULL;
}

static int run_threads_checked(int nthreads, void *(*fn)(void *), void *jobs, size_t job_stride) {
    pthread_t th[MAX_THREADS];
    int started = 0;
    for (int t = 0; t < nthreads; t++) {
        int rc = pthread_create(&th[t], NULL, fn, (char *)jobs + (size_t)t * job_stride);
        if (rc != 0) {
            fprintf(stderr, "FATAL: pthread_create failed for worker %d (rc=%d: %s)\n",
                    t, rc, strerror(rc));
            for (int j = 0; j < started; j++) pthread_join(th[j], NULL);
            return -1;
        }
        started++;
    }
    for (int t = 0; t < started; t++) {
        int rc = pthread_join(th[t], NULL);
        if (rc != 0) {
            fprintf(stderr, "FATAL: pthread_join failed for worker %d (rc=%d: %s)\n",
                    t, rc, strerror(rc));
            return -1;
        }
    }
    return 0;
}

static int parse_field_header(FILE *in, field_t *F, int require_even_e) {
    memset(F, 0, sizeof(*F));
    if (fscanf(in, "p %d\n", &F->p) != 1 || !is_prime_int(F->p) || F->p > 1009) {
        fprintf(stderr, "ERROR: invalid prime p\n");
        return -1;
    }
    if (fscanf(in, "e %d\n", &F->e) != 1 || F->e < 1 || F->e > MAX_DEG) {
        fprintf(stderr, "ERROR: invalid extension degree e\n");
        return -1;
    }
    if (require_even_e && (F->e % 2 != 0)) {
        fprintf(stderr, "ERROR: MDS mode requires even e\n");
        return -1;
    }
    char tag[32];
    if (fscanf(in, "%31s", tag) != 1 || strcmp(tag, "poly") != 0) {
        fprintf(stderr, "ERROR: expected poly\n");
        return -1;
    }
    for (int i = 0; i <= F->e; i++) {
        if (fscanf(in, "%d", &F->mod_poly[i]) != 1 || F->mod_poly[i] < 0 || F->mod_poly[i] >= F->p) {
            fprintf(stderr, "ERROR: invalid poly coeff\n");
            return -1;
        }
    }
    if (F->mod_poly[F->e] != 1) {
        fprintf(stderr, "ERROR: poly must be monic\n");
        return -1;
    }
    uint64_t ord = 1;
    for (int i = 0; i < F->e; i++) {
        ord *= (uint64_t)F->p;
        if (ord > 100000ULL) {
            fprintf(stderr, "ERROR: field order > 100000 unsupported\n");
            return -1;
        }
    }
    F->order = (uint32_t)ord;
    if (require_even_e) {
        F->f_half = F->e / 2;
        uint64_t qs = 1;
        for (int i = 0; i < F->f_half; i++) qs *= (uint64_t)F->p;
        F->q_sub = (uint32_t)qs;
    }
    if (!rabin_is_irreducible(F->mod_poly, F->e, F->p)) {
        fprintf(stderr, "ERROR: modulus polynomial is reducible (Rabin test failed)\n");
        return -1;
    }
    return 0;
}

static int run_mds_mode(FILE *in, int nthreads) {
    field_t F;
    if (parse_field_header(in, &F, 1) != 0) return EXIT_FAILURE;
    int k = 0;
    if (fscanf(in, "\nk %d\n", &k) != 1 || k < 2 || k > MAX_K) {
        fprintf(stderr, "ERROR: invalid k\n");
        return EXIT_FAILURE;
    }
    char mtag[32];
    if (fscanf(in, "%31s", mtag) != 1 || strcmp(mtag, "A") != 0) {
        fprintf(stderr, "ERROR: expected A tag before matrix\n");
        return EXIT_FAILURE;
    }
    uint32_t A[MAX_K][MAX_K];
    for (int r = 0; r < k; r++) {
        for (int c = 0; c < k; c++) {
            uint64_t val = 0;
            if (fscanf(in, "%" SCNu64, &val) != 1 || val >= (uint64_t)F.order) {
                fprintf(stderr, "ERROR: invalid A[%d][%d]\n", r, c);
                return EXIT_FAILURE;
            }
            A[r][c] = (uint32_t)val;
        }
    }
    char extra[8];
    if (fscanf(in, "%7s", extra) == 1) {
        fprintf(stderr, "ERROR: unexpected trailing token '%s'\n", extra);
        return EXIT_FAILURE;
    }
    fast_poly_t fp;
    init_fast_poly(&fp, &F, 1);

    uint32_t G[MAX_K][2 * MAX_K];
    for (int r = 0; r < k; r++) {
        for (int c = 0; c < k; c++) {
            G[r][c] = (r == c) ? 1U : 0U;
            G[r][k + c] = A[r][c];
        }
    }

    int herm_ok = 1;
    for (int r = 0; r < k && herm_ok; r++) {
        for (int s = 0; s < k && herm_ok; s++) {
            uint32_t acc = 0;
            for (int j = 0; j < 2 * k; j++) {
                uint32_t prod = fp_fast_mul(&fp, G[r][j], fp.conj_tbl[G[s][j]]);
                acc = fp_fast_add(&fp, acc, prod);
            }
            if (acc != 0) herm_ok = 0;
        }
    }
    if (!herm_ok) {
        fprintf(stderr, "FAIL: Hermitian self-duality G G^dagger = 0 failed\n");
        free_fast_poly(&fp);
        return EXIT_FAILURE;
    }

    uint64_t total_minors = ncr_u64(2 * k, k);
    mds_job_t jobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        jobs[t].fp = &fp;
        jobs[t].k = k;
        memcpy(jobs[t].G, G, sizeof(G));
        jobs[t].start_idx = (total_minors * (uint64_t)t) / (uint64_t)nthreads;
        jobs[t].end_idx = (total_minors * (uint64_t)(t + 1)) / (uint64_t)nthreads;
        jobs[t].checked = 0;
        jobs[t].failures = 0;
    }
    if (run_threads_checked(nthreads, mds_worker, jobs, sizeof(mds_job_t)) != 0) {
        free_fast_poly(&fp);
        return EXIT_FAILURE;
    }
    uint64_t checked = 0, failures = 0;
    for (int t = 0; t < nthreads; t++) {
        checked += jobs[t].checked;
        failures += jobs[t].failures;
    }
    if (checked != total_minors || failures != 0) {
        fprintf(stderr, "FAIL: MDS check failed (checked=%" PRIu64 "/%" PRIu64 ", failures=%" PRIu64 ")\n",
                checked, total_minors, failures);
        free_fast_poly(&fp);
        return EXIT_FAILURE;
    }

    /* Projected [[2k-1, 0, k]]_q code (drop last column, keep rows with col 2k-1 == 0) */
    uint32_t G_proj[MAX_K][2 * MAX_K];
    int n_proj = 2 * k - 1;
    int last_col = 2 * k - 1;
    int piv = -1;
    for (int r = 0; r < k; r++) if (G[r][last_col] != 0) { piv = r; break; }
    if (piv < 0) {
        fprintf(stderr, "FAIL: last column of G is identically zero\n");
        free_fast_poly(&fp);
        return EXIT_FAILURE;
    }
    uint32_t inv_piv = fp.inv_tbl[G[piv][last_col]];
    int pr = 0;
    for (int r = 0; r < k; r++) {
        if (r == piv) continue;
        uint32_t fac = fp_fast_mul(&fp, G[r][last_col], inv_piv);
        for (int c = 0; c < n_proj; c++) {
            uint32_t sub = fp_fast_mul(&fp, fac, G[piv][c]);
            G_proj[pr][c] = fp_fast_sub(&fp, G[r][c], sub);
        }
        pr++;
    }
    int proj_herm_ok = 1;
    for (int r = 0; r < k - 1 && proj_herm_ok; r++) {
        for (int s = 0; s < k - 1 && proj_herm_ok; s++) {
            uint32_t acc = 0;
            for (int j = 0; j < n_proj; j++) {
                uint32_t prod = fp_fast_mul(&fp, G_proj[r][j], fp.conj_tbl[G_proj[s][j]]);
                acc = fp_fast_add(&fp, acc, prod);
            }
            if (acc != 0) proj_herm_ok = 0;
        }
    }
    if (!proj_herm_ok) {
        fprintf(stderr, "FAIL: projected code Hermitian self-orthogonality failed\n");
        free_fast_poly(&fp);
        return EXIT_FAILURE;
    }

    uint64_t total_proj = ncr_u64(n_proj, k - 1);
    proj_job_t pjobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        pjobs[t].fp = &fp;
        pjobs[t].k = k;
        memcpy(pjobs[t].G_proj, G_proj, sizeof(G_proj));
        pjobs[t].start_idx = (total_proj * (uint64_t)t) / (uint64_t)nthreads;
        pjobs[t].end_idx = (total_proj * (uint64_t)(t + 1)) / (uint64_t)nthreads;
        pjobs[t].checked = 0;
        pjobs[t].failures = 0;
    }
    if (run_threads_checked(nthreads, proj_worker, pjobs, sizeof(proj_job_t)) != 0) {
        free_fast_poly(&fp);
        return EXIT_FAILURE;
    }
    uint64_t pchecked = 0, pfail = 0;
    for (int t = 0; t < nthreads; t++) {
        pchecked += pjobs[t].checked;
        pfail += pjobs[t].failures;
    }
    if (pchecked != total_proj || pfail != 0) {
        fprintf(stderr, "FAIL: projected MDS check failed (checked=%" PRIu64 "/%" PRIu64 ", failures=%" PRIu64 ")\n",
                pchecked, total_proj, pfail);
        free_fast_poly(&fp);
        return EXIT_FAILURE;
    }

    printf("{\"engine\":\"c1_direct_poly_topdown\",\"mode\":\"mds\",\"status\":\"PASS\","
           "\"p\":%d,\"e\":%d,\"field_order\":%" PRIu32 ",\"q\":%" PRIu32 ",\"k\":%d,\"n\":%d,"
           "\"rabin_irreducible\":true,\"hermitian_self_dual\":true,"
           "\"minors_checked\":%" PRIu64 ",\"minors_expected\":%" PRIu64 ",\"minor_failures\":0,"
           "\"projected_n\":%d,\"projected_hermitian_self_orthogonal\":true,"
           "\"projected_minors_checked\":%" PRIu64 ",\"projected_minors_expected\":%" PRIu64 ","
           "\"projected_minor_failures\":0}\n",
           F.p, F.e, F.order, F.q_sub, k, 2 * k,
           checked, total_minors, n_proj, pchecked, total_proj);
    free_fast_poly(&fp);
    return EXIT_SUCCESS;
}

/* ==================== MODE 2: GRAPH ==================== */
typedef struct {
    const fast_poly_t *fp;
    int n;
    int m;
    uint32_t Gamma[MAX_N][MAX_N];
    uint64_t start_idx;
    uint64_t end_idx;
    uint64_t checked;
    uint64_t failures;
} graph_job_t;

static void *graph_worker(void *arg) {
    graph_job_t *job = (graph_job_t *)arg;
    int n = job->n, m = job->m, nm = n - m;
    int A_idx[MAX_N], B_idx[MAX_N];
    uint32_t M[MAX_N][MAX_N];
    if (job->start_idx >= job->end_idx) return NULL;
    unrank_comb(n, m, job->start_idx, A_idx);
    for (uint64_t it = job->start_idx; it < job->end_idx; it++) {
        uint32_t mask = 0;
        for (int i = 0; i < m; i++) mask |= (1U << A_idx[i]);
        int bi = 0;
        for (int v = 0; v < n; v++) if (!(mask & (1U << v))) B_idx[bi++] = v;
        for (int r = 0; r < m; r++) {
            for (int c = 0; c < nm; c++) M[r][c] = job->Gamma[A_idx[r]][B_idx[c]];
        }
        job->checked++;
        if (!full_row_rank_topdown(job->fp, M, m, nm)) job->failures++;
        if (it + 1 < job->end_idx) next_comb(n, m, A_idx);
    }
    return NULL;
}

static int run_graph_mode(FILE *in, int nthreads) {
    field_t F;
    if (parse_field_header(in, &F, 0) != 0) return EXIT_FAILURE;
    int n = 0;
    if (fscanf(in, "\nn %d\n", &n) != 1 || n < 3 || n > MAX_N) {
        fprintf(stderr, "ERROR: invalid n\n");
        return EXIT_FAILURE;
    }
    char mtag[32];
    if (fscanf(in, "%31s", mtag) != 1 || strcmp(mtag, "Gamma") != 0) {
        fprintf(stderr, "ERROR: expected Gamma tag before matrix\n");
        return EXIT_FAILURE;
    }
    uint32_t Gamma[MAX_N][MAX_N];
    for (int r = 0; r < n; r++) {
        for (int c = 0; c < n; c++) {
            uint64_t val = 0;
            if (fscanf(in, "%" SCNu64, &val) != 1 || val >= (uint64_t)F.order) {
                fprintf(stderr, "ERROR: invalid Gamma[%d][%d]\n", r, c);
                return EXIT_FAILURE;
            }
            Gamma[r][c] = (uint32_t)val;
        }
    }
    char extra[8];
    if (fscanf(in, "%7s", extra) == 1) {
        fprintf(stderr, "ERROR: unexpected trailing token '%s'\n", extra);
        return EXIT_FAILURE;
    }
    for (int r = 0; r < n; r++) {
        if (F.p == 2 && Gamma[r][r] != 0) {
            fprintf(stderr, "FAIL: char-2 graph state must have zero diagonal (Gamma[%d][%d]=%u)\n",
                    r, r, Gamma[r][r]);
            return EXIT_FAILURE;
        }
        for (int c = r + 1; c < n; c++) {
            if (Gamma[r][c] != Gamma[c][r]) {
                fprintf(stderr, "FAIL: Gamma not symmetric at (%d,%d)\n", r, c);
                return EXIT_FAILURE;
            }
        }
    }

    fast_poly_t fp;
    init_fast_poly(&fp, &F, 0);
    int m = n / 2;
    uint64_t total_cuts = ncr_u64(n, m);
    graph_job_t jobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        jobs[t].fp = &fp;
        jobs[t].n = n;
        jobs[t].m = m;
        memcpy(jobs[t].Gamma, Gamma, sizeof(Gamma));
        jobs[t].start_idx = (total_cuts * (uint64_t)t) / (uint64_t)nthreads;
        jobs[t].end_idx = (total_cuts * (uint64_t)(t + 1)) / (uint64_t)nthreads;
        jobs[t].checked = 0;
        jobs[t].failures = 0;
    }
    if (run_threads_checked(nthreads, graph_worker, jobs, sizeof(graph_job_t)) != 0) {
        free_fast_poly(&fp);
        return EXIT_FAILURE;
    }
    uint64_t checked = 0, failures = 0;
    for (int t = 0; t < nthreads; t++) {
        checked += jobs[t].checked;
        failures += jobs[t].failures;
    }
    if (checked != total_cuts || failures != 0) {
        fprintf(stderr, "FAIL: graph AME check failed (checked=%" PRIu64 "/%" PRIu64 ", failures=%" PRIu64 ")\n",
                checked, total_cuts, failures);
        free_fast_poly(&fp);
        return EXIT_FAILURE;
    }

    printf("{\"engine\":\"c1_direct_poly_topdown\",\"mode\":\"graph\",\"status\":\"PASS\","
           "\"p\":%d,\"e\":%d,\"q\":%" PRIu32 ",\"n\":%d,\"m\":%d,"
           "\"rabin_irreducible\":true,\"symmetric\":true,\"zero_diag\":%s,"
           "\"cuts_checked\":%" PRIu64 ",\"cuts_expected\":%" PRIu64 ",\"cut_failures\":0}\n",
           F.p, F.e, F.order, n, m, (F.p == 2 ? "true" : "false"),
           checked, total_cuts);
    free_fast_poly(&fp);
    return EXIT_SUCCESS;
}

/* ==================== MODE 3: ISO (binary symplectic isotropic subcode) ==================== */
typedef struct {
    int N;
    int r;
    int d_req;
    uint64_t g[MAX_ISO_R];
    uint64_t start_step;
    uint64_t end_step;
    int min_wt;
    uint64_t wt_counts[MAX_ISO_N + 1];
    uint64_t checked;
} iso_job_t;

static inline uint64_t gray_val(uint64_t step, const uint64_t g[], int r) {
    uint64_t code = step ^ (step >> 1);
    uint64_t v = 0;
    for (int b = 0; b < r; b++) if ((code >> b) & 1ULL) v ^= g[b];
    return v;
}

static void *iso_worker(void *arg) {
    iso_job_t *job = (iso_job_t *)arg;
    int N = job->N, r = job->r;
    uint64_t maskN = (1ULL << N) - 1ULL;
    job->min_wt = N + 1;
    memset(job->wt_counts, 0, sizeof(job->wt_counts));
    job->checked = 0;
    if (job->start_step >= job->end_step) return NULL;
    uint64_t cur = gray_val(job->start_step, job->g, r);
    for (uint64_t step = job->start_step; step < job->end_step; step++) {
        if (step > job->start_step) {
            int bit = __builtin_ctzll(step);
            cur ^= job->g[bit];
        }
        uint32_t x = (uint32_t)(cur & maskN);
        uint32_t z = (uint32_t)(cur >> N);
        int w = __builtin_popcount(x | z);
        if (w < job->min_wt) job->min_wt = w;
        job->wt_counts[w]++;
        job->checked++;
    }
    return NULL;
}

static int run_iso_mode(FILE *in, int nthreads) {
    int N = 0, r = 0, d_req = 0;
    if (fscanf(in, "N %d\nr %d\nd_min %d\n", &N, &r, &d_req) != 3) {
        fprintf(stderr, "ERROR: invalid iso header\n");
        return EXIT_FAILURE;
    }
    if (N < 3 || N > MAX_ISO_N || r < 1 || r > MAX_ISO_R || r > N || d_req < 1 || d_req > N) {
        fprintf(stderr, "ERROR: out-of-range iso params\n");
        return EXIT_FAILURE;
    }
    uint64_t maskN = (1ULL << N) - 1ULL;
    char gtag[32];
    if (fscanf(in, "%31s", gtag) != 1 || strcmp(gtag, "generators") != 0) {
        fprintf(stderr, "ERROR: expected generators tag\n");
        return EXIT_FAILURE;
    }
    uint64_t g[MAX_ISO_R];
    for (int i = 0; i < r; i++) {
        uint64_t x = 0, z = 0;
        if (fscanf(in, "%" SCNu64 " %" SCNu64, &x, &z) != 2 || x > maskN || z > maskN) {
            fprintf(stderr, "ERROR: invalid iso generator %d\n", i);
            return EXIT_FAILURE;
        }
        g[i] = x | (z << N);
    }
    char extra[8];
    if (fscanf(in, "%7s", extra) == 1) {
        fprintf(stderr, "ERROR: unexpected trailing token '%s'\n", extra);
        return EXIT_FAILURE;
    }

    /* 1. Verify full F_2 rank r via top-down left-to-right RREF */
    uint64_t M[MAX_ISO_R];
    memcpy(M, g, (size_t)r * sizeof(uint64_t));
    int rk = 0;
    for (int col = 0; col < 2 * N && rk < r; col++) {
        int piv = -1;
        for (int i = rk; i < r; i++) if ((M[i] >> col) & 1ULL) { piv = i; break; }
        if (piv < 0) continue;
        uint64_t tmp = M[rk]; M[rk] = M[piv]; M[piv] = tmp;
        for (int i = rk + 1; i < r; i++) if ((M[i] >> col) & 1ULL) M[i] ^= M[rk];
        rk++;
    }
    if (rk != r) {
        fprintf(stderr, "FAIL: iso generators not full rank (rank=%d, expected=%d)\n", rk, r);
        return EXIT_FAILURE;
    }

    /* 2. Verify pairwise binary symplectic commutation */
    for (int i = 0; i < r; i++) {
        uint32_t xi = (uint32_t)(g[i] & maskN), zi = (uint32_t)(g[i] >> N);
        for (int j = i; j < r; j++) {
            uint32_t xj = (uint32_t)(g[j] & maskN), zj = (uint32_t)(g[j] >> N);
            if ((__builtin_popcount((xi & zj) ^ (zi & xj)) & 1) != 0) {
                fprintf(stderr, "FAIL: generators %d and %d anticommute\n", i, j);
                return EXIT_FAILURE;
            }
        }
    }

    /* 3. Exhaustive Gray-code enumeration of all 2^r - 1 nonzero codewords */
    uint64_t total_nz = (1ULL << r) - 1ULL;
    iso_job_t jobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        jobs[t].N = N; jobs[t].r = r; jobs[t].d_req = d_req;
        memcpy(jobs[t].g, g, sizeof(g));
        jobs[t].start_step = 1ULL + (total_nz * (uint64_t)t) / (uint64_t)nthreads;
        jobs[t].end_step = 1ULL + (total_nz * (uint64_t)(t + 1)) / (uint64_t)nthreads;
    }
    if (run_threads_checked(nthreads, iso_worker, jobs, sizeof(iso_job_t)) != 0) {
        return EXIT_FAILURE;
    }
    int min_wt = N + 1;
    uint64_t checked = 0;
    uint64_t wt_counts[MAX_ISO_N + 1];
    memset(wt_counts, 0, sizeof(wt_counts));
    wt_counts[0] = 1;
    for (int t = 0; t < nthreads; t++) {
        if (jobs[t].min_wt < min_wt) min_wt = jobs[t].min_wt;
        checked += jobs[t].checked;
        for (int w = 0; w <= N; w++) wt_counts[w] += jobs[t].wt_counts[w];
    }
    if (checked != total_nz || min_wt < d_req) {
        fprintf(stderr, "FAIL: iso min_wt=%d < required %d (checked=%" PRIu64 "/%" PRIu64 ")\n",
                min_wt, d_req, checked, total_nz);
        return EXIT_FAILURE;
    }
    uint64_t K = 1ULL << (N - r);
    printf("{\"engine\":\"c1_direct_poly_topdown\",\"mode\":\"iso\",\"status\":\"PASS\","
           "\"N\":%d,\"r\":%d,\"K\":%" PRIu64 ",\"full_rank\":true,\"isotropic\":true,"
           "\"d_required\":%d,\"exact_min_wt\":%d,\"nonzero_words_checked\":%" PRIu64 ","
           "\"weight_enumerator\":{",
           N, r, K, d_req, min_wt, checked);
    int first = 1;
    for (int w = 0; w <= N; w++) {
        if (wt_counts[w] == 0) continue;
        printf("%s\"%d\":%" PRIu64, first ? "" : ",", w, wt_counts[w]);
        first = 0;
    }
    printf("}}\n");
    return EXIT_SUCCESS;
}

int main(int argc, char **argv) {
    const char *spec_path = NULL;
    const char *mode = "mds";
    int nthreads = 1;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--spec") == 0 && i + 1 < argc) spec_path = argv[++i];
        else if (strcmp(argv[i], "--mode") == 0 && i + 1 < argc) mode = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) nthreads = atoi(argv[++i]);
        else {
            fprintf(stderr, "Usage: %s --spec <file> [--mode mds|graph|iso] [--threads T]\n", argv[0]);
            return EXIT_FAILURE;
        }
    }
    if (!spec_path || nthreads < 1 || nthreads > MAX_THREADS) {
        fprintf(stderr, "ERROR: invalid arguments\n");
        return EXIT_FAILURE;
    }
    FILE *in = fopen(spec_path, "r");
    if (!in) {
        fprintf(stderr, "ERROR: cannot open spec %s: %s\n", spec_path, strerror(errno));
        return EXIT_FAILURE;
    }
    int rc = EXIT_FAILURE;
    if (strcmp(mode, "mds") == 0) rc = run_mds_mode(in, nthreads);
    else if (strcmp(mode, "graph") == 0) rc = run_graph_mode(in, nthreads);
    else if (strcmp(mode, "iso") == 0) rc = run_iso_mode(in, nthreads);
    else fprintf(stderr, "ERROR: unknown mode '%s'\n", mode);
    fclose(in);
    return rc;
}
