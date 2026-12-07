/*
 * Engine 2 (C11, algorithmically independent from Engine 1):
 *   - Finite fields: primitive-generator order proof + discrete log/exp tables
 *   - --mode mds   : checks BOTH A A^dag = -I_k AND A^dag A = -I_k, all C(2k,k)-1
 *                    square t x t subminors of A via bottom-up right-to-left
 *                    reverse-pivot elimination, plus independent party-0 projected check
 *   - --mode graph : explicit en x 2en prime-field symplectic stabilizer matrix
 *                    [I | Gamma_{F_p}] commutation proof + all C(n,m) bipartitions
 *                    via bottom-up right-to-left reverse-pivot elimination
 *   - --mode iso   : bottom-up right-to-left F_2 rank + GF(4) trace-Hermitian
 *                    commutation proof + direct binary-index weight enumeration
 *
 * Build flags:
 *   gcc -std=c11 -O3 -Wall -Wextra -Werror -DNDEBUG \
 *       -fsanitize=undefined -fno-sanitize-recover=all -pthread \
 *       scripts/oqp35_ame_verify_c2.c -o <bin>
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
    uint32_t order;
    uint32_t q_sub;
    int mod_poly[MAX_DEG + 1];
    uint32_t prim_gen;
    uint32_t *exp_tbl;  /* length 2*(order - 1) */
    int32_t *log_tbl;   /* length order; log_tbl[0] = -1 */
    uint32_t *conj_tbl; /* length order (only in MDS mode) */
    uint32_t *neg_tbl;  /* length order */
} logfield_t;

static int is_prime_int(int n) {
    if (n < 2) return 0;
    for (int d = 2; d * d <= n; d++) if (n % d == 0) return 0;
    return 1;
}

static uint32_t poly_mul_slow(const logfield_t *F, uint32_t a, uint32_t b) {
    int ca[MAX_DEG], cb[MAX_DEG];
    int prod[2 * MAX_DEG + 2];
    memset(prod, 0, sizeof(prod));
    uint32_t va = a, vb = b;
    for (int i = 0; i < F->e; i++) {
        ca[i] = (int)(va % (uint32_t)F->p); va /= (uint32_t)F->p;
        cb[i] = (int)(vb % (uint32_t)F->p); vb /= (uint32_t)F->p;
    }
    for (int i = 0; i < F->e; i++) {
        if (ca[i] == 0) continue;
        for (int j = 0; j < F->e; j++) {
            if (cb[j] == 0) continue;
            prod[i + j] = (prod[i + j] + ca[i] * cb[j]) % F->p;
        }
    }
    for (int i = 2 * F->e - 2; i >= F->e; i--) {
        int c = prod[i];
        if (c == 0) continue;
        for (int j = 0; j <= F->e; j++) {
            int sub = (c * F->mod_poly[j]) % F->p;
            prod[i - F->e + j] = (prod[i - F->e + j] - sub + F->p) % F->p;
        }
    }
    uint32_t res = 0;
    for (int i = F->e - 1; i >= 0; i--) {
        res = res * (uint32_t)F->p + (uint32_t)prod[i];
    }
    return res;
}

static uint32_t lf_add(const logfield_t *F, uint32_t a, uint32_t b) {
    if (F->p == 2) return a ^ b;
    if (F->e == 2) {
        uint32_t p = (uint32_t)F->p;
        uint32_t a0 = a % p, a1 = a / p, b0 = b % p, b1 = b / p;
        uint32_t s0 = a0 + b0; if (s0 >= p) s0 -= p;
        uint32_t s1 = a1 + b1; if (s1 >= p) s1 -= p;
        return s0 + s1 * p;
    }
    uint32_t res = 0, mult = 1, va = a, vb = b, p = (uint32_t)F->p;
    for (int i = 0; i < F->e; i++) {
        uint32_t s = (va % p) + (vb % p);
        if (s >= p) s -= p;
        res += s * mult;
        mult *= p; va /= p; vb /= p;
    }
    return res;
}

static inline uint32_t lf_sub(const logfield_t *F, uint32_t a, uint32_t b) {
    if (F->p == 2) return a ^ b;
    return lf_add(F, a, F->neg_tbl[b]);
}

static inline uint32_t lf_mul(const logfield_t *F, uint32_t a, uint32_t b) {
    if (a == 0 || b == 0) return 0;
    return F->exp_tbl[(uint32_t)F->log_tbl[a] + (uint32_t)F->log_tbl[b]];
}

static inline uint32_t lf_inv(const logfield_t *F, uint32_t a) {
    if (a == 0) return 0;
    uint32_t m = F->order - 1U;
    uint32_t la = (uint32_t)F->log_tbl[a];
    return F->exp_tbl[(la == 0) ? 0U : (m - la)];
}

static void free_logfield(logfield_t *F) {
    free(F->exp_tbl);
    free(F->log_tbl);
    free(F->conj_tbl);
    free(F->neg_tbl);
    F->exp_tbl = NULL; F->log_tbl = NULL; F->conj_tbl = NULL; F->neg_tbl = NULL;
}

/* Prove field structure via exact primitive-element multiplicative cycle of length order - 1 */
static int build_logfield(logfield_t *F, int need_conj) {
    uint32_t m = F->order - 1U;
    F->exp_tbl = (uint32_t *)malloc((size_t)(2U * m + 1U) * sizeof(uint32_t));
    F->log_tbl = (int32_t *)malloc((size_t)F->order * sizeof(int32_t));
    F->neg_tbl = (uint32_t *)malloc((size_t)F->order * sizeof(uint32_t));
    F->conj_tbl = need_conj ? (uint32_t *)malloc((size_t)F->order * sizeof(uint32_t)) : NULL;
    if (!F->exp_tbl || !F->log_tbl || !F->neg_tbl || (need_conj && !F->conj_tbl)) {
        fprintf(stderr, "OOM logfield\n");
        free_logfield(F);
        return -1;
    }

    uint8_t *seen = (uint8_t *)malloc((size_t)F->order);
    if (!seen) { free_logfield(F); return -1; }

    /* Factor m = order - 1 for fast primitive check before full cycle build */
    uint32_t pfac[32]; int npf = 0;
    uint32_t rem = m;
    for (uint32_t d = 2; d * d <= rem; d++) {
        if (rem % d == 0) {
            pfac[npf++] = d;
            while (rem % d == 0) rem /= d;
        }
    }
    if (rem > 1) pfac[npf++] = rem;

    uint32_t found_g = 0;
    for (uint32_t cand = 2; cand < F->order; cand++) {
        /* Quick order test via repeated squaring */
        int ok = 1;
        for (int pi = 0; pi < npf; pi++) {
            uint32_t exp = m / pfac[pi];
            uint32_t res = 1, base = cand;
            while (exp > 0) {
                if (exp & 1U) res = poly_mul_slow(F, res, base);
                exp >>= 1;
                if (exp > 0) base = poly_mul_slow(F, base, base);
            }
            if (res == 1U || res == 0U) { ok = 0; break; }
        }
        if (!ok) continue;
        /* Full explicit cycle walk of length m: proves EVERY nonzero element is a power of cand,
         * which simultaneously certifies irreducibility of mod_poly without Rabin! */
        memset(seen, 0, (size_t)F->order);
        uint32_t cur = 1U;
        uint32_t count = 0;
        for (uint32_t step = 0; step < m; step++) {
            if (cur == 0U || seen[cur]) { ok = 0; break; }
            seen[cur] = 1;
            F->exp_tbl[step] = cur;
            F->log_tbl[cur] = (int32_t)step;
            cur = poly_mul_slow(F, cur, cand);
            count++;
        }
        if (ok && count == m && cur == 1U) {
            found_g = cand;
            break;
        }
    }
    free(seen);
    if (found_g == 0) {
        fprintf(stderr, "ERROR: no primitive element found (modulus poly is reducible)\n");
        free_logfield(F);
        return -1;
    }
    F->prim_gen = found_g;
    F->log_tbl[0] = -1;
    for (uint32_t i = 0; i < m; i++) F->exp_tbl[m + i] = F->exp_tbl[i];
    F->exp_tbl[2U * m] = F->exp_tbl[0];

    /* Build negation table directly */
    for (uint32_t a = 0; a < F->order; a++) {
        uint32_t res = 0, mult = 1, va = a, p = (uint32_t)F->p;
        for (int i = 0; i < F->e; i++) {
            uint32_t d = va % p;
            uint32_t nd = (d == 0) ? 0U : (p - d);
            res += nd * mult;
            mult *= p; va /= p;
        }
        F->neg_tbl[a] = res;
    }
    if (need_conj) {
        F->conj_tbl[0] = 0;
        for (uint32_t a = 1; a < F->order; a++) {
            uint64_t idx = ((uint64_t)(uint32_t)F->log_tbl[a] * (uint64_t)F->q_sub) % (uint64_t)m;
            F->conj_tbl[a] = F->exp_tbl[idx];
        }
    }
    return 0;
}

/* Bottom-up right-to-left reverse-pivot rank test for R x C matrix (R <= C <= MAX_N) */
static int full_row_rank_bottomup(const logfield_t *F, uint32_t M[MAX_N][MAX_N], int R, int C) {
    int cur_row = R - 1;
    for (int col = C - 1; col >= 0 && cur_row >= 0; col--) {
        int piv = -1;
        for (int r = cur_row; r >= 0; r--) {
            if (M[r][col] != 0) { piv = r; break; }
        }
        if (piv < 0) continue;
        if (piv != cur_row) {
            for (int j = 0; j <= col; j++) {
                uint32_t t = M[cur_row][j]; M[cur_row][j] = M[piv][j]; M[piv][j] = t;
            }
        }
        uint32_t inv_p = lf_inv(F, M[cur_row][col]);
        for (int r = cur_row - 1; r >= 0; r--) {
            uint32_t lead = M[r][col];
            if (lead == 0) continue;
            uint32_t fac = lf_mul(F, lead, inv_p);
            M[r][col] = 0;
            for (int j = 0; j < col; j++) {
                uint32_t prod = lf_mul(F, fac, M[cur_row][j]);
                M[r][j] = lf_sub(F, M[r][j], prod);
            }
        }
        cur_row--;
    }
    return cur_row == -1;
}

static uint64_t ncr_u64(int n, int r) {
    if (r < 0 || r > n) return 0;
    if (r > n - r) r = n - r;
    uint64_t res = 1;
    for (int i = 1; i <= r; i++) res = (res * (uint64_t)(n - r + i)) / (uint64_t)i;
    return res;
}

static void unrank_comb(int n, int r, uint64_t idx, int *out) {
    int x = 0;
    for (int i = 0; i < r; i++) {
        while (1) {
            uint64_t c = ncr_u64(n - 1 - x, r - 1 - i);
            if (idx < c) { out[i] = x; x++; break; }
            idx -= c; x++;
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

static int parse_field_header(FILE *in, logfield_t *F, int require_even_e) {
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
        uint64_t qs = 1;
        for (int i = 0; i < F->e / 2; i++) qs *= (uint64_t)F->p;
        F->q_sub = (uint32_t)qs;
    }
    return build_logfield(F, require_even_e);
}

/* ==================== MODE 1: MDS (square subminors of A + party-0 projection) ==================== */
typedef struct {
    const logfield_t *F;
    int k;
    int t;
    uint32_t A[MAX_K][MAX_K];
    uint64_t start_row_idx;
    uint64_t end_row_idx;
    uint64_t checked;
    uint64_t failures;
} subminor_job_t;

static void *subminor_worker(void *arg) {
    subminor_job_t *job = (subminor_job_t *)arg;
    int k = job->k, t = job->t;
    uint64_t n_col = ncr_u64(k, t);
    int rows[MAX_K], cols[MAX_K];
    uint32_t M[MAX_N][MAX_N];
    if (job->start_row_idx >= job->end_row_idx) return NULL;
    unrank_comb(k, t, job->start_row_idx, rows);
    for (uint64_t ri = job->start_row_idx; ri < job->end_row_idx; ri++) {
        for (int c = 0; c < t; c++) cols[c] = c;
        for (uint64_t ci = 0; ci < n_col; ci++) {
            for (int r = 0; r < t; r++)
                for (int c = 0; c < t; c++) M[r][c] = job->A[rows[r]][cols[c]];
            job->checked++;
            if (!full_row_rank_bottomup(job->F, M, t, t)) job->failures++;
            if (ci + 1 < n_col) next_comb(k, t, cols);
        }
        if (ri + 1 < job->end_row_idx) next_comb(k, t, rows);
    }
    return NULL;
}

typedef struct {
    const logfield_t *F;
    int k;
    uint32_t G_p0[MAX_K][2 * MAX_K];
    uint64_t start_idx;
    uint64_t end_idx;
    uint64_t checked;
    uint64_t failures;
} p0_job_t;

static void *p0_worker(void *arg) {
    p0_job_t *job = (p0_job_t *)arg;
    int s = job->k - 1, n_proj = 2 * job->k - 1;
    int cols[MAX_K];
    uint32_t M[MAX_N][MAX_N];
    if (job->start_idx >= job->end_idx) return NULL;
    unrank_comb(n_proj, s, job->start_idx, cols);
    for (uint64_t it = job->start_idx; it < job->end_idx; it++) {
        for (int r = 0; r < s; r++)
            for (int c = 0; c < s; c++) M[r][c] = job->G_p0[r][cols[c]];
        job->checked++;
        if (!full_row_rank_bottomup(job->F, M, s, s)) job->failures++;
        if (it + 1 < job->end_idx) next_comb(n_proj, s, cols);
    }
    return NULL;
}

static int run_mds_mode(FILE *in, int nthreads) {
    logfield_t F;
    if (parse_field_header(in, &F, 1) != 0) return EXIT_FAILURE;
    int k = 0;
    if (fscanf(in, "\nk %d\n", &k) != 1 || k < 2 || k > MAX_K) {
        fprintf(stderr, "ERROR: invalid k\n");
        free_logfield(&F);
        return EXIT_FAILURE;
    }
    char mtag[32];
    if (fscanf(in, "%31s", mtag) != 1 || strcmp(mtag, "A") != 0) {
        fprintf(stderr, "ERROR: expected A tag before matrix\n");
        free_logfield(&F);
        return EXIT_FAILURE;
    }
    uint32_t A[MAX_K][MAX_K];
    for (int r = 0; r < k; r++) {
        for (int c = 0; c < k; c++) {
            uint64_t val = 0;
            if (fscanf(in, "%" SCNu64, &val) != 1 || val >= (uint64_t)F.order) {
                fprintf(stderr, "ERROR: invalid A[%d][%d]\n", r, c);
                free_logfield(&F);
                return EXIT_FAILURE;
            }
            A[r][c] = (uint32_t)val;
        }
    }
    char extra[8];
    if (fscanf(in, "%7s", extra) == 1) {
        fprintf(stderr, "ERROR: unexpected trailing token '%s'\n", extra);
        free_logfield(&F);
        return EXIT_FAILURE;
    }

    uint32_t neg_one = F.neg_tbl[1];
    /* Check BOTH A A^dag = -I_k AND A^dag A = -I_k */
    for (int r = 0; r < k; r++) {
        for (int s = 0; s < k; s++) {
            uint32_t acc1 = 0, acc2 = 0;
            for (int j = 0; j < k; j++) {
                acc1 = lf_add(&F, acc1, lf_mul(&F, A[r][j], F.conj_tbl[A[s][j]]));
                acc2 = lf_add(&F, acc2, lf_mul(&F, F.conj_tbl[A[j][r]], A[j][s]));
            }
            uint32_t want = (r == s) ? neg_one : 0U;
            if (acc1 != want || acc2 != want) {
                fprintf(stderr, "FAIL: A A^dag = A^dag A = -I_k failed at (%d,%d)\n", r, s);
                free_logfield(&F);
                return EXIT_FAILURE;
            }
        }
    }

    uint64_t total_subminors = 0, subminor_failures = 0;
    for (int t = 1; t <= k; t++) {
        uint64_t n_row = ncr_u64(k, t);
        subminor_job_t jobs[MAX_THREADS];
        int nt = (uint64_t)nthreads > n_row ? (int)n_row : nthreads;
        if (nt < 1) nt = 1;
        for (int wi = 0; wi < nt; wi++) {
            jobs[wi].F = &F; jobs[wi].k = k; jobs[wi].t = t;
            memcpy(jobs[wi].A, A, sizeof(A));
            jobs[wi].start_row_idx = (n_row * (uint64_t)wi) / (uint64_t)nt;
            jobs[wi].end_row_idx = (n_row * (uint64_t)(wi + 1)) / (uint64_t)nt;
            jobs[wi].checked = 0; jobs[wi].failures = 0;
        }
        if (run_threads_checked(nt, subminor_worker, jobs, sizeof(subminor_job_t)) != 0) {
            free_logfield(&F);
            return EXIT_FAILURE;
        }
        for (int wi = 0; wi < nt; wi++) {
            total_subminors += jobs[wi].checked;
            subminor_failures += jobs[wi].failures;
        }
    }
    uint64_t expected_sub = ncr_u64(2 * k, k) - UINT64_C(1);
    if (total_subminors != expected_sub || subminor_failures != 0) {
        fprintf(stderr, "FAIL: subminor check failed (checked=%" PRIu64 "/%" PRIu64 ", failures=%" PRIu64 ")\n",
                total_subminors, expected_sub, subminor_failures);
        free_logfield(&F);
        return EXIT_FAILURE;
    }

    /* Independent party-0 projection: keep rows 1..k-1 of G=[I|A] (zero on column 0!), drop column 0 */
    uint32_t G_p0[MAX_K][2 * MAX_K];
    int n_proj = 2 * k - 1;
    for (int r = 1; r < k; r++) {
        for (int c = 1; c < k; c++) G_p0[r - 1][c - 1] = (r == c) ? 1U : 0U;
        for (int c = 0; c < k; c++) G_p0[r - 1][(k - 1) + c] = A[r][c];
    }
    for (int r = 0; r < k - 1; r++) {
        for (int s = 0; s < k - 1; s++) {
            uint32_t acc = 0;
            for (int j = 0; j < n_proj; j++) acc = lf_add(&F, acc, lf_mul(&F, G_p0[r][j], F.conj_tbl[G_p0[s][j]]));
            if (acc != 0) {
                fprintf(stderr, "FAIL: party-0 projected Hermitian self-orthogonality failed\n");
                free_logfield(&F);
                return EXIT_FAILURE;
            }
        }
    }
    uint64_t total_p0 = ncr_u64(n_proj, k - 1);
    p0_job_t pjobs[MAX_THREADS];
    for (int wi = 0; wi < nthreads; wi++) {
        pjobs[wi].F = &F; pjobs[wi].k = k;
        memcpy(pjobs[wi].G_p0, G_p0, sizeof(G_p0));
        pjobs[wi].start_idx = (total_p0 * (uint64_t)wi) / (uint64_t)nthreads;
        pjobs[wi].end_idx = (total_p0 * (uint64_t)(wi + 1)) / (uint64_t)nthreads;
        pjobs[wi].checked = 0; pjobs[wi].failures = 0;
    }
    if (run_threads_checked(nthreads, p0_worker, pjobs, sizeof(p0_job_t)) != 0) {
        free_logfield(&F);
        return EXIT_FAILURE;
    }
    uint64_t pchecked = 0, pfail = 0;
    for (int wi = 0; wi < nthreads; wi++) {
        pchecked += pjobs[wi].checked;
        pfail += pjobs[wi].failures;
    }
    if (pchecked != total_p0 || pfail != 0) {
        fprintf(stderr, "FAIL: party-0 projected check failed\n");
        free_logfield(&F);
        return EXIT_FAILURE;
    }

    printf("{\"engine\":\"c2_logexp_subminors_bottomup\",\"mode\":\"mds\",\"status\":\"PASS\","
           "\"p\":%d,\"e\":%d,\"field_order\":%" PRIu32 ",\"q\":%" PRIu32 ",\"k\":%d,\"n\":%d,"
           "\"prim_generator\":%" PRIu32 ",\"left_right_unitary\":true,"
           "\"subminors_checked\":%" PRIu64 ",\"subminors_expected\":%" PRIu64 ",\"subminor_failures\":0,"
           "\"projected_n\":%d,\"projected_party0_self_orthogonal\":true,"
           "\"projected_minors_checked\":%" PRIu64 ",\"projected_minors_expected\":%" PRIu64 ","
           "\"projected_minor_failures\":0}\n",
           F.p, F.e, F.order, F.q_sub, k, 2 * k, F.prim_gen,
           total_subminors, expected_sub, n_proj, pchecked, total_p0);
    free_logfield(&F);
    return EXIT_SUCCESS;
}

/* ==================== MODE 2: GRAPH (symplectic [I|Gamma_{F_p}] + bottom-up cuts) ==================== */
typedef struct {
    const logfield_t *F;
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
        for (int r = 0; r < m; r++)
            for (int c = 0; c < nm; c++) M[r][c] = job->Gamma[A_idx[r]][B_idx[c]];
        job->checked++;
        if (!full_row_rank_bottomup(job->F, M, m, nm)) job->failures++;
        if (it + 1 < job->end_idx) next_comb(n, m, A_idx);
    }
    return NULL;
}

/* Build explicit en x en trace-symmetric F_p matrix Gamma_{F_p} for the additive stabilizer [I | Gamma_{F_p}]:
 * Fix a self-dual or explicit trace form Tr(a*b) on F_q/F_p!
 * Specifically, with basis b_i = x^i (0 <= i < e), the Gram matrix T_{ij} = Tr_{F_q/F_p}(x^{i+j}) is symmetric
 * and invertible over F_p (nondegenerate trace form of separable extension F_q/F_p!).
 * For any alpha in F_q, the matrix M_T(alpha)_{ij} = Tr(alpha * x^{i+j}) IS SYMMETRIC over F_p!
 * Thus the block matrix Gamma_{F_p} with (u, v) block M_T(Gamma[u][v]) is SYMMETRIC iff Gamma = Gamma^T,
 * so H = [I_{en} | Gamma_{F_p}] satisfies exact symplectic commutation H Omega H^T = Gamma_{F_p} - Gamma_{F_p}^T = 0!
 */
static int verify_prime_field_symplectic(const logfield_t *F, const uint32_t Gamma[MAX_N][MAX_N], int n) {
    int e = F->e, p = F->p;
    int en = e * n;
    /* Compute F_p trace of every element via Frobenius sum: Tr(a) = sum_{s=0}^{e-1} a^{p^s} */
    int *tr_tbl = (int *)malloc((size_t)F->order * sizeof(int));
    if (!tr_tbl) return 0;
    for (uint32_t a = 0; a < F->order; a++) {
        uint32_t sum = 0, cur = a;
        for (int s = 0; s < e; s++) {
            sum = lf_add(F, sum, cur);
            /* raise cur to p-th power */
            if (cur != 0) {
                uint64_t idx = ((uint64_t)(uint32_t)F->log_tbl[cur] * (uint64_t)p) % (uint64_t)(F->order - 1U);
                cur = F->exp_tbl[idx];
            }
        }
        if (sum >= (uint32_t)p) { free(tr_tbl); return 0; }
        tr_tbl[a] = (int)sum;
    }
    /* Precompute x^k for 0 <= k < 2*e */
    uint32_t xpow[2 * MAX_DEG];
    xpow[0] = 1U;
    uint32_t x_elem = (e == 1) ? 1U : (uint32_t)p;
    for (int k = 1; k < 2 * e; k++) xpow[k] = lf_mul(F, xpow[k - 1], x_elem);

    /* Verify nondegeneracy of trace Gram matrix T_{ij} = Tr(x^{i+j}) mod p (det != 0) */
    int T[MAX_DEG][MAX_DEG];
    for (int i = 0; i < e; i++)
        for (int j = 0; j < e; j++) T[i][j] = tr_tbl[xpow[i + j]];
    int tr_rk = 0;
    for (int c = 0; c < e; c++) {
        int piv = -1;
        for (int r = tr_rk; r < e; r++) if (T[r][c] != 0) { piv = r; break; }
        if (piv < 0) { free(tr_tbl); return 0; }
        if (piv != tr_rk) for (int j = c; j < e; j++) { int t = T[tr_rk][j]; T[tr_rk][j] = T[piv][j]; T[piv][j] = t; }
        /* modular inverse in F_p */
        int inv_p = 1;
        for (int k = 1; k < p; k++) if ((T[tr_rk][c] * k) % p == 1) { inv_p = k; break; }
        for (int r = tr_rk + 1; r < e; r++) {
            int f = (T[r][c] * inv_p) % p;
            if (!f) continue;
            for (int j = c; j < e; j++) T[r][j] = (T[r][j] - (f * T[tr_rk][j]) % p + p) % p;
        }
        tr_rk++;
    }
    if (tr_rk != e) { free(tr_tbl); return 0; }

    /* Explicitly assemble en x en matrix B = Gamma_{F_p} and check H Omega H^T = B - B^T = 0 (and diag==0 in char 2) */
    int *B = (int *)malloc((size_t)(en * en) * sizeof(int));
    if (!B) { free(tr_tbl); return 0; }
    for (int u = 0; u < n; u++) {
        for (int v = 0; v < n; v++) {
            uint32_t g_uv = Gamma[u][v];
            for (int i = 0; i < e; i++) {
                for (int j = 0; j < e; j++) {
                    int val = tr_tbl[lf_mul(F, g_uv, xpow[i + j])];
                    B[(u * e + i) * en + (v * e + j)] = val;
                }
            }
        }
    }
    int ok = 1;
    for (int r = 0; r < en && ok; r++) {
        if (p == 2 && B[r * en + r] != 0) ok = 0;
        for (int c = r + 1; c < en && ok; c++) {
            if ((B[r * en + c] - B[c * en + r] + p) % p != 0) ok = 0;
        }
    }
    free(B);
    free(tr_tbl);
    return ok;
}

static int run_graph_mode(FILE *in, int nthreads) {
    logfield_t F;
    if (parse_field_header(in, &F, 0) != 0) return EXIT_FAILURE;
    int n = 0;
    if (fscanf(in, "\nn %d\n", &n) != 1 || n < 3 || n > MAX_N) {
        fprintf(stderr, "ERROR: invalid n\n");
        free_logfield(&F);
        return EXIT_FAILURE;
    }
    char mtag[32];
    if (fscanf(in, "%31s", mtag) != 1 || strcmp(mtag, "Gamma") != 0) {
        fprintf(stderr, "ERROR: expected Gamma tag before matrix\n");
        free_logfield(&F);
        return EXIT_FAILURE;
    }
    uint32_t Gamma[MAX_N][MAX_N];
    for (int r = 0; r < n; r++) {
        for (int c = 0; c < n; c++) {
            uint64_t val = 0;
            if (fscanf(in, "%" SCNu64, &val) != 1 || val >= (uint64_t)F.order) {
                fprintf(stderr, "ERROR: invalid Gamma[%d][%d]\n", r, c);
                free_logfield(&F);
                return EXIT_FAILURE;
            }
            Gamma[r][c] = (uint32_t)val;
        }
    }
    char extra[8];
    if (fscanf(in, "%7s", extra) == 1) {
        fprintf(stderr, "ERROR: unexpected trailing token '%s'\n", extra);
        free_logfield(&F);
        return EXIT_FAILURE;
    }
    for (int r = 0; r < n; r++) {
        if (F.p == 2 && Gamma[r][r] != 0) {
            fprintf(stderr, "FAIL: char-2 graph state must have zero diagonal\n");
            free_logfield(&F);
            return EXIT_FAILURE;
        }
        for (int c = r + 1; c < n; c++) {
            if (Gamma[r][c] != Gamma[c][r]) {
                fprintf(stderr, "FAIL: Gamma not symmetric at (%d,%d)\n", r, c);
                free_logfield(&F);
                return EXIT_FAILURE;
            }
        }
    }
    if (!verify_prime_field_symplectic(&F, Gamma, n)) {
        fprintf(stderr, "FAIL: prime-field symplectic stabilizer commutation failed\n");
        free_logfield(&F);
        return EXIT_FAILURE;
    }

    int m = n / 2;
    uint64_t total_cuts = ncr_u64(n, m);
    graph_job_t jobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        jobs[t].F = &F; jobs[t].n = n; jobs[t].m = m;
        memcpy(jobs[t].Gamma, Gamma, sizeof(Gamma));
        jobs[t].start_idx = (total_cuts * (uint64_t)t) / (uint64_t)nthreads;
        jobs[t].end_idx = (total_cuts * (uint64_t)(t + 1)) / (uint64_t)nthreads;
        jobs[t].checked = 0; jobs[t].failures = 0;
    }
    if (run_threads_checked(nthreads, graph_worker, jobs, sizeof(graph_job_t)) != 0) {
        free_logfield(&F);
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
        free_logfield(&F);
        return EXIT_FAILURE;
    }

    printf("{\"engine\":\"c2_logexp_subminors_bottomup\",\"mode\":\"graph\",\"status\":\"PASS\","
           "\"p\":%d,\"e\":%d,\"q\":%" PRIu32 ",\"n\":%d,\"m\":%d,\"prim_generator\":%" PRIu32 ","
           "\"prime_field_symplectic_dim\":%d,\"prime_field_symplectic_commuting\":true,"
           "\"cuts_checked\":%" PRIu64 ",\"cuts_expected\":%" PRIu64 ",\"cut_failures\":0}\n",
           F.p, F.e, F.order, n, m, F.prim_gen, F.e * n, checked, total_cuts);
    free_logfield(&F);
    return EXIT_SUCCESS;
}

/* ==================== MODE 3: ISO (bottom-up rank + GF(4) trace-Hermitian + direct index) ==================== */
typedef struct {
    int N;
    int r;
    uint32_t gx[MAX_ISO_R];
    uint32_t gz[MAX_ISO_R];
    uint64_t start_idx;
    uint64_t end_idx;
    int min_wt;
    uint64_t wt_counts[MAX_ISO_N + 1];
    uint64_t checked;
} iso2_job_t;

static void *iso2_worker(void *arg) {
    iso2_job_t *job = (iso2_job_t *)arg;
    int N = job->N, r = job->r;
    job->min_wt = N + 1;
    memset(job->wt_counts, 0, sizeof(job->wt_counts));
    job->checked = 0;
    for (uint64_t idx = job->start_idx; idx < job->end_idx; idx++) {
        uint32_t x = 0, z = 0;
        for (int b = 0; b < r; b++) {
            if ((idx >> b) & 1ULL) {
                x ^= job->gx[b];
                z ^= job->gz[b];
            }
        }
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
    uint32_t gx[MAX_ISO_R], gz[MAX_ISO_R];
    uint64_t g[MAX_ISO_R];
    for (int i = 0; i < r; i++) {
        uint64_t x = 0, z = 0;
        if (fscanf(in, "%" SCNu64 " %" SCNu64, &x, &z) != 2 || x > maskN || z > maskN) {
            fprintf(stderr, "ERROR: invalid iso generator %d\n", i);
            return EXIT_FAILURE;
        }
        gx[i] = (uint32_t)x; gz[i] = (uint32_t)z;
        g[i] = x | (z << N);
    }
    char extra[8];
    if (fscanf(in, "%7s", extra) == 1) {
        fprintf(stderr, "ERROR: unexpected trailing token '%s'\n", extra);
        return EXIT_FAILURE;
    }

    /* 1. Bottom-up right-to-left F_2 rank check */
    uint64_t M[MAX_ISO_R];
    memcpy(M, g, (size_t)r * sizeof(uint64_t));
    int cur = r - 1;
    for (int col = 2 * N - 1; col >= 0 && cur >= 0; col--) {
        int piv = -1;
        for (int i = cur; i >= 0; i--) if ((M[i] >> col) & 1ULL) { piv = i; break; }
        if (piv < 0) continue;
        uint64_t tmp = M[cur]; M[cur] = M[piv]; M[piv] = tmp;
        for (int i = cur - 1; i >= 0; i--) if ((M[i] >> col) & 1ULL) M[i] ^= M[cur];
        cur--;
    }
    if (cur != -1) {
        fprintf(stderr, "FAIL: iso generators not full rank (bottom-up)\n");
        return EXIT_FAILURE;
    }

    /* 2. Independent GF(4) trace-Hermitian commutation check: Tr(sum u_j * v_j^2) == 0 */
    const uint8_t mul4[4][4] = {{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};
    const uint8_t conj4[4] = {0, 1, 3, 2};
    const uint8_t tr4[4] = {0, 0, 1, 1}; /* Tr_{F_4/F_2}(a) = a + a^2 */
    for (int i = 0; i < r; i++) {
        for (int j = i; j < r; j++) {
            uint8_t acc = 0;
            for (int c = 0; c < N; c++) {
                uint8_t u = (uint8_t)(((gx[i] >> c) & 1U) | (((gz[i] >> c) & 1U) << 1));
                uint8_t v = (uint8_t)(((gx[j] >> c) & 1U) | (((gz[j] >> c) & 1U) << 1));
                acc ^= mul4[u][conj4[v]];
            }
            if (tr4[acc] != 0) {
                fprintf(stderr, "FAIL: GF(4) trace-Hermitian commutation failed for (%d,%d)\n", i, j);
                return EXIT_FAILURE;
            }
        }
    }

    /* 3. Direct binary-index enumeration of all 2^r - 1 nonzero codewords */
    uint64_t total_nz = (1ULL << r) - 1ULL;
    iso2_job_t jobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        jobs[t].N = N; jobs[t].r = r;
        memcpy(jobs[t].gx, gx, sizeof(gx));
        memcpy(jobs[t].gz, gz, sizeof(gz));
        jobs[t].start_idx = 1ULL + (total_nz * (uint64_t)t) / (uint64_t)nthreads;
        jobs[t].end_idx = 1ULL + (total_nz * (uint64_t)(t + 1)) / (uint64_t)nthreads;
    }
    if (run_threads_checked(nthreads, iso2_worker, jobs, sizeof(iso2_job_t)) != 0) {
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
        fprintf(stderr, "FAIL: iso min_wt=%d < required %d\n", min_wt, d_req);
        return EXIT_FAILURE;
    }
    uint64_t K = 1ULL << (N - r);
    printf("{\"engine\":\"c2_logexp_subminors_bottomup\",\"mode\":\"iso\",\"status\":\"PASS\","
           "\"N\":%d,\"r\":%d,\"K\":%" PRIu64 ",\"full_rank_bottomup\":true,"
           "\"gf4_trace_hermitian_orthogonal\":true,\"d_required\":%d,\"exact_min_wt\":%d,"
           "\"nonzero_words_checked\":%" PRIu64 ",\"weight_enumerator\":{",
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
