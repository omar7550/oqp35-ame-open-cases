/*
 * Phase 2 Engine C2: Algorithmically independent primitive-generator log/exp,
 * bottom-up reverse-pivot subminor certifier for Hermitian self-dual MDS
 * [2k, k, k+1]_{q^2} codes (AME(2k, q)) and their party-0 projections AME(2k-1, q).
 *
 * Algorithmic independence from C1:
 *   - Discovers and verifies a primitive multiplicative generator g of F_{q^2}^*
 *     of exact order Q-1 (failing closed if f(x) is reducible or has zero divisors).
 *   - Performs ALL field multiplications, inversions, and Frobenius conjugations
 *     via discrete log/exp lookup tables rather than polynomial reduction.
 *   - Checks BOTH left and right Hermitian unitarity (A * A^dagger = -I_k AND
 *     A^dagger * A = -I_k) directly on A.
 *   - Verifies MDS by exhaustively checking all proper square submatrices of A
 *     of every order s in {1..k} (sum_{s=1}^k C(k, s)^2 = C(2k, k) - 1 subminors)
 *     using bottom-up, right-to-left reverse-pivot Gaussian elimination.
 *   - Independently verifies the party-0 projection by checking all C(2k-1, k-1)
 *     (k-1) x (k-1) minors of the projected code via bottom-up reverse-pivot elimination.
 *
 * Strict build:
 *   gcc -std=c11 -O3 -Wall -Wextra -Werror -DNDEBUG \
 *       -fsanitize=undefined -fno-sanitize-recover=all -pthread \
 *       scripts/oqp35_ame_phase2_verify_c2.c -o verify_c2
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
#define MAX_Q 65536
#define MAX_K 16
#define MAX_THREADS 24

typedef struct {
    int p;
    int e;
    uint32_t Q;
    uint32_t q;
    uint32_t prim_gen;
    int mod_poly[MAX_DEG + 1];
    uint32_t exp_tbl[2 * MAX_Q];
    int32_t log_tbl[MAX_Q];
    uint32_t conj_tbl[MAX_Q];
    uint32_t neg_one;
} gf_log_t;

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

static uint32_t raw_poly_mul(int p, int e, const int *mod_poly, uint32_t a, uint32_t b) {
    if (a == 0 || b == 0) return 0;
    int ca[MAX_DEG], cb[MAX_DEG], prod[2 * MAX_DEG];
    uint32_t va = a, vb = b;
    for (int i = 0; i < e; i++) {
        ca[i] = (int)(va % (uint32_t)p); va /= (uint32_t)p;
        cb[i] = (int)(vb % (uint32_t)p); vb /= (uint32_t)p;
    }
    memset(prod, 0, sizeof(prod));
    for (int i = 0; i < e; i++) {
        if (ca[i] == 0) continue;
        for (int j = 0; j < e; j++) {
            if (cb[j] == 0) continue;
            prod[i + j] = (prod[i + j] + ca[i] * cb[j]) % p;
        }
    }
    for (int i = 2 * e - 2; i >= e; i--) {
        int c = prod[i];
        if (c == 0) continue;
        for (int j = 0; j <= e; j++) {
            int val = prod[i - e + j] - c * mod_poly[j];
            val %= p;
            if (val < 0) val += p;
            prod[i - e + j] = val;
        }
    }
    uint32_t res = 0;
    for (int i = e - 1; i >= 0; i--) {
        res = res * (uint32_t)p + (uint32_t)prod[i];
    }
    return res;
}

static int build_logexp_field(gf_log_t *gf) {
    if (gf->mod_poly[gf->e] != 1) return 0;
    uint32_t ord = gf->Q - 1U;
    uint8_t *seen = (uint8_t *)calloc(gf->Q, 1);
    if (!seen) return 0;

    int found = 0;
    for (uint32_t g = 2; g < gf->Q; g++) {
        memset(seen, 0, gf->Q);
        uint32_t cur = 1;
        int ok = 1;
        for (uint32_t step = 0; step < ord; step++) {
            if (cur == 0 || seen[cur]) { ok = 0; break; }
            seen[cur] = 1;
            gf->exp_tbl[step] = cur;
            cur = raw_poly_mul(gf->p, gf->e, gf->mod_poly, cur, g);
        }
        if (ok && cur == 1) {
            gf->prim_gen = g;
            found = 1;
            break;
        }
    }
    free(seen);
    if (!found) return 0;

    for (uint32_t i = 0; i < gf->Q; i++) gf->log_tbl[i] = -1;
    for (uint32_t step = 0; step < ord; step++) {
        uint32_t v = gf->exp_tbl[step];
        gf->exp_tbl[step + ord] = v;
        gf->log_tbl[v] = (int32_t)step;
    }
    gf->conj_tbl[0] = 0;
    for (uint32_t x = 1; x < gf->Q; x++) {
        uint64_t lg = ((uint64_t)(uint32_t)gf->log_tbl[x] * (uint64_t)gf->q) % (uint64_t)ord;
        gf->conj_tbl[x] = gf->exp_tbl[lg];
    }
    gf->neg_one = (gf->p == 2) ? 1U : (uint32_t)(gf->p - 1);
    return 1;
}

static inline uint32_t log_add(const gf_log_t *gf, uint32_t a, uint32_t b) {
    if (gf->p == 2) return a ^ b;
    uint32_t res = 0, mult = 1;
    for (int i = 0; i < gf->e; i++) {
        uint32_t da = a % (uint32_t)gf->p; a /= (uint32_t)gf->p;
        uint32_t db = b % (uint32_t)gf->p; b /= (uint32_t)gf->p;
        uint32_t s = da + db;
        if (s >= (uint32_t)gf->p) s -= (uint32_t)gf->p;
        res += s * mult;
        mult *= (uint32_t)gf->p;
    }
    return res;
}

static inline uint32_t log_sub(const gf_log_t *gf, uint32_t a, uint32_t b) {
    if (gf->p == 2) return a ^ b;
    uint32_t res = 0, mult = 1;
    for (int i = 0; i < gf->e; i++) {
        uint32_t da = a % (uint32_t)gf->p; a /= (uint32_t)gf->p;
        uint32_t db = b % (uint32_t)gf->p; b /= (uint32_t)gf->p;
        uint32_t s = (da >= db) ? (da - db) : (da + (uint32_t)gf->p - db);
        res += s * mult;
        mult *= (uint32_t)gf->p;
    }
    return res;
}

static inline uint32_t log_mul(const gf_log_t *gf, uint32_t a, uint32_t b) {
    if (a == 0 || b == 0) return 0;
    return gf->exp_tbl[(uint32_t)gf->log_tbl[a] + (uint32_t)gf->log_tbl[b]];
}

static inline uint32_t log_inv(const gf_log_t *gf, uint32_t a) {
    if (a == 0) return 0;
    uint32_t ord = gf->Q - 1U;
    uint32_t lg = (uint32_t)gf->log_tbl[a];
    return gf->exp_tbl[(lg == 0) ? 0U : (ord - lg)];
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

/* Bottom-up, right-to-left reverse-pivot Gaussian elimination. */
static int is_full_rank_bottomup(const gf_log_t *gf, int d, uint32_t M[MAX_K][MAX_K]) {
    for (int col = d - 1; col >= 0; col--) {
        int piv = -1;
        for (int r = col; r >= 0; r--) {
            if (M[r][col] != 0) { piv = r; break; }
        }
        if (piv < 0) return 0;
        if (piv != col) {
            for (int j = 0; j <= col; j++) {
                uint32_t t = M[col][j];
                M[col][j] = M[piv][j];
                M[piv][j] = t;
            }
        }
        uint32_t inv_p = log_inv(gf, M[col][col]);
        for (int r = col - 1; r >= 0; r--) {
            uint32_t v = M[r][col];
            if (v == 0) continue;
            uint32_t fac = log_mul(gf, v, inv_p);
            for (int j = 0; j < col; j++) {
                uint32_t term = log_mul(gf, fac, M[col][j]);
                M[r][j] = log_sub(gf, M[r][j], term);
            }
        }
    }
    return 1;
}

typedef struct {
    const gf_log_t *gf;
    int k;
    const uint32_t *A;
    uint64_t start_idx;
    uint64_t end_idx;
    uint64_t checked;
    uint64_t failures;
} subminor_job_t;

static void *subminor_worker(void *arg) {
    subminor_job_t *job = (subminor_job_t *)arg;
    if (job->start_idx >= job->end_idx) return NULL;
    int k = job->k;

    /* Global flat index over all pairs (row_comb, col_comb) of size s = 1..k. */
    uint64_t offsets[MAX_K + 2];
    uint64_t cks[MAX_K + 2];
    offsets[0] = 0;
    for (int s = 1; s <= k; s++) {
        cks[s] = binom_u64(k, s);
        offsets[s] = offsets[s - 1] + cks[s] * cks[s];
    }

    uint32_t M[MAX_K][MAX_K];
    for (int s = 1; s <= k; s++) {
        uint64_t seg_lo = offsets[s - 1];
        uint64_t seg_hi = offsets[s];
        uint64_t lo = (job->start_idx > seg_lo) ? job->start_idx : seg_lo;
        uint64_t hi = (job->end_idx < seg_hi) ? job->end_idx : seg_hi;
        if (lo >= hi) continue;

        uint64_t cs = cks[s];
        uint64_t rel = lo - seg_lo;
        uint64_t r_idx = rel / cs;
        uint64_t c_idx = rel % cs;
        int rcomb[MAX_K], ccomb[MAX_K];
        unrank_comb(k, s, r_idx, rcomb);
        unrank_comb(k, s, c_idx, ccomb);

        uint64_t count = hi - lo;
        for (uint64_t step = 0; step < count; step++) {
            for (int a = 0; a < s; a++) {
                for (int b = 0; b < s; b++) {
                    M[a][b] = job->A[rcomb[a] * MAX_K + ccomb[b]];
                }
            }
            if (!is_full_rank_bottomup(job->gf, s, M)) {
                job->failures++;
            }
            job->checked++;
            if (step + 1 < count) {
                c_idx++;
                if (c_idx < cs) {
                    (void)next_comb(k, s, ccomb);
                } else {
                    c_idx = 0;
                    r_idx++;
                    (void)next_comb(k, s, rcomb);
                    for (int j = 0; j < s; j++) ccomb[j] = j;
                }
            }
        }
    }
    return NULL;
}

typedef struct {
    const gf_log_t *gf;
    int rows;
    int cols;
    const uint32_t *G_proj;
    uint64_t start_idx;
    uint64_t end_idx;
    uint64_t checked;
    uint64_t failures;
} proj_job_t;

static void *proj_worker(void *arg) {
    proj_job_t *job = (proj_job_t *)arg;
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
                M[r][c] = job->G_proj[r * (2 * MAX_K) + comb[c]];
            }
        }
        if (!is_full_rank_bottomup(job->gf, d, M)) {
            job->failures++;
        }
        job->checked++;
        if (step + 1 < count) {
            if (!next_comb(n, d, comb)) break;
        }
    }
    return NULL;
}

static int run_threads_generic(int nthreads, void *(*fn)(void *), void *jobs, size_t stride) {
    pthread_t th[MAX_THREADS];
    int created = 0;
    for (int t = 0; t < nthreads; t++) {
        void *arg = (uint8_t *)jobs + (size_t)t * stride;
        int rc = pthread_create(&th[t], NULL, fn, arg);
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

    gf_log_t *gf = (gf_log_t *)calloc(1, sizeof(gf_log_t));
    if (!gf) {
        fclose(in);
        return 2;
    }
    uint64_t p_u64 = 0, e_u64 = 0;
    if (!expect_token_lit(in, "p") || !read_u64_in_range(in, 2ULL, 256ULL, &p_u64) ||
        !expect_token_lit(in, "e") || !read_u64_in_range(in, 2ULL, (uint64_t)MAX_DEG, &e_u64) ||
        !expect_token_lit(in, "poly")) {
        fprintf(stderr, "ERROR: malformed header or out-of-range p/e\n");
        free(gf);
        fclose(in);
        return 2;
    }
    gf->p = (int)p_u64;
    gf->e = (int)e_u64;
    if (!is_prime_int(gf->p) || (gf->e % 2) != 0) {
        fprintf(stderr, "ERROR: invalid prime p=%d or even extension degree e=%d\n", gf->p, gf->e);
        free(gf);
        fclose(in);
        return 2;
    }
    uint64_t Q64 = 1, q64 = 1;
    for (int i = 0; i < gf->e; i++) {
        Q64 *= (uint64_t)gf->p;
        if (i < gf->e / 2) q64 *= (uint64_t)gf->p;
        if (Q64 > MAX_Q) {
            fprintf(stderr, "ERROR: field order exceeds MAX_Q\n");
            free(gf);
            fclose(in);
            return 2;
        }
    }
    gf->Q = (uint32_t)Q64;
    gf->q = (uint32_t)q64;

    for (int i = 0; i <= gf->e; i++) {
        uint64_t c_u64 = 0;
        if (!read_u64_in_range(in, 0ULL, (uint64_t)(gf->p - 1), &c_u64)) {
            fprintf(stderr, "ERROR: invalid modulus polynomial coefficient\n");
            free(gf);
            fclose(in);
            return 2;
        }
        gf->mod_poly[i] = (int)c_u64;
    }

    uint64_t k_u64 = 0;
    if (!expect_token_lit(in, "k") || !read_u64_in_range(in, 2ULL, (uint64_t)MAX_K, &k_u64) ||
        !expect_token_lit(in, "A")) {
        fprintf(stderr, "ERROR: invalid k or missing A tag\n");
        free(gf);
        fclose(in);
        return 2;
    }
    int k = (int)k_u64;

    uint32_t A[MAX_K * MAX_K];
    memset(A, 0, sizeof(A));
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < k; j++) {
            uint64_t v = 0;
            if (!read_u64_in_range(in, 0ULL, (uint64_t)(gf->Q - 1U), &v)) {
                fprintf(stderr, "ERROR: invalid matrix entry at (%d,%d)\n", i, j);
                free(gf);
                fclose(in);
                return 2;
            }
            A[i * MAX_K + j] = (uint32_t)v;
        }
    }

    char extra[32] = {0};
    if (read_token_strict(in, extra, sizeof(extra)) != 0) {
        fprintf(stderr, "ERROR: trailing garbage token\n");
        free(gf);
        fclose(in);
        return 2;
    }
    fclose(in);

    if (!build_logexp_field(gf)) {
        fprintf(stderr, "ERROR: failed to construct primitive generator for F_{q^2}^* (reducible poly)\n");
        free(gf);
        return 1;
    }

    /* Check BOTH left and right Hermitian unitarity: A * A^dagger == -I_k AND A^dagger * A == -I_k. */
    int lr_unitary = 1;
    for (int a = 0; a < k && lr_unitary; a++) {
        for (int b = 0; b < k && lr_unitary; b++) {
            uint32_t left_acc = 0, right_acc = 0;
            for (int t = 0; t < k; t++) {
                left_acc = log_add(gf, left_acc, log_mul(gf, A[a * MAX_K + t], gf->conj_tbl[A[b * MAX_K + t]]));
                right_acc = log_add(gf, right_acc, log_mul(gf, gf->conj_tbl[A[t * MAX_K + a]], A[t * MAX_K + b]));
            }
            uint32_t expect = (a == b) ? gf->neg_one : 0U;
            if (left_acc != expect || right_acc != expect) lr_unitary = 0;
        }
    }
    if (!lr_unitary) {
        fprintf(stderr, "ERROR: A failed left/right Hermitian unitarity A*A^dag = A^dag*A = -I_k\n");
        free(gf);
        return 1;
    }

    /* Exhaustively check all C(2k, k) - 1 proper square submatrices of A (orders s = 1..k). */
    uint64_t total_subminors = binom_u64(2 * k, k) - 1ULL;
    subminor_job_t sjobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        sjobs[t].gf = gf;
        sjobs[t].k = k;
        sjobs[t].A = A;
        sjobs[t].start_idx = (total_subminors * (uint64_t)t) / (uint64_t)nthreads;
        sjobs[t].end_idx = (total_subminors * (uint64_t)(t + 1)) / (uint64_t)nthreads;
        sjobs[t].checked = 0;
        sjobs[t].failures = 0;
    }
    if (run_threads_generic(nthreads, subminor_worker, sjobs, sizeof(subminor_job_t)) != 0) {
        free(gf);
        return 1;
    }
    uint64_t subminors_checked = 0, subminor_failures = 0;
    for (int t = 0; t < nthreads; t++) {
        subminors_checked += sjobs[t].checked;
        subminor_failures += sjobs[t].failures;
    }

    /* Independent party-0 projection check. */
    int n = 2 * k;
    int n_proj = n - 1;
    int k_proj = k - 1;
    uint32_t G_proj[MAX_K * 2 * MAX_K];
    memset(G_proj, 0, sizeof(G_proj));
    for (int r = 0; r < k_proj; r++) {
        G_proj[r * (2 * MAX_K) + r] = 1;
        for (int c = 0; c < k; c++) {
            G_proj[r * (2 * MAX_K) + (k_proj + c)] = A[(r + 1) * MAX_K + c];
        }
    }
    int proj_hso = 1;
    for (int a = 0; a < k_proj && proj_hso; a++) {
        for (int b = 0; b < k_proj && proj_hso; b++) {
            uint32_t acc = 0;
            for (int c = 0; c < n_proj; c++) {
                acc = log_add(gf, acc, log_mul(gf, G_proj[a * (2 * MAX_K) + c], gf->conj_tbl[G_proj[b * (2 * MAX_K) + c]]));
            }
            if (acc != 0) proj_hso = 0;
        }
    }
    if (!proj_hso) {
        fprintf(stderr, "ERROR: party-0 projected code failed Hermitian self-orthogonality\n");
        free(gf);
        return 1;
    }

    uint64_t total_proj = binom_u64(n_proj, k_proj);
    proj_job_t pjobs[MAX_THREADS];
    for (int t = 0; t < nthreads; t++) {
        pjobs[t].gf = gf;
        pjobs[t].rows = k_proj;
        pjobs[t].cols = n_proj;
        pjobs[t].G_proj = G_proj;
        pjobs[t].start_idx = (total_proj * (uint64_t)t) / (uint64_t)nthreads;
        pjobs[t].end_idx = (total_proj * (uint64_t)(t + 1)) / (uint64_t)nthreads;
        pjobs[t].checked = 0;
        pjobs[t].failures = 0;
    }
    if (run_threads_generic(nthreads, proj_worker, pjobs, sizeof(proj_job_t)) != 0) {
        free(gf);
        return 1;
    }
    uint64_t proj_checked = 0, proj_failures = 0;
    for (int t = 0; t < nthreads; t++) {
        proj_checked += pjobs[t].checked;
        proj_failures += pjobs[t].failures;
    }

    int pass = (lr_unitary && proj_hso &&
                subminors_checked == total_subminors && subminor_failures == 0 &&
                proj_checked == total_proj && proj_failures == 0);

    printf("{\"engine\":\"c2_phase2_logexp_subminors_bottomup\",\"status\":\"%s\","
           "\"p\":%d,\"e\":%d,\"field_order\":%" PRIu32 ",\"q\":%" PRIu32 ","
           "\"k\":%d,\"n\":%d,\"prim_generator\":%" PRIu32 ",\"left_right_unitary\":%s,"
           "\"subminors_checked\":%" PRIu64 ",\"subminors_expected\":%" PRIu64 ",\"subminor_failures\":%" PRIu64 ","
           "\"projected_n\":%d,\"projected_party0_self_orthogonal\":%s,"
           "\"projected_minors_checked\":%" PRIu64 ",\"projected_minors_expected\":%" PRIu64 ","
           "\"projected_minor_failures\":%" PRIu64 "}\n",
           pass ? "PASS" : "FAIL",
           gf->p, gf->e, gf->Q, gf->q, k, n, gf->prim_gen,
           lr_unitary ? "true" : "false",
           subminors_checked, total_subminors, subminor_failures,
           n_proj, proj_hso ? "true" : "false",
           proj_checked, total_proj, proj_failures);

    free(gf);
    return pass ? 0 : 1;
}
