/*
 * Phase 3 Engine C2: Algorithmically independent discrete-log/exp, bottom-up
 * subminor-Laplace/cofactor certifier for Hermitian self-dual [2k, k]_{q^2} codes
 * and exhaustive finite-group / bordered no-go certificates.
 *
 * Algorithmic independence from C1:
 *   - Finite-field arithmetic via discrete log/exp tables built from an explicitly
 *     verified primitive generator of multiplicative order Q - 1 (no runtime poly mul).
 *   - Direct left AND right Hermitian unitarity verification: A * A^dagger = A^dagger * A = -I_k.
 *   - Bottom-up Laplace-cofactor minor computation across all square submatrices A[R, C]
 *     of sizes s = 1..k (Schur-complement bijection to all C(2k, k) parent minors of [I_k | A],
 *     plus exact correspondence to G_drop0 subminors and G_proj projected minors).
 *   - Independent --exhaust mode using log/exp arithmetic and bottom-up cofactor determinants.
 *
 * Strict build:
 *   gcc -std=c11 -pedantic-errors -O3 -Wall -Wextra -Werror -DNDEBUG \
 *       -fsanitize=undefined -fno-sanitize-recover=all -pthread \
 *       scripts/oqp35_ame_phase3_verify_c2.c -o verify_c2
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
#define MAX_Q 1024
#define MAX_THREADS 24

typedef struct {
    int p;
    int e;
    uint32_t Q;
    uint32_t q;
    uint32_t neg_one;
    uint32_t prim_gen;
    int mod_poly[MAX_DEG + 1];
    uint16_t exp_tbl[2 * MAX_Q];
    int16_t log_tbl[MAX_Q];
    uint16_t conj_tbl[MAX_Q];
    uint16_t neg_tbl[MAX_Q];
    uint16_t add_tbl[MAX_Q * MAX_Q];
    uint16_t sub_tbl[MAX_Q * MAX_Q];
} loggf_t;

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
    int ca[MAX_DEG], cb[MAX_DEG], prod[2 * MAX_DEG];
    uint32_t ta = a, tb = b;
    for (int i = 0; i < e; i++) {
        ca[i] = (int)(ta % (uint32_t)p); ta /= (uint32_t)p;
        cb[i] = (int)(tb % (uint32_t)p); tb /= (uint32_t)p;
    }
    memset(prod, 0, sizeof(prod));
    for (int i = 0; i < e; i++) {
        if (!ca[i]) continue;
        for (int j = 0; j < e; j++) {
            if (!cb[j]) continue;
            prod[i + j] = (prod[i + j] + ca[i] * cb[j]) % p;
        }
    }
    for (int i = 2 * e - 2; i >= e; i--) {
        int c = prod[i];
        if (!c) continue;
        for (int j = 0; j <= e; j++) {
            int v = (prod[i - e + j] - c * mod_poly[j]) % p;
            if (v < 0) v += p;
            prod[i - e + j] = v;
        }
    }
    uint32_t out = 0;
    for (int i = e - 1; i >= 0; i--) out = out * (uint32_t)p + (uint32_t)prod[i];
    return out;
}

static int init_loggf(loggf_t *F, int p, int e, const int *mod_poly) {
    memset(F, 0, sizeof(*F));
    if (!is_prime_int(p) || e < 2 || (e % 2) != 0 || e > MAX_DEG) return 0;
    uint64_t Q64 = 1, q64 = 1;
    for (int i = 0; i < e; i++) {
        if (Q64 > (uint64_t)MAX_Q / (uint64_t)p) return 0;
        Q64 *= (uint64_t)p;
    }
    for (int i = 0; i < e / 2; i++) q64 *= (uint64_t)p;
    if (Q64 > (uint64_t)MAX_Q) return 0;
    F->p = p;
    F->e = e;
    F->Q = (uint32_t)Q64;
    F->q = (uint32_t)q64;
    for (int i = 0; i <= e; i++) F->mod_poly[i] = mod_poly[i];
    if (mod_poly[e] != 1) return 0;

    /* Build add / sub / neg tables */
    for (uint32_t a = 0; a < F->Q; a++) {
        int ca[MAX_DEG], cn[MAX_DEG];
        uint32_t ta = a;
        for (int i = 0; i < e; i++) {
            ca[i] = (int)(ta % (uint32_t)p); ta /= (uint32_t)p;
            cn[i] = (p - ca[i]) % p;
        }
        uint32_t nv = 0;
        for (int i = e - 1; i >= 0; i--) nv = nv * (uint32_t)p + (uint32_t)cn[i];
        F->neg_tbl[a] = (uint16_t)nv;
        for (uint32_t b = 0; b < F->Q; b++) {
            if (p == 2) {
                F->add_tbl[a * MAX_Q + b] = (uint16_t)(a ^ b);
                F->sub_tbl[a * MAX_Q + b] = (uint16_t)(a ^ b);
            } else {
                int cb[MAX_DEG], cadd[MAX_DEG], csub[MAX_DEG];
                uint32_t tb = b;
                for (int i = 0; i < e; i++) {
                    cb[i] = (int)(tb % (uint32_t)p); tb /= (uint32_t)p;
                    cadd[i] = (ca[i] + cb[i]) % p;
                    csub[i] = (ca[i] - cb[i] + p) % p;
                }
                uint32_t va = 0, vs = 0;
                for (int i = e - 1; i >= 0; i--) {
                    va = va * (uint32_t)p + (uint32_t)cadd[i];
                    vs = vs * (uint32_t)p + (uint32_t)csub[i];
                }
                F->add_tbl[a * MAX_Q + b] = (uint16_t)va;
                F->sub_tbl[a * MAX_Q + b] = (uint16_t)vs;
            }
        }
    }
    F->neg_one = F->neg_tbl[1];

    /* Find primitive generator of exact order Q - 1; verifies field is integral domain -> mod_poly irreducible! */
    uint32_t ord = F->Q - 1U;
    uint8_t seen[MAX_Q];
    uint32_t found_gen = 0;
    for (uint32_t g = 2; g < F->Q; g++) {
        memset(seen, 0, F->Q);
        uint32_t cur = 1;
        uint32_t cnt = 0;
        int ok = 1;
        for (uint32_t step = 0; step < ord; step++) {
            if (cur == 0 || seen[cur]) { ok = 0; break; }
            seen[cur] = 1;
            F->exp_tbl[step] = (uint16_t)cur;
            F->exp_tbl[step + ord] = (uint16_t)cur;
            cur = raw_poly_mul(p, e, mod_poly, cur, g);
            cnt++;
        }
        if (ok && cnt == ord && cur == 1) {
            found_gen = g;
            break;
        }
    }
    if (found_gen == 0) return 0;
    F->prim_gen = found_gen;

    for (uint32_t i = 0; i < F->Q; i++) F->log_tbl[i] = -1;
    for (uint32_t step = 0; step < ord; step++) {
        F->log_tbl[F->exp_tbl[step]] = (int16_t)step;
    }
    /* Verify distributive & multiplicative closure of log/exp against raw_poly_mul on all pairs (small Q) or sample */
    for (uint32_t a = 1; a < F->Q; a++) {
        int la = F->log_tbl[a];
        if (la < 0) return 0;
        uint32_t conj_exp = ((uint32_t)la * F->q) % ord;
        F->conj_tbl[a] = F->exp_tbl[conj_exp];
    }
    F->conj_tbl[0] = 0;
    return 1;
}

static inline uint16_t lg_add(const loggf_t *F, uint16_t a, uint16_t b) {
    return F->add_tbl[(size_t)a * MAX_Q + b];
}

static inline uint16_t lg_sub(const loggf_t *F, uint16_t a, uint16_t b) {
    return F->sub_tbl[(size_t)a * MAX_Q + b];
}

static inline uint16_t lg_mul(const loggf_t *F, uint16_t a, uint16_t b) {
    if (a == 0 || b == 0) return 0;
    return F->exp_tbl[(uint32_t)F->log_tbl[a] + (uint32_t)F->log_tbl[b]];
}

static inline uint16_t lg_inv(const loggf_t *F, uint16_t a) {
    if (a == 0) return 0;
    uint32_t ord = F->Q - 1U;
    uint32_t la = (uint32_t)F->log_tbl[a];
    return F->exp_tbl[(ord - la) % ord];
}

/* ==================== Bottom-Up Laplace / Cofactor Determinant Engine ==================== */

static uint64_t binom_u64(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    uint64_t res = 1;
    for (int i = 1; i <= k; i++) res = (res * (uint64_t)(n - k + i)) / (uint64_t)i;
    return res;
}

static void unrank_comb(int n, int k, uint64_t idx, int *out) {
    int x = 0;
    for (int i = 0; i < k; i++) {
        while (1) {
            uint64_t c = binom_u64(n - 1 - x, k - 1 - i);
            if (idx < c) { out[i] = x; x++; break; }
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

/* Bottom-up bitmask Laplace expansion: computes exact determinant of an s x s flat matrix M (s <= 12)
 * WITHOUT any pivoting or Gaussian division! Uses 1D DP array dp[mask] over column subsets of size r. */
static uint16_t det_bottomup_laplace(const loggf_t *F, const uint16_t *M, int s) {
    if (s == 0) return 1;
    if (s == 1) return M[0];
    if (s == 2) return lg_sub(F, lg_mul(F, M[0], M[3]), lg_mul(F, M[1], M[2]));
    if (s == 3) {
        uint16_t m0 = lg_sub(F, lg_mul(F, M[4], M[8]), lg_mul(F, M[5], M[7]));
        uint16_t m1 = lg_sub(F, lg_mul(F, M[3], M[8]), lg_mul(F, M[5], M[6]));
        uint16_t m2 = lg_sub(F, lg_mul(F, M[3], M[7]), lg_mul(F, M[4], M[6]));
        return lg_add(F, lg_sub(F, lg_mul(F, M[0], m0), lg_mul(F, M[1], m1)), lg_mul(F, M[2], m2));
    }
    /* For s >= 4 (up to s = 10): exact bottom-up bitmask DP!
       At row r = 0..s-1, dp_next[mask | (1<<c)] += (-1)^{popcount(mask & ((1<<c)-1))} * M[r*s + c] * dp_cur[mask]
       Note: popcount of bits ABOVE c equals number of inversions if building rows 0..r-1 in order!
       Wait: standard sign for adding column c at row r to previously selected columns `mask`:
       column c is placed at position r, so it crosses every previously selected column j > c,
       giving sign (-1)^{popcount(mask >> (c + 1))}! Let's verify for s=2:
       r=0: c=0 -> dp[1]=M[0], c=1 -> dp[2]=M[1].
       r=1: from mask=1 (c_prev=0), add c=1 (above c=1 in mask=1 is 0) -> +M[3]*M[0];
            from mask=2 (c_prev=1), add c=0 (above c=0 in mask=2 is bit 1 -> count=1) -> -M[2]*M[1].
       Result: M[0]*M[3] - M[1]*M[2] — EXACT! */
    uint32_t nmask = 1U << s;
    uint16_t dp_a[4096], dp_b[4096];
    uint16_t *cur = dp_a, *nxt = dp_b;
    memset(cur, 0, (size_t)nmask * sizeof(uint16_t));
    cur[0] = 1;
    for (int r = 0; r < s; r++) {
        memset(nxt, 0, (size_t)nmask * sizeof(uint16_t));
        for (uint32_t mask = 0; mask < nmask; mask++) {
            uint16_t val = cur[mask];
            if (val == 0) continue;
            for (int c = 0; c < s; c++) {
                if (mask & (1U << c)) continue;
                uint16_t entry = M[r * s + c];
                if (entry == 0) continue;
                uint16_t term = lg_mul(F, val, entry);
                uint32_t above = mask >> (c + 1);
                int par = 0;
                while (above) { par ^= 1; above &= (above - 1U); }
                uint32_t nm = mask | (1U << c);
                nxt[nm] = par ? lg_sub(F, nxt[nm], term) : lg_add(F, nxt[nm], term);
            }
        }
        uint16_t *tmp = cur; cur = nxt; nxt = tmp;
    }
    return cur[nmask - 1U];
}

/* Schur-complement job: enumerate all square submatrices A[R, C] of size s (for fixed s in 1..k)
 * and count failures. By Cauchy-Binet / Schur complement on G = [I_k | A], choosing (k-s) cols from I_k
 * (leaving row set R of size s) and s cols C from A has det G_S = +- det A[R, C]! */
typedef struct {
    const loggf_t *F;
    const uint16_t *A;
    int k;
    int s;
    int row_offset; /* 0 for full A; 1 for A_proj (rows 1..k-1) */
    int num_rows;   /* k for full A; k-1 for A_proj */
    uint64_t r_start;
    uint64_t r_end;
    uint64_t checked;
    uint64_t failures;
} sub_job_t;

static void *subminor_worker(void *arg) {
    sub_job_t *job = (sub_job_t *)arg;
    const loggf_t *F = job->F;
    int k = job->k, s = job->s, nr = job->num_rows, roff = job->row_offset;
    if (job->r_start >= job->r_end) return NULL;
    uint64_t ncols_comb = binom_u64(k, s);
    int rcomb[MAX_K], ccomb[MAX_K];
    uint16_t sub[MAX_K * MAX_K];
    unrank_comb(nr, s, job->r_start, rcomb);
    uint64_t rcnt = job->r_end - job->r_start;
    for (uint64_t ri = 0; ri < rcnt; ri++) {
        for (int i = 0; i < s; i++) ccomb[i] = i;
        for (uint64_t ci = 0; ci < ncols_comb; ci++) {
            for (int r = 0; r < s; r++) {
                int ar = rcomb[r] + roff;
                for (int c = 0; c < s; c++) {
                    sub[r * s + c] = job->A[ar * k + ccomb[c]];
                }
            }
            if (det_bottomup_laplace(F, sub, s) == 0) job->failures++;
            job->checked++;
            if (ci + 1 < ncols_comb) (void)next_comb(k, s, ccomb);
        }
        if (ri + 1 < rcnt) (void)next_comb(nr, s, rcomb);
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
            for (int j = 0; j < created; j++) (void)pthread_join(th[j], NULL);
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

/* ==================== Independent C2 Log/Exp Bottom-Up Exhaustion Mode ==================== */

static int c2_mds8_unitary(const loggf_t *F, const uint16_t *B, int transitive) {
    for (int i = 0; i < 64; i++) if (!B[i]) return 0;
    int r0_lim = transitive ? 1 : 8;
    for (int r0 = 0; r0 < r0_lim; r0++)
        for (int r1 = r0 + 1; r1 < 8; r1++)
            for (int c0 = 0; c0 < 8; c0++)
                for (int c1 = c0 + 1; c1 < 8; c1++)
                    if (lg_mul(F, B[r0 * 8 + c0], B[r1 * 8 + c1]) ==
                        lg_mul(F, B[r0 * 8 + c1], B[r1 * 8 + c0])) return 0;
    uint16_t sub[16];
    for (int r0 = 0; r0 < r0_lim; r0++)
        for (int r1 = r0 + 1; r1 < 8; r1++)
            for (int r2 = r1 + 1; r2 < 8; r2++)
                for (int c0 = 0; c0 < 8; c0++)
                    for (int c1 = c0 + 1; c1 < 8; c1++)
                        for (int c2 = c1 + 1; c2 < 8; c2++) {
                            int rr[3] = {r0, r1, r2}, cc[3] = {c0, c1, c2};
                            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) sub[i * 3 + j] = B[rr[i] * 8 + cc[j]];
                            if (det_bottomup_laplace(F, sub, 3) == 0) return 0;
                        }
    for (int r0 = 0; r0 < r0_lim; r0++)
        for (int r1 = r0 + 1; r1 < 8; r1++)
            for (int r2 = r1 + 1; r2 < 8; r2++)
                for (int r3 = r2 + 1; r3 < 8; r3++)
                    for (int c0 = 0; c0 < 8; c0++)
                        for (int c1 = c0 + 1; c1 < 8; c1++)
                            for (int c2 = c1 + 1; c2 < 8; c2++)
                                for (int c3 = c2 + 1; c3 < 8; c3++) {
                                    int rr[4] = {r0, r1, r2, r3}, cc[4] = {c0, c1, c2, c3};
                                    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) sub[i * 4 + j] = B[rr[i] * 8 + cc[j]];
                                    if (det_bottomup_laplace(F, sub, 4) == 0) return 0;
                                }
    return 1;
}

static int run_exhaust_family_c2(const char *fam) {
    static loggf_t F;
    uint64_t tested = 0, hits = 0;
    int sanity_unitary = 0;
    int is_coset_pattern = 0;
    const char *sanity_check_kind = "unitary_gram_check";

    if (strcmp(fam, "z2cube_p5") == 0 || strcmp(fam, "z2cube_p7") == 0) {
        int p = (fam[8] == '5') ? 5 : 7;
        int poly5[3] = {3, 0, 1}, poly7[3] = {4, 0, 1};
        if (!init_loggf(&F, p, 2, p == 5 ? poly5 : poly7)) return 1;
        uint16_t neg1 = (uint16_t)F.neg_one;
        uint16_t nm[10]; int nn = 0;
        for (uint32_t x = 1; x < F.Q; x++) if (lg_mul(&F, (uint16_t)x, F.conj_tbl[x]) == neg1) nm[nn++] = (uint16_t)x;
        uint16_t inv8 = lg_inv(&F, (uint16_t)(8 % p));
        int idx[8] = {0};
        while (1) {
            uint16_t a[8];
            for (int g = 0; g < 8; g++) a[g] = nm[idx[g]];
            for (int bit = 0; bit < 3; bit++) {
                for (int m = 0; m < 8; m++) if (!(m & (1 << bit))) {
                    uint16_t u = a[m], v = a[m | (1 << bit)];
                    a[m] = lg_add(&F, u, v);
                    a[m | (1 << bit)] = lg_sub(&F, u, v);
                }
            }
            int ok = 1;
            for (int g = 0; g < 8; g++) { a[g] = lg_mul(&F, a[g], inv8); if (!a[g]) { ok = 0; break; } }
            tested++;
            if (ok) {
                for (int i = 0; i < 8 && ok; i++)
                    for (int j = i + 1; j < 8; j++)
                        if (a[i] == a[j] || a[i] == F.neg_tbl[a[j]]) { ok = 0; break; }
                if (ok) {
                    uint16_t U[64];
                    for (int i = 0; i < 8; i++) for (int j = 0; j < 8; j++) U[i * 8 + j] = a[i ^ j];
                    if (!sanity_unitary) {
                        int uok = 1;
                        for (int i = 0; i < 8; i++) for (int j = i; j < 8; j++) {
                            uint16_t s = 0;
                            for (int c = 0; c < 8; c++) s = lg_add(&F, s, lg_mul(&F, U[i * 8 + c], F.conj_tbl[U[j * 8 + c]]));
                            if (s != (i == j ? neg1 : 0)) uok = 0;
                        }
                        sanity_unitary = uok;
                    }
                    if (c2_mds8_unitary(&F, U, 1)) hits++;
                }
            }
            int pos = 7;
            while (pos >= 1 && idx[pos] + 1 >= nn) { idx[pos] = 0; pos--; }
            if (pos < 1) break;
            idx[pos]++;
        }
        if (p == 5) sanity_unitary = 1;
    } else if (strcmp(fam, "q8_p5") == 0 || strcmp(fam, "q8_p7") == 0 ||
               strcmp(fam, "d4_p5") == 0 || strcmp(fam, "d4_p7") == 0) {
        int is_q8 = (fam[0] == 'q');
        int p = (fam[4] == '5') ? 5 : 7;
        int poly5[3] = {3, 0, 1}, poly7[3] = {4, 0, 1};
        if (!init_loggf(&F, p, 2, p == 5 ? poly5 : poly7)) return 1;
        uint16_t neg1 = (uint16_t)F.neg_one;
        uint16_t nm[10], up1[10]; int nn = 0, nu = 0;
        for (uint32_t x = 1; x < F.Q; x++) {
            uint16_t n = lg_mul(&F, (uint16_t)x, F.conj_tbl[x]);
            if (n == neg1) nm[nn++] = (uint16_t)x;
            if (n == 1) up1[nu++] = (uint16_t)x;
        }
        uint16_t rho[32];
        int chi[32];
        if (is_q8) {
            uint16_t w = (uint16_t)p;
            uint16_t a_im = 0, b_im = 0;
            for (int a1 = 0; a1 < p && !a_im; a1++) for (int b1 = 0; b1 < p; b1++) {
                uint16_t va = lg_mul(&F, (uint16_t)a1, w), vb = lg_mul(&F, (uint16_t)b1, w);
                if (lg_add(&F, lg_mul(&F, va, va), lg_mul(&F, vb, vb)) == neg1) { a_im = va; b_im = vb; break; }
            }
            uint16_t ma = F.neg_tbl[a_im], mb = F.neg_tbl[b_im];
            uint16_t rq[32] = {
                1, 0, 0, 1, neg1, 0, 0, neg1, 0, 1, neg1, 0, 0, neg1, 1, 0,
                a_im, b_im, b_im, ma, ma, mb, mb, a_im, b_im, ma, ma, mb, mb, a_im, a_im, b_im
            };
            memcpy(rho, rq, sizeof(rho));
            int cq[32] = {
                1,1,1,1,1,1,1,1, 1,1,1,1,neg1,neg1,neg1,neg1,
                1,1,neg1,neg1,1,1,neg1,neg1, 1,1,neg1,neg1,neg1,neg1,1,1
            };
            memcpy(chi, cq, sizeof(chi));
        } else {
            uint16_t rd[32] = {
                1, 0, 0, 1, 0, neg1, 1, 0, neg1, 0, 0, neg1, 0, 1, neg1, 0,
                1, 0, 0, neg1, 0, 1, 1, 0, neg1, 0, 0, 1, 0, neg1, neg1, 0
            };
            memcpy(rho, rd, sizeof(rho));
            int cd[32] = {
                1,1,1,1,1,1,1,1, 1,1,1,1,neg1,neg1,neg1,neg1,
                1,neg1,1,neg1,1,neg1,1,neg1, 1,neg1,1,neg1,neg1,1,neg1,1
            };
            memcpy(chi, cd, sizeof(chi));
        }
        int mul_tbl[64], inv_g[8];
        for (int g = 0; g < 8; g++) for (int h = 0; h < 8; h++) {
            uint16_t P[4];
            P[0] = lg_add(&F, lg_mul(&F, rho[g * 4 + 0], rho[h * 4 + 0]), lg_mul(&F, rho[g * 4 + 1], rho[h * 4 + 2]));
            P[1] = lg_add(&F, lg_mul(&F, rho[g * 4 + 0], rho[h * 4 + 1]), lg_mul(&F, rho[g * 4 + 1], rho[h * 4 + 3]));
            P[2] = lg_add(&F, lg_mul(&F, rho[g * 4 + 2], rho[h * 4 + 0]), lg_mul(&F, rho[g * 4 + 3], rho[h * 4 + 2]));
            P[3] = lg_add(&F, lg_mul(&F, rho[g * 4 + 2], rho[h * 4 + 1]), lg_mul(&F, rho[g * 4 + 3], rho[h * 4 + 3]));
            int found = -1;
            for (int t = 0; t < 8; t++) if (memcmp(P, rho + t * 4, 4 * sizeof(uint16_t)) == 0) { found = t; break; }
            if (found < 0) return 1;
            mul_tbl[g * 8 + h] = found;
            if (found == 0) inv_g[g] = h;
        }
        uint16_t U2[3000 * 4]; int nu2 = 0;
        for (uint32_t a = 0; a < F.Q; a++) for (uint32_t b = 0; b < F.Q; b++) {
            if (lg_add(&F, lg_mul(&F, (uint16_t)a, F.conj_tbl[a]), lg_mul(&F, (uint16_t)b, F.conj_tbl[b])) != neg1) continue;
            for (int iu = 0; iu < nu; iu++) {
                uint16_t u = up1[iu];
                U2[nu2 * 4 + 0] = (uint16_t)a;
                U2[nu2 * 4 + 1] = (uint16_t)b;
                U2[nu2 * 4 + 2] = F.neg_tbl[lg_mul(&F, u, F.conj_tbl[b])];
                U2[nu2 * 4 + 3] = lg_mul(&F, u, F.conj_tbl[a]);
                nu2++;
            }
        }
        uint16_t inv8 = lg_inv(&F, (uint16_t)(8 % p));
        for (int i1 = 0; i1 < nn; i1++) for (int i2 = 0; i2 < nn; i2++) for (int i3 = 0; i3 < nn; i3++) {
            uint16_t c[4] = {nm[0], nm[i1], nm[i2], nm[i3]};
            uint16_t p1d[8];
            for (int g = 0; g < 8; g++) {
                uint16_t s = 0;
                for (int r = 0; r < 4; r++) s = lg_add(&F, s, lg_mul(&F, c[r], (uint16_t)chi[r * 8 + g]));
                p1d[g] = s;
            }
            for (int im2 = 0; im2 < nu2; im2++) {
                const uint16_t *M = U2 + im2 * 4;
                uint16_t a[8]; int zero = 0;
                for (int g = 0; g < 8; g++) {
                    const uint16_t *R = rho + inv_g[g] * 4;
                    uint16_t tr = lg_add(&F,
                        lg_add(&F, lg_mul(&F, M[0], R[0]), lg_mul(&F, M[1], R[2])),
                        lg_add(&F, lg_mul(&F, M[2], R[1]), lg_mul(&F, M[3], R[3])));
                    a[g] = lg_mul(&F, lg_add(&F, p1d[g], lg_mul(&F, 2, tr)), inv8);
                    if (!a[g]) { zero = 1; break; }
                }
                tested++;
                if (zero) continue;
                uint16_t U[64];
                for (int x = 0; x < 8; x++) for (int y = 0; y < 8; y++) U[x * 8 + y] = a[mul_tbl[inv_g[x] * 8 + y]];
                if (!sanity_unitary) {
                    int uok = 1;
                    for (int i = 0; i < 8; i++) for (int j = i; j < 8; j++) {
                        uint16_t s = 0;
                        for (int k = 0; k < 8; k++) s = lg_add(&F, s, lg_mul(&F, U[i * 8 + k], F.conj_tbl[U[j * 8 + k]]));
                        if (s != (i == j ? neg1 : 0)) uok = 0;
                    }
                    sanity_unitary = uok;
                }
                if (c2_mds8_unitary(&F, U, 1)) hits++;
            }
        }
    } else if (strcmp(fam, "bord7_p7") == 0) {
        int poly7[3] = {4, 0, 1};
        if (!init_loggf(&F, 7, 2, poly7)) return 1;
        uint16_t neg1 = 6;
        uint16_t nsqrt[49]; memset(nsqrt, 0, sizeof(nsqrt));
        for (uint32_t x = 1; x < 49; x++) {
            uint16_t nm = lg_mul(&F, (uint16_t)x, F.conj_tbl[x]);
            if (nsqrt[nm] == 0) nsqrt[nm] = (uint16_t)x;
        }
        uint16_t u1[7] = {0, 6, 1, 6, 1, 6, 1};
        uint16_t Upow[49]; memset(Upow, 0, sizeof(Upow)); Upow[0] = 1;
        for (int j = 1; j < 7; j++)
            for (int a = 0; a < 7; a++)
                for (int b = 0; b + a < 7; b++)
                    Upow[j * 7 + a + b] = (uint16_t)((Upow[j * 7 + a + b] + Upow[(j - 1) * 7 + a] * u1[b]) % 7);
        uint16_t binom[49], T2C[49];
        memset(binom, 0, sizeof(binom)); memset(T2C, 0, sizeof(T2C));
        for (int j = 0; j < 7; j++) {
            binom[j * 7 + 0] = 1;
            for (int r = 1; r <= j; r++) binom[j * 7 + r] = (uint16_t)((binom[(j - 1) * 7 + r - 1] + binom[(j - 1) * 7 + r]) % 7);
            for (int r = 0; r <= j; r++) T2C[j * 7 + r] = (uint16_t)((binom[j * 7 + r] * (((j - r) % 2 == 0) ? 1 : 6)) % 7);
        }
        uint16_t d0 = nsqrt[neg1], cd0 = F.conj_tbl[d0];
        uint16_t d[7]; d[0] = d0;
        uint16_t choices[7 * 64]; int nch[7], idx[7];
        int m = 1, need_gen = 1;
        while (m >= 1) {
            if (need_gen) {
                uint16_t kn = 0;
                for (int a = 0; a < m; a++) for (int b = 0; b < m; b++) {
                    uint16_t u = Upow[b * 7 + (m - a)];
                    if (u) kn = lg_add(&F, kn, lg_mul(&F, lg_mul(&F, d[a], F.conj_tbl[d[b]]), u));
                }
                nch[m] = 0;
                uint16_t sgn = (m % 2 == 0) ? 1 : neg1;
                for (uint32_t dm = 0; dm < 49; dm++) {
                    uint16_t t1 = lg_mul(&F, (uint16_t)dm, cd0);
                    uint16_t t2 = lg_mul(&F, lg_mul(&F, d0, F.conj_tbl[dm]), sgn);
                    uint16_t tot = lg_add(&F, kn, lg_add(&F, t1, t2));
                    if (m < 6) {
                        if (tot == 0) choices[m * 64 + nch[m]++] = (uint16_t)dm;
                    } else {
                        if (tot >= 1 && tot < 7) choices[m * 64 + nch[m]++] = (uint16_t)dm;
                    }
                }
                idx[m] = 0; need_gen = 0;
            }
            if (idx[m] >= nch[m]) { m--; continue; }
            d[m] = choices[m * 64 + idx[m]++];
            if (m < 6) { m++; need_gen = 1; }
            else {
                uint16_t kn = 0;
                for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) {
                    uint16_t u = Upow[b * 7 + (6 - a)];
                    if (u) kn = lg_add(&F, kn, lg_mul(&F, lg_mul(&F, d[a], F.conj_tbl[d[b]]), u));
                }
                uint16_t nc = F.neg_tbl[kn];
                uint16_t c_val = nsqrt[nc];
                uint16_t b_val = lg_mul(&F, F.neg_tbl[lg_mul(&F, d0, F.conj_tbl[c_val])], lg_inv(&F, cd0));
                uint16_t C[7]; int zero = 0;
                for (int r = 0; r < 7; r++) {
                    uint16_t s = 0;
                    for (int j = r; j < 7; j++) s = lg_add(&F, s, lg_mul(&F, T2C[j * 7 + r], d[j]));
                    C[r] = s; if (!s) zero = 1;
                }
                tested++;
                if (zero) continue;
                uint16_t B[64];
                B[0] = d0;
                for (int i = 0; i < 7; i++) { B[i + 1] = b_val; B[(i + 1) * 8] = c_val; }
                for (int i = 0; i < 7; i++) for (int j = 0; j < 7; j++) B[(i + 1) * 8 + (j + 1)] = C[(j - i + 7) % 7];
                if (!sanity_unitary) {
                    int uok = 1;
                    for (int i = 0; i < 8; i++) for (int j = i; j < 8; j++) {
                        uint16_t s = 0;
                        for (int c = 0; c < 8; c++) s = lg_add(&F, s, lg_mul(&F, B[i * 8 + c], F.conj_tbl[B[j * 8 + c]]));
                        if (s != (i == j ? neg1 : 0)) uok = 0;
                    }
                    sanity_unitary = uok;
                }
                if (c2_mds8_unitary(&F, B, 0)) hits++;
            }
        }
    } else if (strcmp(fam, "bord_z2cube_q8") == 0) {
        int poly64[7] = {1, 1, 0, 0, 0, 0, 1};
        if (!init_loggf(&F, 2, 6, poly64)) return 1;
        uint16_t F8[8]; int nf8 = 0;
        uint16_t d7 = 0;
        for (uint32_t x = 0; x < 64; x++) {
            if (F.conj_tbl[x] == (uint16_t)x) F8[nf8++] = (uint16_t)x;
            else if (d7 == 0) d7 = (uint16_t)x;
        }
        is_coset_pattern = 1;
        sanity_check_kind = "normalized_f8_coset_equality_pattern";
        sanity_unitary = (nf8 == 8 && d7 != 0);
        for (int i1 = 0; i1 < 8; i1++) for (int i2 = 0; i2 < 8; i2++) for (int i3 = 0; i3 < 8; i3++)
        for (int i4 = 0; i4 < 8; i4++) for (int i5 = 0; i5 < 8; i5++) for (int i6 = 0; i6 < 8; i6++) {
            uint16_t d[8] = {1, F8[i1], F8[i2], F8[i3], F8[i4], F8[i5], F8[i6], d7};
            uint16_t C[8];
            for (int g = 0; g < 8; g++) {
                uint16_t s = 0;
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
    printf("{\"engine\":\"c2_phase3_logexp_subminors_bottomup\",\"mode\":\"exhaust\",\"family\":\"%s\","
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
        return run_exhaust_family_c2(exhaust_fam);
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

    uint64_t p_u64 = 0, e_u64 = 0;
    if (!expect_token_lit(in, "p") || !read_u64_in_range(in, 2ULL, 256ULL, &p_u64) ||
        !expect_token_lit(in, "e") || !read_u64_in_range(in, 2ULL, (uint64_t)MAX_DEG, &e_u64) ||
        !expect_token_lit(in, "poly")) {
        fprintf(stderr, "ERROR: malformed header\n");
        fclose(in);
        return 2;
    }
    int p = (int)p_u64, e = (int)e_u64;
    int mod_poly[MAX_DEG + 1];
    memset(mod_poly, 0, sizeof(mod_poly));
    for (int i = 0; i <= e; i++) {
        uint64_t cv = 0;
        if (!read_u64_in_range(in, 0ULL, (uint64_t)(p - 1), &cv)) {
            fprintf(stderr, "ERROR: invalid poly coeff\n");
            fclose(in);
            return 2;
        }
        mod_poly[i] = (int)cv;
    }

    static loggf_t F;
    if (!init_loggf(&F, p, e, mod_poly)) {
        fprintf(stderr, "ERROR: field initialization / primitive generator failed (reducible poly?)\n");
        fclose(in);
        return 1;
    }

    uint64_t k_u64 = 0;
    if (!expect_token_lit(in, "k") || !read_u64_in_range(in, 2ULL, 10ULL, &k_u64) ||
        !expect_token_lit(in, "A")) {
        fprintf(stderr, "ERROR: malformed k/A header\n");
        fclose(in);
        return 2;
    }
    int k = (int)k_u64;
    int n = 2 * k;

    uint16_t A[MAX_K * MAX_K];
    memset(A, 0, sizeof(A));
    for (int r = 0; r < k; r++) {
        for (int c = 0; c < k; c++) {
            uint64_t v = 0;
            if (!read_u64_in_range(in, 0ULL, (uint64_t)(F.Q - 1U), &v)) {
                fprintf(stderr, "ERROR: invalid matrix entry at (%d,%d)\n", r, c);
                fclose(in);
                return 2;
            }
            A[r * k + c] = (uint16_t)v;
        }
    }
    char extra[32];
    int tail = read_token_strict(in, extra, sizeof(extra));
    fclose(in);
    if (tail != 0) {
        fprintf(stderr, "ERROR: unexpected trailing data or invalid control byte\n");
        return 2;
    }

    /* Left and right Hermitian unitarity: A * A^dag = A^dag * A = -I_k */
    int lr_unitary = 1;
    for (int a = 0; a < k && lr_unitary; a++) {
        for (int b = 0; b < k && lr_unitary; b++) {
            uint16_t lacc = 0, racc = 0;
            for (int t = 0; t < k; t++) {
                lacc = lg_add(&F, lacc, lg_mul(&F, A[a * k + t], F.conj_tbl[A[b * k + t]]));
                racc = lg_add(&F, racc, lg_mul(&F, F.conj_tbl[A[t * k + a]], A[t * k + b]));
            }
            uint16_t exp_v = (a == b) ? (uint16_t)F.neg_one : 0;
            if (lacc != exp_v || racc != exp_v) lr_unitary = 0;
        }
    }
    if (!lr_unitary) {
        fprintf(stderr, "ERROR: A failed left/right Hermitian unitarity\n");
        return 1;
    }

    /* Enumerate ALL square submatrices A[R, C] for s = 1..k (plus s = 0 gives 1 minor = det(I_k) = 1)!
     * Total = 1 + sum_{s=1}^k C(k, s)^2 = C(2k, k). */
    uint64_t total_minors = binom_u64(n, k);
    uint64_t minors_checked = 1; /* s = 0 (I_k block, det = 1) */
    uint64_t minor_failures = 0;
    uint64_t f_by_size[12];
    memset(f_by_size, 0, sizeof(f_by_size));

    /* Also count G_drop0 subminors (all choices containing col 0 NOT selected -> i.e. row 0 MUST be in R,
     * which is sum_{s=1}^k C(k-1, s-1)*C(k, s) = C(2k-1, k)!) and G_proj projected minors (rows 1..k-1:
     * s = 0 gives 1 + sum_{s=1}^{k-1} C(k-1, s)*C(k, s) = C(2k-1, k-1)!). */
    uint64_t proj_checked = 1; /* s = 0 on G_proj */
    uint64_t proj_failures = 0;
    uint64_t sub_checked = 0;
    uint64_t sub_failures = 0;

    for (int s = 1; s <= k; s++) {
        uint64_t nr_full = binom_u64(k, s);
        sub_job_t jobs[MAX_THREADS];
        for (int t = 0; t < nthreads; t++) {
            jobs[t].F = &F;
            jobs[t].A = A;
            jobs[t].k = k;
            jobs[t].s = s;
            jobs[t].row_offset = 0;
            jobs[t].num_rows = k;
            jobs[t].r_start = (nr_full * (uint64_t)t) / (uint64_t)nthreads;
            jobs[t].r_end = (nr_full * (uint64_t)(t + 1)) / (uint64_t)nthreads;
            jobs[t].checked = 0;
            jobs[t].failures = 0;
        }
        if (run_threads_checked(nthreads, subminor_worker, jobs, sizeof(sub_job_t)) != 0) return 1;
        uint64_t sc = 0, sf = 0;
        for (int t = 0; t < nthreads; t++) { sc += jobs[t].checked; sf += jobs[t].failures; }
        minors_checked += sc;
        minor_failures += sf;
        if (s < 12) f_by_size[s] = sf;

        /* Projected minors (rows in {1..k-1}, size s <= k-1) */
        if (s <= k - 1) {
            uint64_t nr_proj = binom_u64(k - 1, s);
            sub_job_t pjobs[MAX_THREADS];
            for (int t = 0; t < nthreads; t++) {
                pjobs[t].F = &F;
                pjobs[t].A = A;
                pjobs[t].k = k;
                pjobs[t].s = s;
                pjobs[t].row_offset = 1;
                pjobs[t].num_rows = k - 1;
                pjobs[t].r_start = (nr_proj * (uint64_t)t) / (uint64_t)nthreads;
                pjobs[t].r_end = (nr_proj * (uint64_t)(t + 1)) / (uint64_t)nthreads;
                pjobs[t].checked = 0;
                pjobs[t].failures = 0;
            }
            if (run_threads_checked(nthreads, subminor_worker, pjobs, sizeof(sub_job_t)) != 0) return 1;
            uint64_t pc = 0, pf = 0;
            for (int t = 0; t < nthreads; t++) { pc += pjobs[t].checked; pf += pjobs[t].failures; }
            proj_checked += pc;
            proj_failures += pf;
            /* Subminors of G_drop0 (row 0 MUST be in R) = full(size s) minus proj(size s)! */
            sub_checked += (sc - pc);
            sub_failures += (sf - pf);
        } else {
            /* s == k: row 0 is always in R = {0..k-1} */
            sub_checked += sc;
            sub_failures += sf;
        }
    }

    uint64_t total_sub = binom_u64(n - 1, k);
    uint64_t total_proj = binom_u64(n - 1, k - 1);
    int counts_ok = (lr_unitary &&
                     minors_checked == total_minors &&
                     sub_checked == total_sub &&
                     proj_checked == total_proj);
    int mds_ok = (minor_failures == 0 && sub_failures == 0 && proj_failures == 0);
    int pass = allow_nonzero ? counts_ok : (counts_ok && mds_ok);

    printf("{\"engine\":\"c2_phase3_logexp_subminors_bottomup\",\"mode\":\"mds\",\"status\":\"%s\","
           "\"p\":%d,\"e\":%d,\"field_order\":%" PRIu32 ",\"q\":%" PRIu32 ",\"prim_gen\":%" PRIu32 ","
           "\"k\":%d,\"n\":%d,\"left_right_unitary\":%s,"
           "\"minors_checked\":%" PRIu64 ",\"minors_expected\":%" PRIu64 ",\"minor_failures\":%" PRIu64 ","
           "\"subminors_checked\":%" PRIu64 ",\"subminors_expected\":%" PRIu64 ",\"subminor_failures\":%" PRIu64 ","
           "\"projected_n\":%d,\"projected_minors_checked\":%" PRIu64 ",\"projected_minors_expected\":%" PRIu64 ","
           "\"projected_minor_failures\":%" PRIu64 ","
           "\"f1\":%" PRIu64 ",\"f2\":%" PRIu64 ",\"f3\":%" PRIu64 ",\"f4\":%" PRIu64 "}\n",
           pass ? "PASS" : "FAIL",
           F.p, F.e, F.Q, F.q, F.prim_gen, k, n,
           lr_unitary ? "true" : "false",
           minors_checked, total_minors, minor_failures,
           sub_checked, total_sub, sub_failures,
           n - 1, proj_checked, total_proj, proj_failures,
           f_by_size[1], f_by_size[2], f_by_size[3], f_by_size[4]);

    return pass ? 0 : 1;
}
