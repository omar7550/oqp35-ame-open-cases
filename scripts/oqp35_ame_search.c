/*
 * oqp35_ame_search.c — High-speed C11 algebraic search engine for Hermitian
 * self-dual MDS codes [2k, k, k+1]_{q^2} -> AME(2k, q) & AME(2k-1, q).
 *
 * Parameterizes exact unitary matrices A (A * A^dagger == -I_k) with ZERO
 * orthogonality rejection via the universal finite-field Cayley transform:
 *     A = tau * (S + theta * I_k) * (S + conj(theta) * I_k)^{-1},
 * where S = S^dagger (Hermitian), theta in F_{q^2} \ F_q, N(tau) = -1,
 * preserving ANY *-subalgebra (circulant, constacyclic, bordered circulant,
 * abelian group-circulant, dihedral group-circulant, 2x2 block-circulant,
 * and DFT-diagonalized families), with hierarchical Jacobi-symmetry minor
 * screening (orders s = 1, 2, ..., floor(k/2)) followed by full verification.
 *
 * Compile with:
 *   gcc -std=c11 -O3 -Wall -Wextra -Werror -DNDEBUG -pthread \
 *       scripts/oqp35_ame_search.c -o <bin>
 */

#define _POSIX_C_SOURCE 200809L

#include <errno.h>
#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAX_DEG 12
#define MAX_K 16
#define MAX_Q2 512
#define MAX_THREADS 3

typedef struct {
    int p;
    int e;
    int deg;
    int q;
    int q2;
    int poly[MAX_DEG + 1];
    int gen;
    uint16_t add_tbl[MAX_Q2][MAX_Q2];
    uint16_t sub_tbl[MAX_Q2][MAX_Q2];
    uint16_t mul_tbl[MAX_Q2][MAX_Q2];
    uint16_t inv_tbl[MAX_Q2];
    uint16_t frob_tbl[MAX_Q2];
    uint16_t neg_tbl[MAX_Q2];
    uint16_t fq_elts[64];
    uint16_t norm_neg1[64]; /* elements tau with tau^(q+1) == -1 */
    int norm_neg1_cnt;
    uint16_t norm_pos1[64]; /* elements u with u^(q+1) == 1 */
    int norm_pos1_cnt;
    uint16_t theta;         /* element in F_{q^2} \ F_q */
    uint16_t theta_bar;
} FastField;

static int raw_poly_add(int p, int deg, int a, int b) {
    int out = 0, m = 1;
    for (int i = 0; i < deg; i++) {
        int s = (a % p) + (b % p);
        if (s >= p) s -= p;
        out += s * m;
        a /= p; b /= p; m *= p;
    }
    return out;
}

static int raw_poly_sub(int p, int deg, int a, int b) {
    int out = 0, m = 1;
    for (int i = 0; i < deg; i++) {
        int s = (a % p) - (b % p);
        if (s < 0) s += p;
        out += s * m;
        a /= p; b /= p; m *= p;
    }
    return out;
}

static int raw_poly_mul(int p, int deg, const int *poly, int a, int b) {
    if (a == 0 || b == 0) return 0;
    int ca[MAX_DEG], cb[MAX_DEG], prod[2 * MAX_DEG];
    for (int i = 0; i < deg; i++) { ca[i] = a % p; a /= p; }
    for (int i = 0; i < deg; i++) { cb[i] = b % p; b /= p; }
    for (int i = 0; i < 2 * deg; i++) prod[i] = 0;
    for (int i = 0; i < deg; i++) {
        if (!ca[i]) continue;
        for (int j = 0; j < deg; j++) prod[i + j] = (prod[i + j] + ca[i] * cb[j]) % p;
    }
    for (int i = 2 * deg - 2; i >= deg; i--) {
        int lead = prod[i];
        if (!lead) continue;
        for (int j = 0; j <= deg; j++) {
            int v = prod[i - deg + j] - (lead * poly[j]) % p;
            if (v < 0) v += p;
            prod[i - deg + j] = v;
        }
    }
    int out = 0;
    for (int i = deg - 1; i >= 0; i--) out = out * p + prod[i];
    return out;
}

static bool init_fast_field(FastField *F, int p, int e, const int *poly) {
    memset(F, 0, sizeof(*F));
    F->p = p; F->e = e; F->deg = 2 * e;
    int q = 1;
    for (int i = 0; i < e; i++) q *= p;
    int q2 = q * q;
    if (q2 > MAX_Q2) return false;
    F->q = q; F->q2 = q2;
    for (int i = 0; i <= F->deg; i++) F->poly[i] = poly[i];

    int exp_t[2 * MAX_Q2], log_t[MAX_Q2], seen[MAX_Q2];
    int ord = q2 - 1;
    int found = -1;
    for (int cand = 2; cand < q2; cand++) {
        memset(seen, 0, (size_t)q2 * sizeof(int));
        int cur = 1;
        bool ok = true;
        for (int s = 0; s < ord; s++) {
            if (cur == 0 || seen[cur]) { ok = false; break; }
            seen[cur] = 1;
            exp_t[s] = cur;
            cur = raw_poly_mul(p, F->deg, F->poly, cur, cand);
        }
        if (ok && cur == 1) { found = cand; break; }
    }
    if (found < 0) return false;
    F->gen = found;
    for (int i = 0; i < q2; i++) log_t[i] = -1;
    for (int i = 0; i < ord; i++) {
        log_t[exp_t[i]] = i;
        exp_t[i + ord] = exp_t[i];
    }

    for (int a = 0; a < q2; a++) {
        F->neg_tbl[a] = (uint16_t)raw_poly_sub(p, F->deg, 0, a);
        F->frob_tbl[a] = (a == 0) ? 0 : (uint16_t)exp_t[(log_t[a] * q) % ord];
        F->inv_tbl[a] = (a == 0) ? 0 : (uint16_t)exp_t[(ord - log_t[a]) % ord];
        for (int b = 0; b < q2; b++) {
            F->add_tbl[a][b] = (uint16_t)raw_poly_add(p, F->deg, a, b);
            F->sub_tbl[a][b] = (uint16_t)raw_poly_sub(p, F->deg, a, b);
            F->mul_tbl[a][b] = (a == 0 || b == 0) ? 0 : (uint16_t)exp_t[log_t[a] + log_t[b]];
        }
    }

    int fq_cnt = 0;
    uint16_t neg1 = F->neg_tbl[1];
    for (int a = 0; a < q2; a++) {
        if (F->frob_tbl[a] == a) F->fq_elts[fq_cnt++] = (uint16_t)a;
        uint16_t nm = F->mul_tbl[a][F->frob_tbl[a]];
        if (nm == neg1) F->norm_neg1[F->norm_neg1_cnt++] = (uint16_t)a;
        if (nm == 1) F->norm_pos1[F->norm_pos1_cnt++] = (uint16_t)a;
    }
    if (fq_cnt != q || F->norm_neg1_cnt != q + 1 || F->norm_pos1_cnt != q + 1) return false;
    F->theta = (uint16_t)F->gen;
    F->theta_bar = F->frob_tbl[F->theta];
    return F->theta != F->theta_bar;
}

/* xorshift64* PRNG */
static inline uint64_t rng_next(uint64_t *st) {
    uint64_t x = *st;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *st = x;
    return x * UINT64_C(0x2545F4914F6CDD1D);
}

static inline uint16_t rng_field(const FastField *F, uint64_t *st) {
    return (uint16_t)(rng_next(st) % (uint64_t)F->q2);
}

static inline uint16_t rng_fq(const FastField *F, uint64_t *st) {
    return F->fq_elts[rng_next(st) % (uint64_t)F->q];
}

/* Invert k x k matrix M over FastField; returns false if singular */
static bool invert_mat(const FastField *F, int k, const uint16_t M[MAX_K][MAX_K],
                       uint16_t Inv[MAX_K][MAX_K]) {
    uint16_t aug[MAX_K][2 * MAX_K];
    for (int r = 0; r < k; r++) {
        for (int c = 0; c < k; c++) {
            aug[r][c] = M[r][c];
            aug[r][k + c] = (r == c) ? 1 : 0;
        }
    }
    for (int col = 0; col < k; col++) {
        int piv = -1;
        for (int r = col; r < k; r++) {
            if (aug[r][col] != 0) { piv = r; break; }
        }
        if (piv < 0) return false;
        if (piv != col) {
            for (int c = col; c < 2 * k; c++) {
                uint16_t t = aug[col][c]; aug[col][c] = aug[piv][c]; aug[piv][c] = t;
            }
        }
        uint16_t iv = F->inv_tbl[aug[col][col]];
        for (int c = col; c < 2 * k; c++) aug[col][c] = F->mul_tbl[aug[col][c]][iv];
        for (int r = 0; r < k; r++) {
            if (r == col) continue;
            uint16_t f = aug[r][col];
            if (!f) continue;
            aug[r][col] = 0;
            for (int c = col + 1; c < 2 * k; c++) {
                aug[r][c] = F->sub_tbl[aug[r][c]][F->mul_tbl[f][aug[col][c]]];
            }
        }
    }
    for (int r = 0; r < k; r++) {
        for (int c = 0; c < k; c++) Inv[r][c] = aug[r][k + c];
    }
    return true;
}

/* Cayley transform: A = tau * (S + theta*I) * (S + theta_bar*I)^{-1} */
static bool cayley_unitary(const FastField *F, int k, uint16_t tau,
                           uint16_t theta, uint16_t theta_bar,
                           const uint16_t S[MAX_K][MAX_K],
                           uint16_t A[MAX_K][MAX_K]) {
    uint16_t num[MAX_K][MAX_K], den[MAX_K][MAX_K], dinv[MAX_K][MAX_K];
    for (int r = 0; r < k; r++) {
        for (int c = 0; c < k; c++) {
            num[r][c] = (r == c) ? F->add_tbl[S[r][c]][theta] : S[r][c];
            den[r][c] = (r == c) ? F->add_tbl[S[r][c]][theta_bar] : S[r][c];
        }
    }
    if (!invert_mat(F, k, den, dinv)) return false;
    for (int r = 0; r < k; r++) {
        for (int c = 0; c < k; c++) {
            uint16_t acc = 0;
            for (int m = 0; m < k; m++) {
                acc = F->add_tbl[acc][F->mul_tbl[num[r][m]][dinv[m][c]]];
            }
            A[r][c] = F->mul_tbl[tau][acc];
        }
    }
    return true;
}

/* Fast minor check (orders 1..half_k via Jacobi symmetry for unitary A) */
static bool next_comb(int *c, int s, int k) {
    for (int i = s - 1; i >= 0; i--) {
        if (c[i] < k - s + i) {
            c[i]++;
            for (int j = i + 1; j < s; j++) c[j] = c[j - 1] + 1;
            return true;
        }
    }
    return false;
}

static inline bool sub_nonsingular_fast(const FastField *F, int s, uint16_t M[MAX_K][MAX_K]) {
    if (s == 1) return M[0][0] != 0;
    if (s == 2) {
        return F->mul_tbl[M[0][0]][M[1][1]] != F->mul_tbl[M[0][1]][M[1][0]];
    }
    if (s == 3) {
        uint16_t m0 = F->sub_tbl[F->mul_tbl[M[1][1]][M[2][2]]][F->mul_tbl[M[1][2]][M[2][1]]];
        uint16_t m1 = F->sub_tbl[F->mul_tbl[M[1][0]][M[2][2]]][F->mul_tbl[M[1][2]][M[2][0]]];
        uint16_t m2 = F->sub_tbl[F->mul_tbl[M[1][0]][M[2][1]]][F->mul_tbl[M[1][1]][M[2][0]]];
        uint16_t d = F->add_tbl[F->sub_tbl[F->mul_tbl[M[0][0]][m0]][F->mul_tbl[M[0][1]][m1]]][F->mul_tbl[M[0][2]][m2]];
        return d != 0;
    }
    for (int col = 0; col < s; col++) {
        int piv = -1;
        for (int r = col; r < s; r++) {
            if (M[r][col] != 0) { piv = r; break; }
        }
        if (piv < 0) return false;
        if (piv != col) {
            for (int c = col; c < s; c++) {
                uint16_t t = M[col][c]; M[col][c] = M[piv][c]; M[piv][c] = t;
            }
        }
        uint16_t iv = F->inv_tbl[M[col][col]];
        for (int r = col + 1; r < s; r++) {
            uint16_t f = M[r][col];
            if (!f) continue;
            uint16_t mult = F->mul_tbl[f][iv];
            for (int c = col + 1; c < s; c++) {
                M[r][c] = F->sub_tbl[M[r][c]][F->mul_tbl[mult][M[col][c]]];
            }
        }
    }
    return true;
}

/* Check all minors up to order half = k/2 (sufficient by Jacobi since A*A^dagger = -I).
 * If is_circ_sym is true, only row subsets containing 0 need to be checked! */
static bool is_superregular_unitary(const FastField *F, int k,
                                    const uint16_t A[MAX_K][MAX_K],
                                    bool is_circ_sym) {
    /* s = 1 */
    if (is_circ_sym) {
        for (int c = 0; c < k; c++) if (A[0][c] == 0) return false;
    } else {
        for (int r = 0; r < k; r++)
            for (int c = 0; c < k; c++)
                if (A[r][c] == 0) return false;
    }
    /* s = 2 fast loop */
    int r0_lim = is_circ_sym ? 1 : (k - 1);
    for (int r0 = 0; r0 < r0_lim; r0++) {
        for (int r1 = r0 + 1; r1 < k; r1++) {
            for (int c0 = 0; c0 < k - 1; c0++) {
                uint16_t a00 = A[r0][c0], a10 = A[r1][c0];
                for (int c1 = c0 + 1; c1 < k; c1++) {
                    if (F->mul_tbl[a00][A[r1][c1]] == F->mul_tbl[A[r0][c1]][a10]) return false;
                }
            }
        }
    }
    /* s = 3 .. k/2 */
    int half = k / 2;
    int R[MAX_K], C[MAX_K];
    uint16_t sub[MAX_K][MAX_K];
    for (int s = 3; s <= half; s++) {
        for (int i = 0; i < s; i++) R[i] = i;
        for (;;) {
            if (is_circ_sym && R[0] != 0) break;
            for (int i = 0; i < s; i++) C[i] = i;
            for (;;) {
                for (int i = 0; i < s; i++)
                    for (int j = 0; j < s; j++)
                        sub[i][j] = A[R[i]][C[j]];
                if (!sub_nonsingular_fast(F, s, sub)) return false;
                if (!next_comb(C, s, k)) break;
            }
            if (!next_comb(R, s, k)) break;
        }
    }
    return true;
}

/* Verify A * A^dagger == -I_k directly before reporting hit */
static bool verify_hermitian_unitary(const FastField *F, int k, const uint16_t A[MAX_K][MAX_K]) {
    uint16_t neg1 = F->neg_tbl[1];
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < k; j++) {
            uint16_t acc = 0;
            for (int m = 0; m < k; m++) {
                acc = F->add_tbl[acc][F->mul_tbl[A[i][m]][F->frob_tbl[A[j][m]]]];
            }
            uint16_t exp = (i == j) ? neg1 : 0;
            if (acc != exp) return false;
        }
    }
    return true;
}

/* ---------- Symmetry generators for Hermitian matrix S = S^dagger ---------- */

typedef enum {
    ANSATZ_CIRC = 0,       /* C_k circulant */
    ANSATZ_CONSTACYC = 1,  /* lambda-constacyclic C_k^(lambda), N(lambda)=1 */
    ANSATZ_BORDERED = 2,   /* 1 + C_{k-1} bordered circulant */
    ANSATZ_C3X3 = 3,       /* C_3 x C_3 (k=9) or 1 + (C_3 x C_3) (k=10) */
    ANSATZ_C4X2 = 4,       /* C_4 x C_2 (k=8) */
    ANSATZ_D_GROUP = 5,    /* Dihedral group D_{k/2} (even k) */
    ANSATZ_BLOCK2 = 6,     /* 2x2 block-circulant (even k) */
    ANSATZ_BORDER_C2 = 7,  /* 1 + (C_m x C_2) or 1 + D_{(k-1)/2} */
    ANSATZ_C6X2 = 8,       /* C_6 x C_2 (k=12) */
    ANSATZ_GENERAL = 9,    /* general Hermitian S */
} AnsatzKind;

static void gen_hermitian_circ(const FastField *F, int k, uint64_t *st, uint16_t S[MAX_K][MAX_K]) {
    uint16_t row[MAX_K];
    row[0] = rng_fq(F, st);
    for (int r = 1; r <= (k - 1) / 2; r++) {
        uint16_t v = rng_field(F, st);
        row[r] = v;
        row[k - r] = F->frob_tbl[v];
    }
    if ((k & 1) == 0) row[k / 2] = rng_fq(F, st);
    for (int i = 0; i < k; i++)
        for (int j = 0; j < k; j++)
            S[i][j] = row[(j - i + k) % k];
}

static void gen_hermitian_constacyc(const FastField *F, int k, uint64_t *st, uint16_t S[MAX_K][MAX_K]) {
    uint16_t lam = F->norm_pos1[rng_next(st) % (uint64_t)F->norm_pos1_cnt];
    uint16_t lam_inv = F->frob_tbl[lam]; /* since N(lam) = 1 */
    uint16_t row[MAX_K];
    row[0] = rng_fq(F, st);
    /* S_{i,j} = row[j-i] if j>=i else lam*row[k+j-i].
     * S^dagger = S requires row[k-r] == lam_inv * conj(row[r]) for 1 <= r <= k-1. */
    for (int r = 1; r <= (k - 1) / 2; r++) {
        uint16_t v = rng_field(F, st);
        row[r] = v;
        row[k - r] = F->mul_tbl[lam_inv][F->frob_tbl[v]];
    }
    if ((k & 1) == 0) {
        /* Need row[k/2] == lam_inv * conj(row[k/2]) <=> lam * row[k/2] == conj(row[k/2]).
         * Pick any mu with mu^(q-1) = lam: use a random z, set v = z + lam_inv * conj(z)! */
        uint16_t z = rng_field(F, st);
        row[k / 2] = F->add_tbl[z][F->mul_tbl[lam_inv][F->frob_tbl[z]]];
    }
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < k; j++) {
            if (j >= i) S[i][j] = row[j - i];
            else S[i][j] = F->mul_tbl[lam][row[k + j - i]];
        }
    }
}

static void gen_hermitian_bordered(const FastField *F, int k, uint64_t *st, uint16_t S[MAX_K][MAX_K]) {
    int m = k - 1;
    uint16_t a0 = rng_fq(F, st);
    uint16_t b0 = rng_field(F, st);
    uint16_t c0 = F->frob_tbl[b0];
    uint16_t core[MAX_K][MAX_K];
    gen_hermitian_circ(F, m, st, core);
    S[0][0] = a0;
    for (int j = 0; j < m; j++) {
        S[0][1 + j] = b0;
        S[1 + j][0] = c0;
    }
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            S[1 + i][1 + j] = core[i][j];
}

static void gen_hermitian_abelian_2d(const FastField *F, int d1, int d2, uint64_t *st,
                                     uint16_t S[MAX_K][MAX_K]) {
    int n = d1 * d2;
    uint16_t ker[16][16];
    bool set[16][16];
    memset(set, 0, sizeof(set));
    for (int u = 0; u < d1; u++) {
        for (int v = 0; v < d2; v++) {
            if (set[u][v]) continue;
            int nu = (d1 - u) % d1;
            int nv = (d2 - v) % d2;
            if (u == nu && v == nv) {
                ker[u][v] = rng_fq(F, st);
                set[u][v] = true;
            } else {
                uint16_t val = rng_field(F, st);
                ker[u][v] = val;
                ker[nu][nv] = F->frob_tbl[val];
                set[u][v] = true;
                set[nu][nv] = true;
            }
        }
    }
    for (int x = 0; x < n; x++) {
        int xu = x % d1, xv = x / d1;
        for (int y = 0; y < n; y++) {
            int yu = y % d1, yv = y / d1;
            S[x][y] = ker[(yu - xu + d1) % d1][(yv - xv + d2) % d2];
        }
    }
}

static void gen_hermitian_dihedral(const FastField *F, int m, uint64_t *st, uint16_t S[MAX_K][MAX_K]) {
    /* D_m = {(r, s) : 0<=r<m, s in {0,1}}, (r1,0)*(r2,s2) = (r1+r2, s2),
     * (r1,1)*(r2,s2) = (r1-r2, 1^s2). Inverse of (r,0) is (-r,0); inverse of (r,1) is (r,1).
     * Group-circulant S_{x,y} = a(x^{-1} y) is Hermitian iff a(g^{-1}) = conj(a(g)). */
    uint16_t a0[MAX_K], a1[MAX_K];
    a0[0] = rng_fq(F, st);
    for (int r = 1; r <= (m - 1) / 2; r++) {
        uint16_t v = rng_field(F, st);
        a0[r] = v;
        a0[m - r] = F->frob_tbl[v];
    }
    if ((m & 1) == 0) a0[m / 2] = rng_fq(F, st);
    for (int r = 0; r < m; r++) a1[r] = rng_fq(F, st); /* self-inverse elements! */

    int n = 2 * m;
    for (int x = 0; x < n; x++) {
        int rx = x % m, sx = x / m;
        /* x^{-1} = (-rx, 0) if sx==0 else (rx, 1) */
        for (int y = 0; y < n; y++) {
            int ry = y % m, sy = y / m;
            int dr, ds;
            if (sx == 0) {
                dr = (ry - rx + m) % m;
                ds = sy;
            } else {
                dr = (rx - ry + m) % m;
                ds = 1 ^ sy;
            }
            S[x][y] = (ds == 0) ? a0[dr] : a1[dr];
        }
    }
}

static void gen_hermitian_block2(const FastField *F, int k, uint64_t *st, uint16_t S[MAX_K][MAX_K]) {
    int m = k / 2;
    uint16_t B00[MAX_K][MAX_K], B11[MAX_K][MAX_K];
    gen_hermitian_circ(F, m, st, B00);
    gen_hermitian_circ(F, m, st, B11);
    uint16_t row01[MAX_K];
    for (int r = 0; r < m; r++) row01[r] = rng_field(F, st);
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) {
            S[i][j] = B00[i][j];
            S[m + i][m + j] = B11[i][j];
            uint16_t v = row01[(j - i + m) % m];
            S[i][m + j] = v;
            S[m + j][i] = F->frob_tbl[v];
        }
    }
}

static void gen_hermitian_general(const FastField *F, int k, uint64_t *st, uint16_t S[MAX_K][MAX_K]) {
    for (int i = 0; i < k; i++) {
        S[i][i] = rng_fq(F, st);
        for (int j = i + 1; j < k; j++) {
            uint16_t v = rng_field(F, st);
            S[i][j] = v;
            S[j][i] = F->frob_tbl[v];
        }
    }
}

typedef struct {
    const FastField *F;
    int k;
    AnsatzKind ansatz;
    uint64_t max_trials;
    uint64_t seed;
    int tid;
    atomic_int *found_flag;
    uint64_t trials_done;
    uint16_t hit_A[MAX_K][MAX_K];
    bool local_found;
} SearchArg;

static void *search_worker(void *arg_v) {
    SearchArg *arg = (SearchArg *)arg_v;
    const FastField *F = arg->F;
    int k = arg->k;
    uint64_t st = arg->seed;
    if (st == 0) st = UINT64_C(0x9E3779B97F4A7C15);

    uint16_t S[MAX_K][MAX_K], A[MAX_K][MAX_K];
    bool is_circ = (arg->ansatz == ANSATZ_CIRC || (arg->ansatz == ANSATZ_C3X3 && k == 9)
                    || arg->ansatz == ANSATZ_C4X2 || arg->ansatz == ANSATZ_D_GROUP
                    || arg->ansatz == ANSATZ_C6X2);

    for (uint64_t t = 0; t < arg->max_trials; t++) {
        if ((t & 255ULL) == 0 && atomic_load_explicit(arg->found_flag, memory_order_relaxed)) {
            break;
        }
        arg->trials_done++;

        switch (arg->ansatz) {
            case ANSATZ_CIRC:
                gen_hermitian_circ(F, k, &st, S);
                break;
            case ANSATZ_CONSTACYC:
                gen_hermitian_constacyc(F, k, &st, S);
                break;
            case ANSATZ_BORDERED:
                gen_hermitian_bordered(F, k, &st, S);
                break;
            case ANSATZ_C3X3:
                if (k == 9) {
                    gen_hermitian_abelian_2d(F, 3, 3, &st, S);
                } else {
                    /* 1 + (C_3 x C_3) for k = 10 */
                    uint16_t core[MAX_K][MAX_K];
                    gen_hermitian_abelian_2d(F, 3, 3, &st, core);
                    uint16_t a0 = rng_fq(F, &st);
                    uint16_t b0 = rng_field(F, &st);
                    uint16_t c0 = F->frob_tbl[b0];
                    S[0][0] = a0;
                    for (int j = 0; j < 9; j++) { S[0][1 + j] = b0; S[1 + j][0] = c0; }
                    for (int i = 0; i < 9; i++)
                        for (int j = 0; j < 9; j++)
                            S[1 + i][1 + j] = core[i][j];
                }
                break;
            case ANSATZ_C4X2:
                gen_hermitian_abelian_2d(F, 4, 2, &st, S);
                break;
            case ANSATZ_D_GROUP:
                gen_hermitian_dihedral(F, k / 2, &st, S);
                break;
            case ANSATZ_BLOCK2:
                gen_hermitian_block2(F, k, &st, S);
                break;
            case ANSATZ_BORDER_C2: {
                /* 1 + (C_4 x C_2) for k=9, or 1 + D_{(k-1)/2} for odd k */
                int m = k - 1;
                uint16_t core[MAX_K][MAX_K];
                gen_hermitian_dihedral(F, m / 2, &st, core);
                uint16_t a0 = rng_fq(F, &st);
                uint16_t b0 = rng_field(F, &st);
                uint16_t c0 = F->frob_tbl[b0];
                S[0][0] = a0;
                for (int j = 0; j < m; j++) { S[0][1 + j] = b0; S[1 + j][0] = c0; }
                for (int i = 0; i < m; i++)
                    for (int j = 0; j < m; j++)
                        S[1 + i][1 + j] = core[i][j];
                break;
            }
            case ANSATZ_C6X2:
                gen_hermitian_abelian_2d(F, 6, 2, &st, S);
                break;
            case ANSATZ_GENERAL:
            default:
                gen_hermitian_general(F, k, &st, S);
                break;
        }

        uint16_t tau = F->norm_neg1[rng_next(&st) % (uint64_t)F->norm_neg1_cnt];
        if (!cayley_unitary(F, k, tau, F->theta, F->theta_bar, S, A)) continue;
        if (!is_superregular_unitary(F, k, A, is_circ)) continue;

        /* Double-check full unitary + non-symmetry superregularity! */
        if (!verify_hermitian_unitary(F, k, A)) continue;
        if (!is_superregular_unitary(F, k, A, false)) continue;

        if (atomic_exchange_explicit(arg->found_flag, 1, memory_order_acq_rel) == 0) {
            memcpy(arg->hit_A, A, sizeof(A));
            arg->local_found = true;
        }
        break;
    }
    return NULL;
}

static bool parse_ansatz(const char *s, AnsatzKind *out) {
    if (strcmp(s, "circ") == 0) { *out = ANSATZ_CIRC; return true; }
    if (strcmp(s, "constacyc") == 0) { *out = ANSATZ_CONSTACYC; return true; }
    if (strcmp(s, "bordered") == 0) { *out = ANSATZ_BORDERED; return true; }
    if (strcmp(s, "c3x3") == 0) { *out = ANSATZ_C3X3; return true; }
    if (strcmp(s, "c4x2") == 0) { *out = ANSATZ_C4X2; return true; }
    if (strcmp(s, "dihedral") == 0) { *out = ANSATZ_D_GROUP; return true; }
    if (strcmp(s, "block2") == 0) { *out = ANSATZ_BLOCK2; return true; }
    if (strcmp(s, "border_d") == 0) { *out = ANSATZ_BORDER_C2; return true; }
    if (strcmp(s, "c6x2") == 0) { *out = ANSATZ_C6X2; return true; }
    if (strcmp(s, "general") == 0) { *out = ANSATZ_GENERAL; return true; }
    return false;
}

int main(int argc, char **argv) {
    int p = 0, e = 0, k = 0, nthreads = 1;
    int poly[MAX_DEG + 1];
    int poly_len = 0;
    AnsatzKind ansatz = ANSATZ_CIRC;
    uint64_t trials = 100000;
    uint64_t seed = 42;
    const char *out_spec = NULL;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--p") == 0 && i + 1 < argc) p = atoi(argv[++i]);
        else if (strcmp(argv[i], "--e") == 0 && i + 1 < argc) e = atoi(argv[++i]);
        else if (strcmp(argv[i], "--k") == 0 && i + 1 < argc) k = atoi(argv[++i]);
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--trials") == 0 && i + 1 < argc) trials = strtoull(argv[++i], NULL, 10);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = strtoull(argv[++i], NULL, 10);
        else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) out_spec = argv[++i];
        else if (strcmp(argv[i], "--ansatz") == 0 && i + 1 < argc) {
            if (!parse_ansatz(argv[++i], &ansatz)) {
                fprintf(stderr, "ERROR: unknown ansatz\n");
                return 2;
            }
        } else if (strcmp(argv[i], "--poly") == 0 && i + 1 < argc) {
            const char *s = argv[++i];
            poly_len = 0;
            while (*s && poly_len <= MAX_DEG) {
                char *end = NULL;
                long v = strtol(s, &end, 10);
                if (end == s) break;
                poly[poly_len++] = (int)v;
                s = end;
                if (*s == ',') s++;
            }
        } else {
            fprintf(stderr, "ERROR: unrecognized arg %s\n", argv[i]);
            return 2;
        }
    }

    if (p < 2 || e < 1 || poly_len != 2 * e + 1 || k < 2 || k > MAX_K || nthreads < 1 || nthreads > MAX_THREADS) {
        fprintf(stderr, "ERROR: invalid parameters\n");
        return 2;
    }

    FastField F;
    if (!init_fast_field(&F, p, e, poly)) {
        fprintf(stderr, "ERROR: init_fast_field failed\n");
        return 1;
    }

    atomic_int found_flag = 0;
    SearchArg args[MAX_THREADS];
    pthread_t tids[MAX_THREADS];
    uint64_t per_t = (trials + (uint64_t)nthreads - 1ULL) / (uint64_t)nthreads;
    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);

    for (int t = 0; t < nthreads; t++) {
        memset(&args[t], 0, sizeof(args[t]));
        args[t].F = &F;
        args[t].k = k;
        args[t].ansatz = ansatz;
        args[t].max_trials = per_t;
        args[t].seed = seed * UINT64_C(0x9E3779B97F4A7C15) + (uint64_t)(t + 1) * UINT64_C(0xBF58476D1CE4E5B9);
        args[t].tid = t;
        args[t].found_flag = &found_flag;
    }

    if (nthreads == 1) {
        search_worker(&args[0]);
    } else {
        int spawned = 0;
        for (int t = 0; t < nthreads; t++) {
            int rc = pthread_create(&tids[t], NULL, search_worker, &args[t]);
            if (rc != 0) {
                fprintf(stderr, "ERROR: pthread_create failed (rc=%d)\n", rc);
                atomic_store(&found_flag, 1);
                for (int j = 0; j < spawned; j++) (void)pthread_join(tids[j], NULL);
                return 1;
            }
            spawned++;
        }
        for (int t = 0; t < spawned; t++) (void)pthread_join(tids[t], NULL);
    }

    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double dt = (double)(ts1.tv_sec - ts0.tv_sec) + 1e-9 * (double)(ts1.tv_nsec - ts0.tv_nsec);
    uint64_t total_done = 0;
    int hit_tid = -1;
    for (int t = 0; t < nthreads; t++) {
        total_done += args[t].trials_done;
        if (args[t].local_found) hit_tid = t;
    }

    if (hit_tid >= 0) {
        printf("FOUND q=%d k=%d n=%d trials=%" PRIu64 " elapsed=%.3fs\n",
               F.q, k, 2 * k, total_done, dt);
        if (out_spec) {
            FILE *fp = fopen(out_spec, "w");
            if (!fp) {
                fprintf(stderr, "ERROR: cannot write %s\n", out_spec);
                return 1;
            }
            fprintf(fp, "p %d\ne %d\npoly", p, e);
            for (int i = 0; i <= 2 * e; i++) fprintf(fp, " %d", poly[i]);
            fprintf(fp, "\nk %d\nA\n", k);
            for (int r = 0; r < k; r++) {
                for (int c = 0; c < k; c++) {
                    fprintf(fp, "%s%u", c ? " " : "", args[hit_tid].hit_A[r][c]);
                }
                fprintf(fp, "\n");
            }
            fclose(fp);
        }
        return 0;
    }

    printf("NOT_FOUND q=%d k=%d n=%d trials=%" PRIu64 " elapsed=%.3fs\n",
           F.q, k, 2 * k, total_done, dt);
    return 1;
}
