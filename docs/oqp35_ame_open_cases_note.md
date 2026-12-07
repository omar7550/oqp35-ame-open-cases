# IQOQI Open Quantum Problem #35: Explicit Dual-Engine Certified Resolutions of Open AME(n, d) Cases

## 1. Executive Summary

We construct and dual-engine exact-certify new Absolutely Maximally Entangled (`AME(n, d)`) pure states advancing open cases of IQOQI Open Quantum Problem #35 (`https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states/`), pinned against the live Huber-Wyderka table (updated `17.11.2026`, `526` entries), `11` arXiv preprints through December 2026 (including `arXiv:2608.01011`, `arXiv:2608.05781`, `arXiv:2609.11796`, `arXiv:2611.17216`, and `arXiv:2612.00509`), classical Hermitian self-dual GRS bounds ($n \le q$), and the concurrent GitHub certificate repository `mizopl/clss-quantum-ame-mds` (`32` files, covering selected cells up to $n \le 20$).

### Tier-1 Certified Results (Open Witness + Coupled Threshold Improvements)

| Target / Family | Priority Scope | Construction | Parameters | Exhaustive Dual-Engine Verification |
| --- | --- | --- | --- | --- |
| **AME(21, 16)** | Open across all pinned sources (Huber-Wyderka, 2609.11796v2 Panel A, 1502.05267, mizopl n<=20, 2612.00509) | `pure_stabilizer_Fq_graph_state` | `[[21, 0, 11]]_16` | 352,716 / 352,716 bipartitions (C1 + C2 + 84x168 binary symplectic) |
| **AME(21, 2q) for 257 <= q < 524,288 (and all q >= 257; concrete: AME(21, 514))** | New non-GF(4)-linear additive isotropic extension improving Cor. II.2 sufficient threshold 2,040x | `coupled_binary_isotropic_plus_qudit_MDS` | `r=13, K=256, w_min(S)=11 (d_sub=3) + [22, 11, 12]_{257^2}` | 8,191 / 8,191 Pauli words + 705,432 / 705,432 minors (C1 + C2) |
| **AME(19, 2q) for 131 <= q < 131,072 (and all q >= 131; concrete: AME(19, 262))** | Short corollary of 2611.17216v2 App. B.2 padded +1 coord improving Cor. II.2 threshold 1,000.5x | `coupled_binary_isotropic_plus_qudit_MDS` | `r=12, K=128, w_min(S)=10 (d_sub=1) + [20, 10, 11]_{131^2}` | 4,095 / 4,095 Pauli words + 184,756 / 184,756 minors (C1 + C2) |
| **AME(23, 2q) for 131 <= q < 2,097,152 (and all q >= 131; concrete: AME(23, 262))** | Short corollary of 7-coord shortened EQR_30=[30,15,12]_4 improving Cor. II.2 threshold 16,008.8x | `coupled_binary_isotropic_plus_qudit_MDS` | `r=16, K=128, w_min(S)=12 (d_sub=5) + [24, 12, 13]_{131^2}` | 65,535 / 65,535 Pauli words + 2,704,156 / 2,704,156 minors (C1 + C2) |

In addition, we include three pure $\mathbb{F}_q$-graph states (`AME(15, 8)`, `AME(17, 8)`, and `AME(19, 16)`) that are open in the live Huber-Wyderka table and published arXiv literature (`arXiv:2609.11796` Panel A, `arXiv:1502.05267`), while explicitly cross-referencing concurrent independent certificates for $n \le 20$ in `mizopl/clss-quantum-ame-mds`. Every positive witness is verified from scratch by pure Python and two algorithmically independent C11 + UBSan certifiers (`scripts/oqp35_ame_verify_c1.c` and `scripts/oqp35_ame_verify_c2.c`).

## 2. Step 0 Prior-Art Boundaries

- **Huber-Wyderka Table**: `https://www.tp.nt.uni-siegen.de/+fhuber/ame.html` (updated `17.11.2026`, `526` entries across $D \in \{2, \dots, 11\}$).
- **Classical GRS Hermitian Self-Dual MDS**: Proves `AME(n, q)` for every prime power $q$ and all $n \le q$ (excluded from claims).
- **Grassl-Rotteler (`arXiv:1502.05267`)**: Establishes `AME(n, 16)` up to $n = 18$; leaves $n \ge 19$ open for $q = 16$.
- **Hontarenko-Zyczkowski (`arXiv:2609.11796v2`, Nov 2026)**: Theorem 1 establishes stabilizer `AME(N, q)` for all odd prime powers $q \ge 3$ and $2 \le N \le 2q$ (including $q = 9, N \in \{15, 16, 17, 18\}$); Lemma S11 (Eq. S65) proves its characteristic-2 bordered 2-pole kernel fails for even $q = 2^r \ge 8$, leaving $d = 8$ ($N \ge 15$) and $d = 16$ ($N \ge 19$) open in `AME_table_extended.pdf` Panel A.
- **Pandya (`arXiv:2611.17216v2`, Nov 12, 2026)**: Proves explicit `AME(N, 2q)` for odd prime powers $q \ge q_N$ with $q_9 = 5, q_{11} = 5, q_{13} = 17, q_{15} = 9, q_{17} = 67$, and general Corollary II.2 sufficient threshold $q_N = \max(N, 2^{N-2})$ for $N \ge 19$ ($q_{19} = 131{,}072$, $q_{21} = 524{,}288$, $q_{23} = 2{,}097{,}152$). Note that Appendix B.2 gives a length-18 rank-12 weight-10 Hermitian self-orthogonal input whose 1-coordinate zero-padding yields our $N = 19$ input as a short corollary.
- **Pandya (`arXiv:2612.00509`, Dec 1, 2026)**: Follow-up generalized coupling constructions (including `AME(13, 26)` and large dimensions at $N = 13$); no positive listing of `AME(21, 16)`, `AME(19, 262)`, `AME(21, 514)`, or `AME(23, 262)`.
- **Concurrent GitHub Repository (`mizopl/clss-quantum-ame-mds`, pushed `2026-11-30T23:35:48Z`)**: Contains `32` certificate files covering selected cells up to $n \le 20$ (including `AME(15, 8)`, `AME(17, 8)`, `AME(19, 16)`, `AME(20, 16)`); leaves all $n \ge 21$ open.

## 3. Tier-1 Universally Open Witness 1: Pure Stabilizer `AME(21, 16)` (`[[21, 0, 11]]_16`)

A symmetric $n \times n$ adjacency matrix $\Gamma$ over $\mathbb{F}_q$ (with zero diagonal in characteristic 2) defines an $n$-party $\mathbb{F}_q$-graph stabilizer state $|\Gamma\rangle$ via the prime-field symplectic stabilizer generator matrix $H = [I_{en} \mid \Gamma_{\mathbb{F}_p}]$ (using the nondegenerate trace form $\mathrm{Tr}_{\mathbb{F}_q/\mathbb{F}_p}$). It is `AME(n, q)` (equivalently a pure `[[n, 0, floor(n/2)+1]]_q` quantum MDS code) if and only if every $\lfloor n/2 \rfloor \times \lceil n/2 \rceil$ off-diagonal cut submatrix $\Gamma_{A, B}$ ($|A| = \lfloor n/2 \rfloor$, $B = [n] \setminus A$) has full row rank $\lfloor n/2 \rfloor$ over $\mathbb{F}_q$.

**Characteristic-2 Palindromic Parity Observation**: For odd length $n = 2m + 1$ in characteristic 2, symmetric circulant graph states ($\Gamma_{i,j} = g_{(j-i) \bmod n}$, $g_0 = 0$, $g_{n-r} = g_r$) avoid the $\binom{m}{(m-1)/2}$ palindromic square-block rank penalties whenever $m$ is even ($n \equiv 1 \pmod 4$, e.g. $n = 17, 21$). Imposing the Galois-multiplier twist $g_{8r \bmod 21} = g_r^4$ over $\mathbb{F}_{16} = \mathbb{F}_2[x]/(x^4 + x + 1)$ exhibits a symmetry subgroup of order $84$.

- **Field**: $\mathbb{F}_{16} = \mathbb{F}_2[x]/(x^4 + x + 1)$ (Rabin irreducible: `True`; primitive generator $g = 2$).
- **Circulant half-kernel** $g[1..10]$: `[9, 0, 7, 2, 0, 1, 7, 14, 7, 3]` (with $g[0] = 0$, $g[21-r] = g[r]$, satisfying $g[8r \bmod 21] = g[r]^4$).
- **Engine 1 (`c1_direct_poly_topdown`)**: `352,716 / 352,716` bipartitions full rank 10 (`cut_failures = 0`).
- **Engine 2 (`c2_logexp_subminors_bottomup`)**: `352,716 / 352,716` bipartitions full rank 10 (`cut_failures = 0`), plus explicit `84 x 168` binary symplectic commutation check (`True`).
- **Canonical Matrix SHA-256**: `2c0065d4e4da3968b3e8a5fb68e93d057314ab25b72879aeefe6eaadc565ed62`.

## 4. Coupled Threshold Improvements `AME(N, 2q)` Below Corollary II.2 at $N = 19, 21, 23$

**Exact Coupling Theorem (Shi et al. / Pandya branch coupling)**: Let $N = 2m + 1$ be odd. Suppose:
1. $S \subset \mathbb{F}_2^{2N}$ is an isotropic (commuting) binary Pauli subgroup of dimension $r$ over $\mathbb{F}_2$ whose minimum nonzero Pauli weight satisfies $w_{\min}(S) \ge m + 1$, giving $K = 2^{N - r}$ orthonormal stabilizer code states $|\phi_0\rangle, \dots, |\phi_{K-1}\rangle$ whose average reduced state on every $m$-qubit subset $A$ is maximally mixed: $\mathrm{Tr}_{A^c}\left(\frac{1}{K}\sum_{a=0}^{K-1} |\phi_a\rangle\langle\phi_a|\right) = I_{2^m} / 2^m$. (Note: $w_{\min}(S)$ is the minimum Pauli weight of the stabilizing subgroup $S$, which governs the mixed-state average purity condition and is strictly distinguished from the quantum subspace distance $d_{\mathrm{sub}} = w_{\min}(S^\perp \setminus S)$.)
2. $q \ge K$ is an odd prime power admitting a Hermitian self-dual MDS code $[N+1, m+1, m+2]_{q^2}$ (which exists for every $q \ge N+1$ by closed-form Hermitian self-dual GRS codes, and for every odd prime power $q \ge m+1$ by `arXiv:2609.11796v2`). Projecting party $0$ onto $|a\rangle_0$ yields $q$ orthonormal states $|\psi_0\rangle, \dots, |\psi_{q-1}\rangle \in (\mathbb{C}^q)^{\otimes N}$ satisfying $\mathrm{Tr}_{A^c}(|\psi_a\rangle\langle\psi_b|) = \delta_{ab} I_{q^m} / q^m$ for every $|A| = m$.

Then $|\Psi\rangle = \frac{1}{\sqrt{K}} \sum_{a=0}^{K-1} |\phi_a\rangle_{(2)} \otimes |\psi_a\rangle_{(q)}$ is an exact `AME(N, 2q)` state. For each $N \in \{19, 21, 23\}$, the candidate new odd-prime-power window lies strictly below the Corollary II.2 sufficient bound of `arXiv:2611.17216v2` ($q_N = 2^{N-2}$); the $N = 21$ witness uses a new non-$\mathbb{F}_4$-linear 1-row $\mathbb{F}_2$ isotropic extension, whereas $N = 19$ (1-coordinate zero-padding of Pandya Appendix B.2) and $N = 23$ (7-coordinate shortening of `EQR_30`) are explicit short corollaries.

| $N$ | Cor. II.2 Bound (`arXiv:2611.17216v2`) | Candidate New Window | Factor | Binary Isotropic Code ($w_{\min}(S)$, $d_{\mathrm{sub}}$) | Concrete Certified Instance | Dual-Engine Checks (Words + Parent MDS Minors) |
| --- | --- | --- | --- | --- | --- | --- |
| 19 | $q \ge 131,072$ | **`131 <= q < 131072`** | **1,000.5x** | $r=12, K=128, w_{\min}(S)=10, d_{\mathrm{sub}}=1$ | **AME(19, 262)** | `4,095` words + `184,756` minors (`[20, 10, 11]_{131^2}`) |
| 21 | $q \ge 524,288$ | **`257 <= q < 524288`** | **2,040.0x** | $r=13, K=256, w_{\min}(S)=11, d_{\mathrm{sub}}=3$ | **AME(21, 514)** | `8,191` words + `705,432` minors (`[22, 11, 12]_{257^2}`) |
| 23 | $q \ge 2,097,152$ | **`131 <= q < 2097152`** | **16,008.8x** | $r=16, K=128, w_{\min}(S)=12, d_{\mathrm{sub}}=5$ | **AME(23, 262)** | `65,535` words + `2,704,156` minors (`[24, 12, 13]_{131^2}`) |

### 4.1. AME(19, 2q) for odd prime powers 131 <= q < 131,072 (and all q >= 131; concrete certified instance: AME(19, 262))

- **Binary isotropic code**: `iso_N19_r12_d10` — Zero-padded quasicyclic Hermitian self-orthogonal [18, 6, 10]_4 code (length 19; stabilizing subgroup min Pauli weight 10 > 9, quantum subspace distance 1).
- **Exact weight enumerator** (identical in C1 Gray-code and C2 direct-index): `{"0": 1, "10": 378, "12": 1188, "14": 1620, "16": 891, "18": 18}`.
- **Concrete qudit parent**: `[20, 10, 11]_{131^2}` over $\mathbb{F}_{131^2} = \mathbb{F}_{131}[w]/(w^2 + 129)$ (C1: `184,756` minors + `92,378` projected; C2: `184,755` subminors + `92,378` party-0 projected, `prim_gen=133`).
- **Digests**: `generators_sha256=7233bbf9ea9b6a5d0681c8335a8aea932f3263581880d31ae6d1b58b16df14b5`, `parent_matrix_sha256=47ea3a6a64ed18a7441f7552dad7da57091385306ed0bfbb664310b3348051d4`.

### 4.2. AME(21, 2q) for odd prime powers 257 <= q < 524,288 (and all q >= 257; concrete certified instance: AME(21, 514))

- **Binary isotropic code**: `iso_N21_r13_d11` — Non-GF(4)-linear 1-row F_2 isotropic extension of cyclic Hermitian self-orthogonal [21, 6, 12]_4 (defining cosets {0,1,2,3,4,5,8} mod 21; stabilizing subgroup min Pauli weight 11 > 10, quantum subspace distance 3).
- **Exact weight enumerator** (identical in C1 Gray-code and C2 direct-index): `{"0": 1, "11": 141, "12": 483, "13": 576, "14": 756, "15": 1494, "16": 1701, "17": 1404, "18": 1092, "19": 453, "20": 63, "21": 28}`.
- **Concrete qudit parent**: `[22, 11, 12]_{257^2}` over $\mathbb{F}_{257^2} = \mathbb{F}_{257}[w]/(w^2 + 254)$ (C1: `705,432` minors + `352,716` projected; C2: `705,431` subminors + `352,716` party-0 projected, `prim_gen=260`).
- **Digests**: `generators_sha256=602775ac38b5203250f1a3d6e3a359133b870c0ac300d25f7414592916e94af9`, `parent_matrix_sha256=0494f9a29677b9b71ee15e10800cbbecbba7c04267db9dc0ec01cc88ba8725d8`.

### 4.3. AME(23, 2q) for odd prime powers 131 <= q < 2,097,152 (and all q >= 131; concrete certified instance: AME(23, 262))

- **Binary isotropic code**: `iso_N23_r16_d12` — 7-coordinate GF(4)-shortening of the Hermitian self-dual extended quadratic residue code EQR_30 = [30, 15, 12]_4 (stabilizing subgroup min Pauli weight 12 > 11, quantum subspace distance 5).
- **Exact weight enumerator** (identical in C1 Gray-code and C2 direct-index): `{"0": 1, "12": 1860, "14": 6450, "16": 20331, "18": 23988, "20": 11568, "22": 1338}`.
- **Concrete qudit parent**: `[24, 12, 13]_{131^2}` over $\mathbb{F}_{131^2} = \mathbb{F}_{131}[w]/(w^2 + 129)$ (C1: `2,704,156` minors + `1,352,078` projected; C2: `2,704,155` subminors + `1,352,078` party-0 projected, `prim_gen=133`).
- **Digests**: `generators_sha256=61402e7a3614734dfaae0b142762519b346e2941169cc3c6f4797a3a07173b87`, `parent_matrix_sha256=ff129fb5e819eede1156736e99829d56c413a1ff71709c9cfeaa93c9881cdb3c`.

## 5. Tier-2 Huber-Wyderka / Published-arXiv Open Pure Graph States (Concurrent GitHub Overlap Noted)

The following three even-prime-power pure stabilizer states are open in the live Huber-Wyderka table (updated `17.11.2026`) and published arXiv literature (`arXiv:2609.11796` Panel A, `arXiv:1502.05267`), while concurrent certificates for $n \le 20$ exist in `mizopl/clss-quantum-ame-mds`. We include them as independently re-derived, dual-engine exact-certified witnesses without claiming priority over that repository:

| State | Code | Field | Half-Kernel $g[1..m]$ | Cuts Verified (C1 & C2) | Symplectic Dim (C2) | Matrix SHA-256 (prefix) |
| --- | --- | --- | --- | --- | --- | --- |
| AME(15, 8) | `[[15, 0, 8]]_8` | $\mathbb{F}_{8}$ | `[1, 1, 6, 7, 2, 0, 0]` | `6,435 / 6,435` | `45` | `81d643f7827ceca5` |
| AME(17, 8) | `[[17, 0, 9]]_8` | $\mathbb{F}_{8}$ | `[1, 2, 5, 1, 5, 2, 2, 2]` | `24,310 / 24,310` | `51` | `9948786ae8fa6999` |
| AME(19, 16) | `[[19, 0, 10]]_16` | $\mathbb{F}_{16}$ | `[1, 8, 7, 5, 5, 4, 4, 10, 5]` | `92,378 / 92,378` | `76` | `87d879ee80acf299` |

## 6. Published Baseline Parameter Reproductions (Baseline Gate)

The following four dual-engine certified Hermitian self-dual MDS codes reproduce the published baseline parameter sets via independently constructed explicit generator bases (distinct from the displayed matrices in the cited papers):

| Baseline ID | Reference | Code | C1 Minors | C2 Subminors | Projected Minors | Status |
| --- | --- | --- | --- | --- | --- | --- |
| `baseline_MDS_14_7_8_q7` | Parameter reproduction of arXiv:2609.11796v2 / Huber-Wyderka AME(14, 7) & AME(13, 7) (distinct displayed basis) | `[14, 7, 8]_49` | `3,432` | `3,431` | `1,716` | PASS |
| `baseline_MDS_14_7_8_q8` | Parameter reproduction of Huber-Wyderka max_yes for D = 8: AME(14, 8) & AME(13, 8) | `[14, 7, 8]_64` | `3,432` | `3,431` | `1,716` | PASS |
| `baseline_MDS_18_9_10_q9` | Parameter reproduction of arXiv:2609.11796v2: AME(18, 9) & AME(17, 9) (distinct displayed basis) | `[18, 9, 10]_81` | `48,620` | `48,619` | `24,310` | PASS |
| `baseline_MDS_18_9_10_q11` | Parameter reproduction of arXiv:2608.05781v2 (Bevins-Bidav): [18, 9, 10]_121 -> AME(18, 11) & AME(17, 11) (distinct displayed basis) | `[18, 9, 10]_121` | `48,620` | `48,619` | `24,310` | PASS |

## 7. Exact Rational Primal-Dual Shadow-LP Upper Bounds ($r_{\max}$)

Every entry below is an exact zero-float `fractions.Fraction` primal-dual Rains quaternary Krawtchouk Shadow-LP certificate re-verified inside `oqp35_ame_certify.py --replay` (primal feasibility, dual feasibility, and exact strong duality $1 + \sum A_i = 1 + y^\top b$), bounding the maximum binary isotropic subgroup dimension $r$ with $w_{\min}(S) \ge \lfloor N/2 \rfloor + 1$:

| $N$ | $m = \lfloor N/2 \rfloor$ | Exact LP Optimum ($1 + \sum A_i = 1 + y^\top b$) | Certified Ceiling $r_{\max} = \lfloor \log_2 \mathrm{opt} \rfloor$ | Exact Strong Duality |
| --- | --- | --- | --- | --- |
| 13 | 6 | `10240/11` | `9` | `True` |
| 15 | 7 | `29696/7` | `12` | `True` |
| 17 | 8 | `28672/5` | `12` | `True` |
| 19 | 9 | `28672` | `14` | `True` |
| 21 | 10 | `262144/7` | `15` | `True` |

## 8. Reproducibility Commands

```bash
uv run python -O scripts/oqp35_ame_certify.py --replay --threads 3
uv run python -O scripts/render_oqp35_ame_note.py --check
uv run pytest -v -W error tests/test_oqp35_ame.py
```
