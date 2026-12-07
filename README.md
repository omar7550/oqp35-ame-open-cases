# IQOQI Open Quantum Problem #35: Certified `AME(n, d)` Open-Case Resolutions & Exact Rational Shadow-LP Bounds

This repository provides self-contained, dual-engine exact-certified witnesses advancing open cases of [IQOQI Open Quantum Problem #35](https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states/) (*Existence of Absolutely Maximally Entangled pure states*), pinned against the live Huber–Wyderka table (`17.11.2026`, 526 entries), 15 arXiv preprints through December 2026 (including `arXiv:1311.3009`, `arXiv:1502.05267`, `arXiv:2105.00513`, `arXiv:2110.00769`, `arXiv:2608.01011`, `arXiv:2608.05781`, `arXiv:2609.11796`, `arXiv:2611.17216`, and `arXiv:2612.00509`), classical Hermitian self-dual GRS bounds ($n \le q$), and concurrent GitHub certificates up to $n \le 20$ (`mizopl/clss-quantum-ame-mds`).

## Summary of Certified Results

### 1. Phase 2 — Algebraic-Geometry Resolutions of `AME(22, 16)` Through `AME(28, 16)` (7 Open Cells)

Combining a maximal elliptic-curve ($g = 1$, $N_1(16) = 25$) Hermitian self-dual MDS construction with a genus-2 hyperelliptic Frobenius-anti-invariant defect identity $\#(H \setminus \mathrm{bad}) = ((2q + 1 - N_1)^2 + w - 1)/2$ (crossing the elliptic Hasse–Weil ceiling $N_1(16) = 25$), four parent Hermitian self-dual MDS codes $[2k, k, k+1]_{256}$ ($k = 11, 12, 13, 14$) and their party-0 projections resolve **7 even-characteristic cells unresolved across all pinned sources**:

| Witness ID | Curve Genus & Invariants | Code Parameters | Newly Resolved Open Cells | Dual-Engine Exact Verification (C1 / C2 / Projected) |
| --- | --- | --- | --- | --- |
| `AME_22_16_elliptic_g1` | $g = 1$, $N_1 = 25, N_2 = 225, \#H = 9$ | `[22, 11, 12]_256` | **`AME(22, 16)`** | `705,432` / `705,431` / `352,716` minors (0 fail) |
| `AME_24_16_elliptic_g1` | $g = 1$, $N_1 = 25, N_2 = 225, \#H = 9$ | `[24, 12, 13]_256` | **`AME(24, 16)`**, **`AME(23, 16)`** | `2,704,156` / `2,704,155` / `1,352,078` minors (0 fail) |
| `AME_26_16_genus2_hyperelliptic` | $g = 2$, $N_1 = 27, N_2 = 263, \#(H \setminus \mathrm{bad}) = 18$ | `[26, 13, 14]_256` | **`AME(26, 16)`**, **`AME(25, 16)`** | `10,400,600` / `10,400,599` / `5,200,300` minors (0 fail) |
| `AME_28_16_genus2_hyperelliptic` | $g = 2$, $N_1 = 29, N_2 = 247, \#(H \setminus \mathrm{bad}) = 8$ | `[28, 14, 15]_256` | **`AME(28, 16)`**, **`AME(27, 16)`** | `40,116,600` / `40,116,599` / `20,058,300` minors (0 fail) |

Three odd-characteristic `parameter_reproduction` baselines (`[18, 9, 10]_25`, `[18, 9, 10]_49`, `[20, 10, 11]_121`) independently cross-check the ISO C11 + UBSan engines across $p = 5, 7, 11$.

See [docs/oqp35_ame_phase2_note.pdf](docs/oqp35_ame_phase2_note.pdf) for the complete Phase 2 mathematical note, proofs of Theorems 1–2, and exact algebraic-geometry specifications.

### 2. Phase 1 — Pure Stabilizer `AME(21, 16)`, Coupled `AME(N, 2q)` Threshold Reductions, & Exact Shadow-LP Bounds

| Target / Family | Priority Scope | Parameters | Dual-Engine Exact Verification |
| --- | --- | --- | --- |
| **`AME(21, 16)`** | Open across all pinned sources (`n = 21 > 20`, even prime power `q = 16`) | Pure stabilizer `[[21, 0, 11]]_16` Galois-twisted circulant $\mathbb{F}_{16}$-graph state (exhibited symmetry subgroup of order 84) | `352,716 / 352,716` bipartitions (Python + C1 + C2 + `84 x 168` binary symplectic) |
| **`AME(21, 2q)`** (`257 <= q < 524,288`; concrete **`AME(21, 514)`**) | New non-$\mathbb{F}_4$-linear 1-row $\mathbb{F}_2$ isotropic extension improving `arXiv:2611.17216v2` Cor. II.2 sufficient bound by **2,040x** | `r = 13, K = 256, w_min(S) = 11` (`d_sub = 3`) + `[22, 11, 12]_{257^2}` | `8,191` Pauli words + `705,432` minors (Python + C1 + C2) |
| **`AME(19, 2q)`** (`131 <= q < 131,072`; concrete **`AME(19, 262)`**) | Short corollary of `arXiv:2611.17216v2` App. B.2 padded +1 coordinate improving Cor. II.2 bound by **1,000.5x** | `r = 12, K = 128, w_min(S) = 10` (`d_sub = 1`) + `[20, 10, 11]_{131^2}` | `4,095` Pauli words + `184,756` minors (Python + C1 + C2) |
| **`AME(23, 2q)`** (`131 <= q < 2,097,152`; concrete **`AME(23, 262)`**) | Short corollary of 7-coordinate shortened `EQR_30 = [30, 15, 12]_4` improving Cor. II.2 bound by **16,008.8x** | `r = 16, K = 128, w_min(S) = 12` (`d_sub = 5`) + `[24, 12, 13]_{131^2}` | `65,535` Pauli words + `2,704,156` minors (Python + C1 + C2) |

Phase 1 also includes three Tier-2 even-characteristic re-derivations (`AME(15, 8)`, `AME(17, 8)`, `AME(19, 16)`), four published odd-characteristic baseline reproductions, and five zero-float exact rational (`fractions.Fraction`) primal-dual Rains quaternary Krawtchouk Shadow-LP certificates (`N = 13, 15, 17, 19, 21`).

See [docs/oqp35_ame_open_cases_note.pdf](docs/oqp35_ame_open_cases_note.pdf) for the complete Phase 1 mathematical note and exact generator specifications.

## Verification

Every Phase 1 and Phase 2 witness is verified from scratch by pure Python and two algorithmically independent strict ISO C11 + UBSan engines (`oqp35_ame_verify_{c1,c2}.c` and `oqp35_ame_phase2_verify_{c1,c2}.c`), with strict portfolio completeness and tamper-resistance tests.

Requirements: `gcc` (with `libubsan` / `-fsanitize=undefined`), `uv`, and Python 3.12.

```bash
./verify.sh
```

`./verify.sh` checks:
1. `sha256sum -c CHECKSUMS`
2. Phase 1 full dual-engine replay, deterministic note check, and pytest suite (`tests/test_oqp35_ame.py`)
3. Phase 2 full AG provenance + dual-engine replay (`--threads 8`), deterministic note check, and pytest suite (`tests/test_oqp35_ame_phase2.py`)

## License

MIT License — see [LICENSE](LICENSE).
