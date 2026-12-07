# IQOQI Open Quantum Problem #35: Certified `AME(n, d)` Open-Case Resolutions & Exact Rational Shadow-LP Bounds

This repository provides self-contained, dual-engine exact-certified witnesses advancing open cases of [IQOQI Open Quantum Problem #35](https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states/) (*Existence of Absolutely Maximally Entangled pure states*), pinned against the live Huber–Wyderka table (`17.11.2026`, 526 entries), 11 arXiv preprints through December 2026 (including `arXiv:1502.05267`, `arXiv:2608.01011`, `arXiv:2608.05781`, `arXiv:2609.11796`, `arXiv:2611.17216`, and `arXiv:2612.00509`), classical Hermitian self-dual GRS bounds ($n \le q$), and concurrent GitHub certificates up to $n \le 20$ (`mizopl/clss-quantum-ame-mds`).

## Summary of Certified Results

### 1. Tier-1 Open Witness & Coupled Threshold Improvements

| Target / Family | Priority Scope | Parameters | Dual-Engine Exact Verification |
| --- | --- | --- | --- |
| **`AME(21, 16)`** | Open across all pinned sources (`n = 21 > 20`, even prime power `q = 16`) | Pure stabilizer `[[21, 0, 11]]_16` Galois-twisted circulant $\mathbb{F}_{16}$-graph state (exhibited symmetry subgroup of order 84) | `352,716 / 352,716` bipartitions (Python + C1 + C2 + `84 x 168` binary symplectic) |
| **`AME(21, 2q)`** (`257 <= q < 524,288`; concrete **`AME(21, 514)`**) | New non-$\mathbb{F}_4$-linear 1-row $\mathbb{F}_2$ isotropic extension improving `arXiv:2611.17216v2` Cor. II.2 sufficient bound by **2,040x** | `r = 13, K = 256, w_min(S) = 11` (`d_sub = 3`) + `[22, 11, 12]_{257^2}` | `8,191` Pauli words + `705,432` minors (Python + C1 + C2) |
| **`AME(19, 2q)`** (`131 <= q < 131,072`; concrete **`AME(19, 262)`**) | Short corollary of `arXiv:2611.17216v2` App. B.2 padded +1 coordinate improving Cor. II.2 bound by **1,000.5x** | `r = 12, K = 128, w_min(S) = 10` (`d_sub = 1`) + `[20, 10, 11]_{131^2}` | `4,095` Pauli words + `184,756` minors (Python + C1 + C2) |
| **`AME(23, 2q)`** (`131 <= q < 2,097,152`; concrete **`AME(23, 262)`**) | Short corollary of 7-coordinate shortened `EQR_30 = [30, 15, 12]_4` improving Cor. II.2 bound by **16,008.8x** | `r = 16, K = 128, w_min(S) = 12` (`d_sub = 5`) + `[24, 12, 13]_{131^2}` | `65,535` Pauli words + `2,704,156` minors (Python + C1 + C2) |

### 2. Additional Certified Artifacts
- **Three Tier-2 independently re-derived even-characteristic pure stabilizer states** (`AME(15, 8)`, `AME(17, 8)`, `AME(19, 16)`), open in the Huber–Wyderka table and published arXiv literature, with concurrent overlap in `mizopl/clss-quantum-ame-mds` ($n \le 20$) explicitly cross-referenced.
- **Four published baseline parameter reproductions** (`[14, 7, 8]_{49}`, `[14, 7, 8]_{64}`, `[18, 9, 10]_{81}`, `[18, 9, 10]_{121}`) via independently constructed generator bases.
- **Five zero-float exact rational (`fractions.Fraction`) primal-dual Rains quaternary Krawtchouk Shadow-LP certificates** (`N = 13, 15, 17, 19, 21`) with exact strong duality (`10240/11`, `29696/7`, `28672/5`, `28672`, `262144/7`) proving `r_max = 9, 12, 12, 14, 15`.

See [docs/oqp35_ame_open_cases_note.pdf](docs/oqp35_ame_open_cases_note.pdf) for the complete mathematical note and exact generator specifications.

## Verification

Every witness is verified from scratch by pure Python and two algorithmically independent C11 + UBSan engines (`scripts/oqp35_ame_verify_c1.c` and `scripts/oqp35_ame_verify_c2.c`), with strict portfolio completeness and tamper-resistance tests.

Requirements: `gcc` (with `libubsan` / `-fsanitize=undefined`), `uv`, and Python 3.12.

```bash
./verify.sh
```

`./verify.sh` checks:
1. `sha256sum -c CHECKSUMS`
2. `uv run --python 3.12 python -O -W error scripts/oqp35_ame_certify.py --replay --threads 3`
3. `uv run --python 3.12 python -O -W error scripts/render_oqp35_ame_note.py --check`
4. `uv run --python 3.12 pytest -v -W error tests/test_oqp35_ame.py`

## License

MIT License — see [LICENSE](LICENSE).
