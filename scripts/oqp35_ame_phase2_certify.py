#!/usr/bin/env python3
"""Dual-engine exact certifier and deterministic replay driver for IQOQI OQP #35 Phase 2.

Constructs from algebraic-geometry first principles and exhaustively dual-engine certifies
(via two algorithmically independent C11 + UBSan verifiers plus pure-Python verification):

  1. Seven universally open even-characteristic pure stabilizer AME(n, 16) cells
     (all strictly disjoint from Huber-Wyderka, Grassl-Rotteler 1502.05267, Hontarenko-Zyczkowski
     2609.11796, Pandya 2611.17216 / 2612.00509, mizopl/clss-quantum-ame-mds, and Phase 1 AME(21,16)):
     - Elliptic curve E/F_16 (g = 1, N_1 = 25):
       * AME_22_16_elliptic_g1: [22, 11, 12]_256 -> AME(22, 16) (projected AME(21,16) cross-checks Phase 1)
       * AME_24_16_elliptic_g1: [24, 12, 13]_256 -> AME(24, 16) + projected AME(23, 16)
     - Genus-2 hyperelliptic curves C_1, C_2 / F_16 (g = 2, strictly beyond the elliptic Hasse-Weil
       ceiling N_1(16) = 25, proving the exact Frobenius-anti-invariant defect identity
       |im(1 - phi)| - |bad| = ((2q + 1 - N_1)^2 + w - 1) / 2):
       * AME_26_16_genus2_hyperelliptic: [26, 13, 14]_256 -> AME(26, 16) + projected AME(25, 16)
       * AME_28_16_genus2_hyperelliptic: [28, 14, 15]_256 -> AME(28, 16) + projected AME(27, 16)

  2. Three independent odd-characteristic parameter reproductions (explicitly labeled
     parameter_reproduction, exercising p = 5, 7, 11 in both C1 and C2):
     - BASELINE_EQR18_F25_AME_18_5: [18, 9, 10]_25 -> AME(18, 5) + AME(17, 5) (Grassl N > 2q)
     - BASELINE_EQR18_F49_AME_18_7: [18, 9, 10]_49 -> AME(18, 7) + AME(17, 7) (Grassl N > 2q)
     - BASELINE_BISPEC_F121_AME_20_11: [20, 10, 11]_121 -> AME(20, 11) + AME(19, 11)

Supports:
  --generate : Build all witnesses and baselines from first principles, certify with Python + C1 + C2,
               and write data/oqp35_ame_phase2/{ame_phase2_certificates,baseline_checks}.json.
  --replay   : Read committed JSON artifacts, verify exact portfolio completeness, re-derive every AG
               code matrix from its recorded curve/divisor specification, verify exact Hermitian
               unitarity & prime-field symplectic commutation in pure Python, and re-run both strict
               C11 + UBSan engines exhaustively over every minor and projected minor.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import tempfile
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = REPO_ROOT / "scripts"
DATA_DIR = REPO_ROOT / "data" / "oqp35_ame_phase2"
C1_SRC = SCRIPTS_DIR / "oqp35_ame_phase2_verify_c1.c"
C2_SRC = SCRIPTS_DIR / "oqp35_ame_phase2_verify_c2.c"

STRICT_CFLAGS = [
    "-std=c11",
    "-pedantic-errors",
    "-O3",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-DNDEBUG",
    "-fsanitize=undefined",
    "-fno-sanitize-recover=all",
    "-pthread",
]

EXPECTED_WITNESS_SPECS: dict[str, dict[str, Any]] = {
    "AME_22_16_elliptic_g1": {
        "family": "elliptic_g1",
        "p": 2,
        "e": 8,
        "mod_poly": [1, 0, 1, 1, 1, 0, 0, 0, 1],
        "field_order": 256,
        "q": 16,
        "n": 22,
        "k": 11,
        "d_code": 12,
        "projected_n": 21,
        "projected_d_quantum": 11,
        "newly_resolved_cells": [{"n": 22, "d": 16}],
    },
    "AME_24_16_elliptic_g1": {
        "family": "elliptic_g1",
        "p": 2,
        "e": 8,
        "mod_poly": [1, 0, 1, 1, 1, 0, 0, 0, 1],
        "field_order": 256,
        "q": 16,
        "n": 24,
        "k": 12,
        "d_code": 13,
        "projected_n": 23,
        "projected_d_quantum": 12,
        "newly_resolved_cells": [{"n": 24, "d": 16}, {"n": 23, "d": 16}],
    },
    "AME_26_16_genus2_hyperelliptic": {
        "family": "genus2_hyperelliptic",
        "p": 2,
        "e": 8,
        "mod_poly": [1, 0, 1, 1, 1, 0, 0, 0, 1],
        "field_order": 256,
        "q": 16,
        "n": 26,
        "k": 13,
        "d_code": 14,
        "projected_n": 25,
        "projected_d_quantum": 13,
        "newly_resolved_cells": [{"n": 26, "d": 16}, {"n": 25, "d": 16}],
    },
    "AME_28_16_genus2_hyperelliptic": {
        "family": "genus2_hyperelliptic",
        "p": 2,
        "e": 8,
        "mod_poly": [1, 0, 1, 1, 1, 0, 0, 0, 1],
        "field_order": 256,
        "q": 16,
        "n": 28,
        "k": 14,
        "d_code": 15,
        "projected_n": 27,
        "projected_d_quantum": 14,
        "newly_resolved_cells": [{"n": 28, "d": 16}, {"n": 27, "d": 16}],
    },
}

EXPECTED_BASELINE_SPECS: dict[str, dict[str, Any]] = {
    "BASELINE_EQR18_F25_AME_18_5": {
        "p": 5,
        "e": 2,
        "mod_poly": [2, 4, 1],
        "field_order": 25,
        "q": 5,
        "n": 18,
        "k": 9,
        "projected_n": 17,
    },
    "BASELINE_EQR18_F49_AME_18_7": {
        "p": 7,
        "e": 2,
        "mod_poly": [3, 6, 1],
        "field_order": 49,
        "q": 7,
        "n": 18,
        "k": 9,
        "projected_n": 17,
    },
    "BASELINE_BISPEC_F121_AME_20_11": {
        "p": 11,
        "e": 2,
        "mod_poly": [2, 7, 1],
        "field_order": 121,
        "q": 11,
        "n": 20,
        "k": 10,
        "projected_n": 19,
    },
}

EXPECTED_WITNESS_IDS = [
    "AME_22_16_elliptic_g1",
    "AME_24_16_elliptic_g1",
    "AME_26_16_genus2_hyperelliptic",
    "AME_28_16_genus2_hyperelliptic",
]

EXPECTED_NEWLY_RESOLVED_CELLS = [
    (22, 16),
    (23, 16),
    (24, 16),
    (25, 16),
    (26, 16),
    (27, 16),
    (28, 16),
]

EXPECTED_BASELINE_IDS = [
    "BASELINE_EQR18_F25_AME_18_5",
    "BASELINE_EQR18_F49_AME_18_7",
    "BASELINE_BISPEC_F121_AME_20_11",
]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _check_no_symlink_path(path: Path) -> None:
    try:
        rel_parts = path.relative_to(REPO_ROOT).parts
        cur = REPO_ROOT
        for part in rel_parts:
            cur = cur / part
            if cur.is_symlink():
                raise ValueError(f"Refusing symlink component: {cur}")
    except ValueError as exc:
        if "Refusing symlink" in str(exc):
            raise
        if path.is_symlink() or path.parent.is_symlink():
            raise ValueError(f"Refusing symlink path: {path}")
    if path.is_symlink():
        raise ValueError(f"Refusing symlink: {path}")


def _no_dup_object_pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _reject_non_finite_constant(val: str) -> Any:
    raise ValueError(f"Non-finite JSON constant forbidden: {val!r}")


def _reject_float_lexeme(val: str) -> Any:
    raise ValueError(f"Floating-point JSON number forbidden in exact integer manifest: {val!r}")


def strict_type_eq(a: Any, b: Any) -> bool:
    """Recursive type-sensitive equality (rejects bool/int and float/int coercion)."""
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        return len(a) == len(b) and all(k in b and strict_type_eq(v, b[k]) for k, v in a.items())
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(strict_type_eq(x, y) for x, y in zip(a, b))
    return bool(a == b)


def _is_exact_int(x: Any) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def strict_load_json(path: Path) -> Any:
    _check_no_symlink_path(path)
    raw = path.read_bytes()
    if b"\r" in raw:
        raise ValueError(f"CRLF line endings forbidden in {path.name}")
    if b"\x00" in raw:
        raise ValueError(f"Embedded NUL byte forbidden in {path.name}")
    text = raw.decode("utf-8")
    return json.loads(
        text,
        object_pairs_hook=_no_dup_object_pairs_hook,
        parse_constant=_reject_non_finite_constant,
        parse_float=_reject_float_lexeme,
    )


def atomic_write_json(path: Path, obj: Any) -> None:
    payload = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    require("\r" not in payload, f"CRLF forbidden in output {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        _check_no_symlink_path(path)
    except ValueError as exc:
        raise RuntimeError(str(exc)) from exc
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(payload)
        os.replace(str(tmp_path), str(path))
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise


def sha256_canonical(obj: Any) -> str:
    data = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(data).hexdigest()


# ==================== Pure-Python exact finite-field arithmetic ====================


class FiniteField:
    """Exact finite field F_{p^e} = F_p[x] / (mod_poly(x)) with integer packing."""

    def __init__(self, p: int, e: int, mod_poly: list[int]) -> None:
        require(p >= 2 and e >= 2 and e % 2 == 0, f"Invalid field parameters p={p}, e={e}")
        require(len(mod_poly) == e + 1 and mod_poly[e] == 1, "mod_poly must be monic of degree e")
        self.p = p
        self.e = e
        self.mod_poly = list(mod_poly)
        self.Q = p**e
        self.q = p ** (e // 2)
        self.neg_one = 1 if p == 2 else (p - 1)
        self.mul_tbl = [[0] * self.Q for _ in range(self.Q)]
        self.add_tbl = [[0] * self.Q for _ in range(self.Q)]
        self.sub_tbl = [[0] * self.Q for _ in range(self.Q)]
        for a in range(self.Q):
            ca = self._unpack(a)
            for b in range(self.Q):
                cb = self._unpack(b)
                if p == 2:
                    self.add_tbl[a][b] = a ^ b
                    self.sub_tbl[a][b] = a ^ b
                else:
                    self.add_tbl[a][b] = self._pack([(ca[i] + cb[i]) % p for i in range(e)])
                    self.sub_tbl[a][b] = self._pack([(ca[i] - cb[i]) % p for i in range(e)])
                self.mul_tbl[a][b] = self._raw_mul(ca, cb)
        self.inv_tbl = [0] * self.Q
        self.conj_tbl = [0] * self.Q
        for a in range(1, self.Q):
            inv_a = self.pow(a, self.Q - 2)
            require(self.mul_tbl[a][inv_a] == 1, f"Field inversion failed at a={a} (reducible poly?)")
            self.inv_tbl[a] = inv_a
        for a in range(self.Q):
            self.conj_tbl[a] = self.pow(a, self.q)
        self.subfield = [x for x in range(self.Q) if self.conj_tbl[x] == x]
        require(len(self.subfield) == self.q, "Subfield F_q cardinality mismatch")

    def _unpack(self, v: int) -> list[int]:
        out = [0] * self.e
        for i in range(self.e):
            out[i] = v % self.p
            v //= self.p
        return out

    def _pack(self, c: list[int]) -> int:
        v = 0
        for x in reversed(c):
            v = v * self.p + x
        return v

    def _raw_mul(self, ca: list[int], cb: list[int]) -> int:
        prod = [0] * (2 * self.e - 1)
        for i, x in enumerate(ca):
            if x == 0:
                continue
            for j, y in enumerate(cb):
                if y == 0:
                    continue
                prod[i + j] = (prod[i + j] + x * y) % self.p
        for i in range(2 * self.e - 2, self.e - 1, -1):
            c = prod[i]
            if c == 0:
                continue
            for j in range(self.e + 1):
                prod[i - self.e + j] = (prod[i - self.e + j] - c * self.mod_poly[j]) % self.p
        return self._pack(prod[: self.e])

    def add(self, a: int, b: int) -> int:
        return self.add_tbl[a][b]

    def sub(self, a: int, b: int) -> int:
        return self.sub_tbl[a][b]

    def mul(self, a: int, b: int) -> int:
        return self.mul_tbl[a][b]

    def inv(self, a: int) -> int:
        require(a != 0, "Division by zero in finite field")
        return self.inv_tbl[a]

    def conj(self, a: int) -> int:
        return self.conj_tbl[a]

    def pow(self, a: int, exp: int) -> int:
        res = 1
        cur = a
        while exp > 0:
            if exp & 1:
                res = self.mul_tbl[res][cur]
            cur = self.mul_tbl[cur][cur]
            exp >>= 1
        return res

    def nullspace(self, M: list[list[int]]) -> list[list[int]]:
        m = len(M)
        n = len(M[0])
        A = [row[:] for row in M]
        pivs: list[int] = []
        r = 0
        for c in range(n):
            piv = -1
            for i in range(r, m):
                if A[i][c] != 0:
                    piv = i
                    break
            if piv == -1:
                continue
            A[r], A[piv] = A[piv], A[r]
            iv = self.inv(A[r][c])
            A[r] = [self.mul(x, iv) for x in A[r]]
            for i in range(m):
                if i != r and A[i][c] != 0:
                    fac = A[i][c]
                    for j in range(c, n):
                        A[i][j] = self.sub(A[i][j], self.mul(fac, A[r][j]))
            pivs.append(c)
            r += 1
        piv_set = set(pivs)
        basis: list[list[int]] = []
        for fc in range(n):
            if fc in piv_set:
                continue
            vec = [0] * n
            vec[fc] = 1
            for row_idx, pc in enumerate(pivs):
                vec[pc] = self.sub(0, A[row_idx][fc])
            basis.append(vec)
        return basis

    def rref_systematic(self, Hcode: list[list[int]]) -> list[list[int]]:
        k = len(Hcode)
        n = len(Hcode[0])
        require(n == 2 * k, "Systematic reduction expects k x 2k matrix")
        M = [row[:] for row in Hcode]
        for col in range(k):
            piv = -1
            for i in range(col, k):
                if M[i][col] != 0:
                    piv = i
                    break
            require(piv != -1, f"Left {k}x{k} block singular at column {col}")
            M[col], M[piv] = M[piv], M[col]
            iv = self.inv(M[col][col])
            M[col] = [self.mul(x, iv) for x in M[col]]
            for i in range(k):
                if i != col and M[i][col] != 0:
                    fac = M[i][col]
                    for j in range(n):
                        M[i][j] = self.sub(M[i][j], self.mul(fac, M[col][j]))
        return [row[k:] for row in M]


def verify_python_hermitian_and_symplectic(gf: FiniteField, A: list[list[int]]) -> dict[str, Any]:
    """Pure-Python independent verification of Hermitian unitarity AND prime-field symplectic commutation."""
    k = len(A)
    require(k >= 2 and all(len(row) == k for row in A), "A must be square k x k")
    for row in A:
        for val in row:
            require(isinstance(val, int) and 0 <= val < gf.Q, f"Out-of-range entry {val}")

    # 1. Left and right Hermitian unitarity: A * A^dag = A^dag * A = -I_k
    for a in range(k):
        for b in range(k):
            left = 0
            right = 0
            for t in range(k):
                left = gf.add(left, gf.mul(A[a][t], gf.conj(A[b][t])))
                right = gf.add(right, gf.mul(gf.conj(A[t][a]), A[t][b]))
            expect = gf.neg_one if a == b else 0
            require(left == expect, f"Left unitarity failed at ({a},{b})")
            require(right == expect, f"Right unitarity failed at ({a},{b})")

    # 2. Trace-alternating / prime-field symplectic commutation check:
    # Choose a fixed non-self-conjugate omega in F_{q^2} \ F_q so every element u in F_{q^2}
    # decomposes uniquely as u = x + omega * z with x, z in F_q, and
    # Tr_{F_q/F_p}(<u, v>_symp) = Tr_{F_q/F_p}((u * v^q - u^q * v) / (omega - omega^q)) == 0
    # for all rows of G = [I_k | A] and omega * G!
    omega = -1
    for cand in range(1, gf.Q):
        if gf.conj(cand) != cand:
            omega = cand
            break
    require(omega > 0, "Failed to find non-subfield element omega")
    denom_inv = gf.inv(gf.sub(omega, gf.conj(omega)))

    G = [[(1 if j == i else 0) if j < k else A[i][j - k] for j in range(2 * k)] for i in range(k)]
    # Check 2k generators: {G_r, omega * G_r} are pairwise trace-symplectic orthogonal over F_q
    gens = G + [[gf.mul(omega, x) for x in row] for row in G]
    for a in range(2 * k):
        for b in range(a, 2 * k):
            acc = 0
            for j in range(2 * k):
                u = gens[a][j]
                v = gens[b][j]
                diff = gf.sub(gf.mul(u, gf.conj(v)), gf.mul(gf.conj(u), v))
                acc = gf.add(acc, gf.mul(diff, denom_inv))
            require(acc == 0, f"Prime-field symplectic commutation failed at pair ({a},{b})")

    return {
        "python_left_right_unitary": True,
        "python_symplectic_commuting_2k_generators": True,
        "symplectic_basis_omega": omega,
        "code_n": 2 * k,
        "code_k": k,
        "code_d_if_mds": k + 1,
    }


# ==================== First-Principles Algebraic-Geometry Builders ====================


def build_elliptic_witness(
    gf: FiniteField,
    curve_c0: int,
    n_target: int,
    q_point: tuple[int, int],
) -> tuple[list[list[int]], dict[str, Any]]:
    """Construct exact Hermitian self-dual MDS [2k, k, k+1]_{256} from elliptic curve y^2 + y = x^3 + c0 / F_16."""
    require(gf.p == 2 and gf.e == 8 and gf.q == 16, "Elliptic builder targets GF(256) / F_16")
    require(n_target % 2 == 0 and n_target in (22, 24), f"Unsupported elliptic length {n_target}")
    k = n_target // 2
    f16_set = set(gf.subfield)

    # Enumerate affine F_16-points on E: y^2 + y = x^3 + c0 in deterministic sorted order
    pts16: list[tuple[int, int]] = []
    for x in sorted(gf.subfield):
        rhs = gf.add(gf.pow(x, 3), curve_c0)
        for y in sorted(gf.subfield):
            if gf.add(gf.mul(y, y), y) == rhs:
                pts16.append((x, y))
    require(len(pts16) == 24, f"Expected 24 affine F_16 points on E, got {len(pts16)}")

    # Count F_256 affine points
    pts256_cnt = 0
    for x in range(gf.Q):
        rhs = gf.add(gf.pow(x, 3), curve_c0)
        for y in range(gf.Q):
            if gf.add(gf.mul(y, y), y) == rhs:
                pts256_cnt += 1
    n1 = len(pts16) + 1  # 25
    n2 = pts256_cnt + 1  # 225

    # Elliptic group law on y^2 + y = x^3 + c0 (char 2, a1=0, a3=1):
    # -P = (x, y + 1); P1 + P2 uses standard chord-and-tangent formulas
    def ec_neg(P: tuple[int, int] | None) -> tuple[int, int] | None:
        if P is None:
            return None
        return (P[0], gf.add(P[1], 1))

    def ec_add(P: tuple[int, int] | None, Qp: tuple[int, int] | None) -> tuple[int, int] | None:
        if P is None:
            return Qp
        if Qp is None:
            return P
        x1, y1 = P
        x2, y2 = Qp
        if x1 == x2:
            if y1 != y2:
                return None
            # Tangent slope: 3*x1^2 / (2*y1 + 1) = x1^2 (in char 2!)
            lam = gf.mul(x1, x1)
        else:
            lam = gf.mul(gf.add(y1, y2), gf.inv(gf.add(x1, x2)))
        x3 = gf.add(gf.mul(lam, lam), gf.add(x1, x2))
        y3 = gf.add(gf.mul(lam, gf.add(x1, x3)), gf.add(y1, 1))
        return (x3, y3)

    # Select D of size n_target as exact union of hyperelliptic/involution pairs {(x, y), (x, y+1)}
    # so sum(D) = O in E(F_16)!
    D = pts16[:n_target]
    d_sum: tuple[int, int] | None = None
    for P in D:
        d_sum = ec_add(d_sum, P)
    require(d_sum is None, "Selected D must sum to O in E(F_16)")

    # Verify Q = q_point lies on E(F_256) \ E(F_16) and Q + phi(Q) == O == sum(D)
    qx, qy = q_point
    require(
        _is_exact_int(curve_c0) and _is_exact_int(n_target) and _is_exact_int(qx) and _is_exact_int(qy),
        "Elliptic builder parameters must be exact ints (not bool)",
    )
    require(gf.add(gf.mul(qy, qy), qy) == gf.add(gf.pow(qx, 3), curve_c0), "Q is not on curve E")
    require(not (qx in f16_set and qy in f16_set), "Q must lie outside E(F_16) for automatic MDS")
    q_phi = (gf.conj(qx), gf.conj(qy))
    require(ec_add(q_point, q_phi) is None, "Q + phi(Q) must equal O = sum(D)")

    # Construct exact basis of L((k-1)*O + Q):
    # Multiply by (x - qx): div(x - qx) = Q + (-Q) - 2*O, so
    # g in L((k-1)*O + Q)  <==>  (x - qx)*g in L((k+1)*O - (-Q))!
    # Basis of L((k+1)*O) has k+1 functions: x^i (2i <= k+1) and x^j*y (2j+3 <= k+1).
    # Note: for n=22 (k=11), k+1=12 -> x^0..x^6 (7) and x^0*y..x^4*y (5) -> 12 functions!
    # For n=24 (k=12), k+1=13 -> x^0..x^6 (7) and x^0*y..x^5*y (6) -> 13 functions!
    # Wait: if qx in F_16, (x - qx) vanishes on the pair (qx, y) in D!
    # Check: qx = 0 IS in F_16 (Wait: at x=0, y^2+y=10 has Tr_16(10)=1, so NO F_16-point has x=0!!).
    require(all(x != qx for x, _ in D), "qx must not collide with any x-coordinate in D")

    neg_q = ec_neg(q_point)
    require(neg_q is not None, "neg_q cannot be infinity")
    nqx, nqy = neg_q if neg_q is not None else (0, 0)

    deg_pole = k + 1
    raw_terms: list[tuple[int, int]] = []  # (x_pow, y_pow)
    for i in range(deg_pole // 2 + 1):
        raw_terms.append((i, 0))
    for j in range((deg_pole - 3) // 2 + 1):
        raw_terms.append((j, 1))
    require(len(raw_terms) == k + 1, f"Expected {k+1} raw basis functions in L(({k+1})O)")

    # Vanishing constraint at -Q = (nqx, nqy)
    c_row = [
        gf.mul(gf.pow(nqx, xp), nqy if yp == 1 else 1)
        for xp, yp in raw_terms
    ]
    ns = gf.nullspace([c_row])
    require(len(ns) == k, f"Expected dim L(G) = {k}, got {len(ns)}")

    # Evaluate L(G) basis on D: g(x, y) = (sum c_m x^{xp} y^{yp}) / (x + qx)
    eval_raw = [[0] * len(raw_terms) for _ in range(n_target)]
    for idx, (x, y) in enumerate(D):
        inv_den = gf.inv(gf.add(x, qx))
        for col, (xp, yp) in enumerate(raw_terms):
            val = gf.mul(gf.pow(x, xp), y if yp == 1 else 1)
            eval_raw[idx][col] = gf.mul(val, inv_den)

    Gmat = [[0] * n_target for _ in range(k)]
    for r in range(k):
        for idx in range(n_target):
            acc = 0
            for col in range(len(raw_terms)):
                if ns[r][col]:
                    acc = gf.add(acc, gf.mul(ns[r][col], eval_raw[idx][col]))
            Gmat[r][idx] = acc

    # Solve unique residue weight vector w in (F_16*)^n
    eqs = [[gf.mul(Gmat[a][j], gf.conj(Gmat[b][j])) for j in range(n_target)] for a in range(k) for b in range(k)]
    w_ns = gf.nullspace(eqs)
    require(len(w_ns) == 1, f"Expected unique weight ray, got dim {len(w_ns)}")
    w0_inv = gf.inv(w_ns[0][0])
    w = [gf.mul(x, w0_inv) for x in w_ns[0]]
    require(all(x in f16_set and x != 0 for x in w), "Weights must all lie in F_16*")

    # Deterministic canonical choice of v_j = min { v in GF(256)* : v^{17} == w_j }
    root17: dict[int, int] = {}
    for cand in range(1, gf.Q):
        val = gf.pow(cand, gf.q + 1)
        if val not in root17:
            root17[val] = cand
    v_scale = [root17[wj] for wj in w]

    Hcode = [[gf.mul(Gmat[r][j], v_scale[j]) for j in range(n_target)] for r in range(k)]
    A = gf.rref_systematic(Hcode)

    meta = {
        "curve_genus": 1,
        "curve_equation": f"y^2 + y = x^3 + {curve_c0} over F_16 (GF(256) mod 0x11d)",
        "curve_c0": curve_c0,
        "N1_F16_points": n1,
        "N2_F256_points": n2,
        "L_minus_1_im_size": n2 // n1,
        "divisor_Q": [qx, qy],
        "evaluation_points_count": n_target,
        "weights_in_F16_star": w,
        "column_scalers_v": v_scale,
    }
    return A, meta


def _poly_trim(a: list[int]) -> list[int]:
    out = list(a)
    while out and out[-1] == 0:
        out.pop()
    return out


def _poly_add(gf: FiniteField, a: list[int], b: list[int]) -> list[int]:
    r = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        r[i] = gf.add(r[i], x)
    for i, x in enumerate(b):
        r[i] = gf.add(r[i], x)
    return _poly_trim(r)


def _poly_mul(gf: FiniteField, a: list[int], b: list[int]) -> list[int]:
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y == 0:
                continue
            r[i + j] = gf.add(r[i + j], gf.mul(x, y))
    return _poly_trim(r)


def _poly_divmod(gf: FiniteField, a_in: list[int], b_in: list[int]) -> tuple[list[int], list[int]]:
    a = list(a_in)
    b = _poly_trim(b_in)
    require(len(b) > 0, "Polynomial division by zero")
    if len(a) < len(b):
        return [], _poly_trim(a)
    q = [0] * (len(a) - len(b) + 1)
    invb = gf.inv(b[-1])
    while len(a) >= len(b):
        c = gf.mul(a[-1], invb)
        sh = len(a) - len(b)
        q[sh] = c
        for i in range(len(b)):
            a[sh + i] = gf.sub(a[sh + i], gf.mul(c, b[i]))
        a = _poly_trim(a)
    return _poly_trim(q), a


def _poly_xgcd(gf: FiniteField, a_in: list[int], b_in: list[int]) -> tuple[list[int], list[int], list[int]]:
    a = _poly_trim(a_in)
    b = _poly_trim(b_in)
    x0, x1 = [1], []
    y0, y1 = [], [1]
    while b:
        q, r = _poly_divmod(gf, a, b)
        a, b = b, r
        x0, x1 = x1, _poly_add(gf, x0, _poly_mul(gf, q, x1))  # char 2
        y0, y1 = y1, _poly_add(gf, y0, _poly_mul(gf, q, y1))
    if a:
        inv = gf.inv(a[-1])
        a = [gf.mul(c, inv) for c in a]
        x0 = [gf.mul(c, inv) for c in x0]
        y0 = [gf.mul(c, inv) for c in y0]
    return a, x0, y0


def _poly_eval(gf: FiniteField, p: list[int], x: int) -> int:
    r = 0
    for c in reversed(p):
        r = gf.add(gf.mul(r, x), c)
    return r


def build_genus2_witness(
    gf: FiniteField,
    h: list[int],
    f: list[int],
    n_target: int,
    mumford_u: list[int],
    mumford_v: list[int],
) -> tuple[list[list[int]], dict[str, Any]]:
    """Construct exact Hermitian self-dual MDS [2k, k, k+1]_{256} from smooth genus-2 curve
    y^2 + h(x)y = f(x) over F_16 and verify the exact Frobenius-anti-invariant defect theorem."""
    require(gf.p == 2 and gf.e == 8 and gf.q == 16, "Genus-2 builder targets GF(256) / F_16")
    require(
        _is_exact_int(n_target)
        and isinstance(h, list) and all(_is_exact_int(c) for c in h)
        and isinstance(f, list) and all(_is_exact_int(c) for c in f)
        and isinstance(mumford_u, list) and all(_is_exact_int(c) for c in mumford_u)
        and isinstance(mumford_v, list) and all(_is_exact_int(c) for c in mumford_v),
        "Genus-2 builder parameters must be exact ints/lists of exact ints (not bool)",
    )
    require(len(h) == 3 and h[2] == 1 and len(f) == 6 and f[5] != 0, "Expected deg(h)=2, deg(f)=5")
    k = n_target // 2
    f16_set = set(gf.subfield)

    # 1. Verify h(x) is irreducible over F_16 (so w = 1: only infinity O is F_16-Weierstrass)
    roots_h_f16 = [x for x in gf.subfield if _poly_eval(gf, h, x) == 0]
    require(len(roots_h_f16) == 0, "Expected h(x) irreducible over F_16 (w = 1)")
    roots_h_f256 = [x for x in range(gf.Q) if _poly_eval(gf, h, x) == 0]
    require(len(roots_h_f256) == 2, "Expected 2 roots of quadratic h(x) in GF(256)")
    # Smoothness over F_bar: at roots of h, h'(r)^2 f(r) + f'(r)^2 != 0
    hp = [h[1]]
    fp = [f[1], 0, f[3], 0, f[5]]
    for rt in roots_h_f256:
        val = gf.add(gf.mul(gf.pow(_poly_eval(gf, hp, rt), 2), _poly_eval(gf, f, rt)), gf.pow(_poly_eval(gf, fp, rt), 2))
        require(val != 0, f"Curve singular at x={rt}")

    # 2. Enumerate affine F_16 points (D) and F_256 points
    pts16: list[tuple[int, int]] = []
    for x in sorted(gf.subfield):
        hx = _poly_eval(gf, h, x)
        fx = _poly_eval(gf, f, x)
        for y in sorted(gf.subfield):
            if gf.add(gf.mul(y, y), gf.mul(hx, y)) == fx:
                pts16.append((x, y))
    require(len(pts16) == n_target, f"Expected {n_target} affine F_16 points, got {len(pts16)}")

    pts256: list[tuple[int, int]] = []
    for x in range(gf.Q):
        hx = _poly_eval(gf, h, x)
        fx = _poly_eval(gf, f, x)
        for y in range(gf.Q):
            if gf.add(gf.mul(y, y), gf.mul(hx, y)) == fx:
                pts256.append((x, y))

    n1 = len(pts16) + 1
    n2 = len(pts256) + 1
    w_weierstrass = 1
    s1 = gf.q + 1 - n1
    s2 = gf.Q + 1 - n2
    e2 = (s1 * s1 - s2) // 2
    jac_f16 = 1 - s1 + e2 - gf.q * s1 + gf.Q
    im_expected = 1 + s1 + e2 + gf.q * s1 + gf.Q
    bad_formula = 1 + (n2 + 2 * gf.q + 2 - 2 * n1 - w_weierstrass) // 2
    free_formula = ((2 * gf.q + 1 - n1) ** 2 + w_weierstrass - 1) // 2
    require(im_expected - bad_formula == free_formula, "Exact defect identity mismatch")

    # 3. Cantor's algorithm in J_C(F_256) to verify X + X^phi = 0 and 2X not in bad
    def cantor_reduce(u_in: list[int], v_in: list[int]) -> tuple[tuple[int, ...], tuple[int, ...]]:
        u = list(u_in)
        v = list(v_in)
        while len(u) - 1 > 2:
            num = _poly_add(gf, _poly_add(gf, f, _poly_mul(gf, h, v)), _poly_mul(gf, v, v))
            u2, rem = _poly_divmod(gf, num, u)
            require(len(rem) == 0, "Cantor reduction non-exact division")
            inv_lead = gf.inv(u2[-1])
            u2 = [gf.mul(c, inv_lead) for c in u2]
            _, v2 = _poly_divmod(gf, _poly_add(gf, h, v), u2)
            u, v = u2, v2
        inv_lead = gf.inv(u[-1])
        u = [gf.mul(c, inv_lead) for c in u]
        _, v = _poly_divmod(gf, v, u)
        return tuple(u), tuple(v)

    def cantor_add(
        D1: tuple[tuple[int, ...], tuple[int, ...]],
        D2: tuple[tuple[int, ...], tuple[int, ...]],
    ) -> tuple[tuple[int, ...], tuple[int, ...]]:
        u1, v1 = list(D1[0]), list(D1[1])
        u2, v2 = list(D2[0]), list(D2[1])
        d1, e1, e2_p = _poly_xgcd(gf, u1, u2)
        s_sum = _poly_add(gf, _poly_add(gf, v1, v2), h)
        d, c1, c2 = _poly_xgcd(gf, d1, s_sum)
        s1_p = _poly_mul(gf, c1, e1)
        s2_p = _poly_mul(gf, c1, e2_p)
        s3_p = c2
        u, rem = _poly_divmod(gf, _poly_mul(gf, u1, u2), _poly_mul(gf, d, d))
        require(len(rem) == 0, "Cantor add u division non-exact")
        t1 = _poly_mul(gf, _poly_mul(gf, s1_p, u1), v2)
        t2 = _poly_mul(gf, _poly_mul(gf, s2_p, u2), v1)
        t3 = _poly_mul(gf, s3_p, _poly_add(gf, _poly_mul(gf, v1, v2), f))
        v_div, rem = _poly_divmod(gf, _poly_add(gf, _poly_add(gf, t1, t2), t3), d)
        require(len(rem) == 0, "Cantor add v division non-exact")
        _, v = _poly_divmod(gf, v_div, u)
        return cantor_reduce(u, v)

    def cantor_neg(D: tuple[tuple[int, ...], tuple[int, ...]]) -> tuple[tuple[int, ...], tuple[int, ...]]:
        u, v = list(D[0]), list(D[1])
        _, vn = _poly_divmod(gf, _poly_add(gf, v, h), u)
        return tuple(u), tuple(vn)

    def cantor_conj(D: tuple[tuple[int, ...], tuple[int, ...]]) -> tuple[tuple[int, ...], tuple[int, ...]]:
        return tuple(gf.conj(c) for c in D[0]), tuple(gf.conj(c) for c in D[1])

    # Verify exact |bad| == bad_formula
    bad_set: set[tuple[tuple[int, ...], tuple[int, ...]]] = {((1,), ())}
    for x, y in pts256:
        P = ((x, 1), (y,) if y else ())
        bad_set.add(cantor_add(P, cantor_neg(cantor_conj(P))))
    require(len(bad_set) == bad_formula, f"|bad|={len(bad_set)} != formula {bad_formula}")

    # Verify X = (mumford_u, mumford_v) is a valid reduced divisor, X + X^phi == 0, and 2X not in bad
    u = _poly_trim(mumford_u)
    v = _poly_trim(mumford_v)
    require(len(u) == 3 and u[2] == 1, "Expected monic quadratic Mumford u(x)")
    require(all(_poly_eval(gf, u, x) != 0 for x in gf.subfield), "Support of u(x) must be disjoint from F_16")
    _, check_rem = _poly_divmod(gf, _poly_add(gf, _poly_add(gf, f, _poly_mul(gf, h, v)), _poly_mul(gf, v, v)), u)
    require(len(check_rem) == 0, "Mumford (u, v) does not lie on curve C")
    X = (tuple(u), tuple(v))
    require(cantor_add(X, cantor_conj(X)) == ((1,), ()), "Divisor X fails X + X^phi == 0")
    two_X = cantor_add(X, X)
    require(two_X not in bad_set, "Divisor X fails automatic-MDS condition 2X not in bad")

    # 4. Construct exact Riemann-Roch basis L((k-1)*O + Q1 + Q2) via u(x)*g in L((k+3)*O - iota(Q1) - iota(Q2))
    _, v_neg = _poly_divmod(gf, _poly_add(gf, v, h), u)
    deg_pole = k + 3
    raw_basis: list[tuple[list[int], list[int]]] = []
    for i in range(deg_pole // 2 + 1):
        raw_basis.append(([0] * i + [1], []))
    for j in range((deg_pole - 5) // 2 + 1):
        raw_basis.append(([], [0] * j + [1]))
    require(len(raw_basis) == k + 2, f"Expected {k+2} functions in L(({deg_pole})O)")

    Cmat = [[0] * len(raw_basis) for _ in range(2)]
    for col, (A_p, B_p) in enumerate(raw_basis):
        _, rem = _poly_divmod(gf, _poly_add(gf, A_p, _poly_mul(gf, B_p, v_neg)), u)
        Cmat[0][col] = rem[0] if len(rem) > 0 else 0
        Cmat[1][col] = rem[1] if len(rem) > 1 else 0
    ns = gf.nullspace(Cmat)
    require(len(ns) == k, f"Expected dim L(G) = {k}, got {len(ns)}")

    eval_raw = [[0] * len(raw_basis) for _ in range(n_target)]
    for idx, (x, y) in enumerate(pts16):
        inv_ux = gf.inv(_poly_eval(gf, u, x))
        for col, (A_p, B_p) in enumerate(raw_basis):
            val = gf.add(_poly_eval(gf, A_p, x), gf.mul(_poly_eval(gf, B_p, x), y))
            eval_raw[idx][col] = gf.mul(val, inv_ux)

    Gmat = [[0] * n_target for _ in range(k)]
    for r in range(k):
        for idx in range(n_target):
            acc = 0
            for col in range(len(raw_basis)):
                if ns[r][col]:
                    acc = gf.add(acc, gf.mul(ns[r][col], eval_raw[idx][col]))
            Gmat[r][idx] = acc

    eqs = [[gf.mul(Gmat[a][j], gf.conj(Gmat[b][j])) for j in range(n_target)] for a in range(k) for b in range(k)]
    w_ns = gf.nullspace(eqs)
    require(len(w_ns) == 1, f"Expected unique weight ray, got dim {len(w_ns)}")
    w0_inv = gf.inv(w_ns[0][0])
    w = [gf.mul(x, w0_inv) for x in w_ns[0]]
    require(all(x in f16_set and x != 0 for x in w), "Weights must lie in F_16*")

    root17: dict[int, int] = {}
    for cand in range(1, gf.Q):
        val = gf.pow(cand, gf.q + 1)
        if val not in root17:
            root17[val] = cand
    v_scale = [root17[wj] for wj in w]

    Hcode = [[gf.mul(Gmat[r][j], v_scale[j]) for j in range(n_target)] for r in range(k)]
    A = gf.rref_systematic(Hcode)

    meta = {
        "curve_genus": 2,
        "curve_h_coeffs": list(h),
        "curve_f_coeffs": list(f),
        "curve_equation": (
            f"y^2 + (x^2 + x + {h[0]})y = "
            f"{f[5]}x^5 + {f[4]}x^4 + {f[3]}x^3 + {f[2]}x^2 + {f[1]}x + {f[0]} over F_16"
        ),
        "N1_F16_points": n1,
        "N2_F256_points": n2,
        "rational_weierstrass_points_w": w_weierstrass,
        "jacobian_F16_order": jac_f16,
        "L_minus_1_im_size": im_expected,
        "bad_locus_size": len(bad_set),
        "free_defect_margin": free_formula,
        "mumford_divisor_u": list(u),
        "mumford_divisor_v": list(v),
        "evaluation_points_count": n_target,
        "weights_in_F16_star": w,
        "column_scalers_v": v_scale,
    }
    return A, meta


def build_eqr18_baseline(gf: FiniteField) -> tuple[list[list[int]], dict[str, Any]]:
    """Construct exact EQR_18 Hermitian self-dual MDS [18, 9, 10]_{p^2} via E = H + sqrt(17)*I_18."""
    p = gf.p
    require(p in (5, 7) and gf.e == 2, "EQR_18 builder targets GF(25) and GF(49)")
    qr17 = {(x * x) % 17 for x in range(1, 17)}
    H = [[0] * 18 for _ in range(18)]
    for j in range(1, 18):
        H[0][j] = 1
        H[j][0] = 1
    for i in range(17):
        for j in range(17):
            if i != j:
                H[i + 1][j + 1] = 1 if ((j - i) % 17) in qr17 else (p - 1)
    target17 = 17 % p
    s_elem = -1
    for cand in range(gf.Q):
        if gf.mul(cand, cand) == target17 and gf.conj(cand) == gf.sub(0, cand):
            s_elem = cand
            break
    require(s_elem >= 0, f"No anti-invariant sqrt(17) found in GF({gf.Q})")
    E = [[gf.add(H[i][j], s_elem if i == j else 0) for j in range(18)] for i in range(18)]
    # RREF E to obtain 9 x 18 systematic [I_9 | A]
    M = [row[:] for row in E]
    r = 0
    for c in range(18):
        piv = -1
        for i in range(r, 18):
            if M[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = gf.inv(M[r][c])
        M[r] = [gf.mul(x, iv) for x in M[r]]
        for i in range(18):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                for j in range(c, 18):
                    M[i][j] = gf.sub(M[i][j], gf.mul(fac, M[r][j]))
        r += 1
    require(r == 9, f"Expected rank 9 for EQR_18, got {r}")
    for i in range(9):
        for j in range(9):
            require(M[i][j] == (1 if i == j else 0), "Left 9x9 of EQR_18 not identity")
    A = [M[i][9:] for i in range(9)]
    return A, {
        "construction": "Paley-bordered EQR_18 unnormalized projector E = H + sqrt(17)*I_18 (E^2 = 2*sqrt(17)*E; normalized projector is E/(2*sqrt(17)))",
        "anti_invariant_sqrt17": s_elem,
        "exhibited_symmetry_subgroup_order": 2448,
        "exhibited_symmetry_subgroup_note": "PSL(2, 17) automorphism group of EQR_18 (order 2448)",
    }


def build_bispec_20_11_baseline() -> tuple[list[list[int]], dict[str, Any]]:
    """Construct exact bi-spectral 2xC_5 conjugate-block [20, 10, 11]_{121} matrix."""
    c1 = [70, 77, 24, 3, 114]
    c2 = [82, 58, 28, 47, 24]
    c3 = [82, 42, 79, 117, 51]
    c4 = [70, 63, 81, 67, 18]

    def circ(row0: list[int]) -> list[list[int]]:
        m = len(row0)
        return [[row0[(j - i) % m] for j in range(m)] for i in range(m)]

    B1, B2, B3, B4 = circ(c1), circ(c2), circ(c3), circ(c4)
    A = [B1[i] + B2[i] for i in range(5)] + [B3[i] + B4[i] for i in range(5)]
    return A, {
        "construction": "Bi-spectral 2xC_5 conjugate-block Hermitian unitary over GF(121)",
        "block_first_rows": {"C1": c1, "C2": c2, "C3": c3, "C4": c4},
        "exhibited_symmetry_subgroup_order": 5,
        "exhibited_symmetry_subgroup_note": "Exhibited simultaneous C_5 block-circulant shift subgroup (order 5)",
    }


# ==================== C1 / C2 Compilation & Execution ====================


def compile_engines(build_dir: Path) -> tuple[Path, Path]:
    build_dir.mkdir(parents=True, exist_ok=True)
    c1_bin = build_dir / "oqp35_ame_phase2_verify_c1"
    c2_bin = build_dir / "oqp35_ame_phase2_verify_c2"
    for src, dst in ((C1_SRC, c1_bin), (C2_SRC, c2_bin)):
        cmd = ["gcc", *STRICT_CFLAGS, str(src), "-o", str(dst)]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        require(res.returncode == 0, f"Failed to compile {src.name}:\n{res.stderr}")
    return c1_bin, c2_bin


def write_spec_mds(path: Path, p: int, e: int, mod_poly: list[int], k: int, A: list[list[int]]) -> None:
    lines = [
        f"p {p}",
        f"e {e}",
        "poly " + " ".join(str(c) for c in mod_poly),
        f"k {k}",
        "A",
    ]
    for row in A:
        lines.append(" ".join(str(x) for x in row))
    text = "\n".join(lines) + "\n"
    path.write_text(text, encoding="utf-8", newline="\n")


def run_engine_mds(engine_bin: Path, spec_path: Path, threads: int) -> dict[str, Any]:
    cmd = [str(engine_bin), "--spec", str(spec_path), "--threads", str(threads)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    require(
        res.returncode == 0,
        f"{engine_bin.name} failed (rc={res.returncode}):\nstdout={res.stdout}\nstderr={res.stderr}",
    )
    out = json.loads(res.stdout.strip())
    require(out.get("status") == "PASS", f"{engine_bin.name} did not return PASS: {out}")
    return out


def certify_matrix_record(
    rec_id: str,
    p: int,
    e: int,
    mod_poly: list[int],
    k: int,
    A: list[list[int]],
    c1_bin: Path,
    c2_bin: Path,
    threads: int,
    work_dir: Path,
) -> dict[str, Any]:
    gf = FiniteField(p, e, mod_poly)
    py_cert = verify_python_hermitian_and_symplectic(gf, A)
    spec_path = work_dir / f"{rec_id}.spec"
    write_spec_mds(spec_path, p, e, mod_poly, k, A)
    c1_out = run_engine_mds(c1_bin, spec_path, threads)
    c2_out = run_engine_mds(c2_bin, spec_path, threads)

    n = 2 * k
    expect_minors = math.comb(n, k)
    expect_proj = math.comb(n - 1, k - 1)
    require(c1_out["minors_checked"] == expect_minors and c1_out["minor_failures"] == 0, f"C1 minor mismatch on {rec_id}")
    require(c1_out["projected_minors_checked"] == expect_proj and c1_out["projected_minor_failures"] == 0, f"C1 proj mismatch on {rec_id}")
    require(c2_out["subminors_checked"] == expect_minors - 1 and c2_out["subminor_failures"] == 0, f"C2 subminor mismatch on {rec_id}")
    require(c2_out["projected_minors_checked"] == expect_proj and c2_out["projected_minor_failures"] == 0, f"C2 proj mismatch on {rec_id}")

    return {
        "matrix_sha256": sha256_canonical({"p": p, "e": e, "mod_poly": mod_poly, "k": k, "A": A}),
        "python": py_cert,
        "c1": c1_out,
        "c2": c2_out,
    }


def rebuild_ag_matrix_from_record(w: dict[str, Any]) -> tuple[list[list[int]], dict[str, Any]]:
    gf = FiniteField(w["p"], w["e"], w["mod_poly"])
    ag = w.get("algebraic_geometry")
    require(isinstance(ag, dict), f"Witness {w.get('id')} missing algebraic_geometry object")
    genus = ag.get("curve_genus")
    require(_is_exact_int(genus), f"Witness {w.get('id')} curve_genus must be exact int")
    if genus == 1:
        c0 = ag.get("curve_c0")
        dq = ag.get("divisor_Q")
        require(_is_exact_int(c0), f"Witness {w.get('id')} curve_c0 must be exact int")
        require(
            isinstance(dq, list) and len(dq) == 2 and _is_exact_int(dq[0]) and _is_exact_int(dq[1]),
            f"Witness {w.get('id')} divisor_Q must be [int, int]",
        )
        qx, qy = dq[0], dq[1]
        return build_elliptic_witness(gf, c0, w["n"], (qx, qy))
    if genus == 2:
        for key in ("curve_h_coeffs", "curve_f_coeffs", "mumford_divisor_u", "mumford_divisor_v"):
            seq = ag.get(key)
            require(
                isinstance(seq, list) and all(_is_exact_int(x) for x in seq),
                f"Witness {w.get('id')} {key} must be a list of exact ints",
            )
        return build_genus2_witness(
            gf,
            ag["curve_h_coeffs"],
            ag["curve_f_coeffs"],
            w["n"],
            ag["mumford_divisor_u"],
            ag["mumford_divisor_v"],
        )
    raise RuntimeError(f"Unsupported curve genus {genus}")


# ==================== Generate & Replay Drivers ====================


def run_generate(threads: int) -> None:
    pin = strict_load_json(DATA_DIR / "prior_art_pin.json")
    require(len(pin["phase2_unresolved_in_pinned_sources_targets"]) == 7, "Expected 7 Phase 2 targets in prior_art_pin.json")

    with tempfile.TemporaryDirectory(prefix="oqp35_p2_gen_") as td:
        td_path = Path(td)
        c1_bin, c2_bin = compile_engines(td_path / "bins")

        gf256 = FiniteField(2, 8, [1, 0, 1, 1, 1, 0, 0, 0, 1])

        # Build all 4 parent AG Hermitian self-dual MDS codes resolving 7 universally open cells
        witness_specs = [
            (
                "AME_22_16_elliptic_g1",
                "elliptic_g1",
                22,
                [(22, 16)],
                "AME(21, 16) projection cross-checks Phase 1 (not counted as a new Phase 2 cell)",
                build_elliptic_witness(gf256, 10, 22, (0, 196)),
            ),
            (
                "AME_24_16_elliptic_g1",
                "elliptic_g1",
                24,
                [(24, 16), (23, 16)],
                "Party-0 projection resolves universally open AME(23, 16) = [[23, 0, 12]]_16",
                build_elliptic_witness(gf256, 10, 24, (0, 196)),
            ),
            (
                "AME_26_16_genus2_hyperelliptic",
                "genus2_hyperelliptic",
                26,
                [(26, 16), (25, 16)],
                "Party-0 projection resolves universally open AME(25, 16) = [[25, 0, 13]]_16",
                build_genus2_witness(gf256, [10, 1, 1], [215, 1, 153, 11, 10, 1], 26, [220, 78, 1], [90, 16]),
            ),
            (
                "AME_28_16_genus2_hyperelliptic",
                "genus2_hyperelliptic",
                28,
                [(28, 16), (27, 16)],
                "Party-0 projection resolves universally open AME(27, 16) = [[27, 0, 14]]_16",
                build_genus2_witness(gf256, [10, 1, 1], [1, 220, 0, 0, 0, 215], 28, [147, 153, 1], [14, 193]),
            ),
        ]

        witnesses: list[dict[str, Any]] = []
        for wid, family, n, new_cells, proj_note, (A, ag_meta) in witness_specs:
            k = n // 2
            cert = certify_matrix_record(wid, 2, 8, [1, 0, 1, 1, 1, 0, 0, 0, 1], k, A, c1_bin, c2_bin, threads, td_path)
            witnesses.append(
                {
                    "id": wid,
                    "tier": "tier1_universally_open",
                    "family": family,
                    "p": 2,
                    "e": 8,
                    "mod_poly": [1, 0, 1, 1, 1, 0, 0, 0, 1],
                    "field_order": 256,
                    "q": 16,
                    "n": n,
                    "k": k,
                    "d_code": k + 1,
                    "projected_n": n - 1,
                    "projected_d_quantum": k,
                    "newly_resolved_cells": [{"n": cn, "d": cd} for cn, cd in new_cells],
                    "projection_note": proj_note,
                    "algebraic_geometry": ag_meta,
                    "A": A,
                    "certification": cert,
                }
            )
            print(
                f"CERTIFIED {wid}: [{n},{k},{k+1}]_256 "
                f"(C1={cert['c1']['minors_checked']} minors, C2={cert['c2']['subminors_checked']} subminors, "
                f"proj={cert['c1']['projected_minors_checked']})"
            )

        certs_doc = {
            "schema_version": 1,
            "problem": "IQOQI OQP #35 Phase 2 — Algebraic-Geometry Hermitian Self-Dual MDS / Even-Characteristic AME Witnesses",
            "strict_cflags": STRICT_CFLAGS,
            "newly_resolved_universally_open_cells": [
                {"n": cn, "d": cd, "code_params": f"[[{cn},0,{cn // 2 + 1}]]_{cd}"}
                for cn, cd in EXPECTED_NEWLY_RESOLVED_CELLS
            ],
            "theorem_summary": {
                "genus1_elliptic_bound_q16": 24,
                "elliptic_hasse_weil_N1_q16": 25,
                "genus2_defect_identity": "|im(1 - phi)| - |bad| = ((2q + 1 - N_1)^2 + w - 1) / 2",
                "genus2_certified_beyond_elliptic_barrier": [25, 26, 27, 28],
            },
            "mds_witnesses": witnesses,
        }
        atomic_write_json(DATA_DIR / "ame_phase2_certificates.json", certs_doc)

        # Build and certify 3 independent odd-characteristic parameter reproductions
        gf25 = FiniteField(5, 2, [2, 4, 1])
        gf49 = FiniteField(7, 2, [3, 6, 1])
        A_eqr25, meta_eqr25 = build_eqr18_baseline(gf25)
        A_eqr49, meta_eqr49 = build_eqr18_baseline(gf49)
        A_bs121, meta_bs121 = build_bispec_20_11_baseline()

        baseline_specs = [
            (
                "BASELINE_EQR18_F25_AME_18_5",
                "Reproduces Grassl's Huber-Wyderka N=18, 17 > 2q=10 entries via closed-form EQR_18 over GF(25)",
                5,
                2,
                [2, 4, 1],
                9,
                A_eqr25,
                meta_eqr25,
            ),
            (
                "BASELINE_EQR18_F49_AME_18_7",
                "Reproduces Grassl's Huber-Wyderka N=18, 17 > 2q=14 entries via closed-form EQR_18 over GF(49)",
                7,
                2,
                [3, 6, 1],
                9,
                A_eqr49,
                meta_eqr49,
            ),
            (
                "BASELINE_BISPEC_F121_AME_20_11",
                "Reproduces AME(20, 11) and AME(19, 11) in odd characteristic p=11 via bi-spectral 2xC_5 unitary",
                11,
                2,
                [2, 7, 1],
                10,
                A_bs121,
                meta_bs121,
            ),
        ]

        baselines: list[dict[str, Any]] = []
        for bid, desc, p, e, mpoly, k, A, bmeta in baseline_specs:
            cert = certify_matrix_record(bid, p, e, mpoly, k, A, c1_bin, c2_bin, threads, td_path)
            baselines.append(
                {
                    "id": bid,
                    "classification": "parameter_reproduction",
                    "description": desc,
                    "p": p,
                    "e": e,
                    "mod_poly": mpoly,
                    "field_order": p**e,
                    "q": p ** (e // 2),
                    "n": 2 * k,
                    "k": k,
                    "projected_n": 2 * k - 1,
                    "construction_metadata": bmeta,
                    "A": A,
                    "certification": cert,
                }
            )
            print(
                f"CERTIFIED BASELINE {bid}: [{2*k},{k},{k+1}]_{p**e} "
                f"(C1={cert['c1']['minors_checked']} minors, C2={cert['c2']['subminors_checked']} subminors)"
            )

        base_doc = {
            "schema_version": 1,
            "note": "All entries below are parameter_reproduction checks validating odd-characteristic field paths (p=5, 7, 11) and reproducing known N > 2q / N <= 2q entries; none are claimed as new open-cell resolutions.",
            "strict_cflags": STRICT_CFLAGS,
            "baselines": baselines,
        }
        atomic_write_json(DATA_DIR / "baseline_checks.json", base_doc)
        print("GENERATE PASS")


def run_replay(threads: int) -> None:
    pin = strict_load_json(DATA_DIR / "prior_art_pin.json")
    certs = strict_load_json(DATA_DIR / "ame_phase2_certificates.json")
    base_doc = strict_load_json(DATA_DIR / "baseline_checks.json")

    require(isinstance(pin, dict) and isinstance(certs, dict) and isinstance(base_doc, dict), "Top-level JSON must be objects")
    require(strict_type_eq(certs.get("schema_version"), 1), "certs schema_version must be exact int 1")
    require(strict_type_eq(base_doc.get("schema_version"), 1), "baselines schema_version must be exact int 1")
    require(strict_type_eq(pin.get("schema_version"), 1), "pin schema_version must be exact int 1")
    require(strict_type_eq(certs.get("strict_cflags"), STRICT_CFLAGS), "certs strict_cflags mismatch")
    require(strict_type_eq(base_doc.get("strict_cflags"), STRICT_CFLAGS), "baselines strict_cflags mismatch")
    expected_theorem_summary = {
        "genus1_elliptic_bound_q16": 24,
        "elliptic_hasse_weil_N1_q16": 25,
        "genus2_defect_identity": "|im(1 - phi)| - |bad| = ((2q + 1 - N_1)^2 + w - 1) / 2",
        "genus2_certified_beyond_elliptic_barrier": [25, 26, 27, 28],
    }
    require(
        strict_type_eq(certs.get("theorem_summary"), expected_theorem_summary),
        "theorem_summary mismatch",
    )

    # 1. Exact portfolio completeness checks (reject deletion, duplication, substitution, type coercion)
    witnesses = certs.get("mds_witnesses")
    require(isinstance(witnesses, list), "mds_witnesses missing or invalid")
    actual_wids = [w.get("id") for w in witnesses if isinstance(w, dict)]
    require(
        len(witnesses) == len(EXPECTED_WITNESS_IDS)
        and len(actual_wids) == len(EXPECTED_WITNESS_IDS)
        and len(set(actual_wids)) == len(EXPECTED_WITNESS_IDS)
        and strict_type_eq(actual_wids, EXPECTED_WITNESS_IDS),
        f"mds_witnesses portfolio mismatch: expected {EXPECTED_WITNESS_IDS}, got {actual_wids}",
    )

    # Validate per-witness parameter specs and bind each resolved cell directly to its proving witness
    derived_cells: list[tuple[int, int]] = []
    for w in witnesses:
        wid = w["id"]
        spec = EXPECTED_WITNESS_SPECS[wid]
        for field in (
            "family",
            "p",
            "e",
            "mod_poly",
            "field_order",
            "q",
            "n",
            "k",
            "d_code",
            "projected_n",
            "projected_d_quantum",
            "newly_resolved_cells",
        ):
            require(
                strict_type_eq(w.get(field), spec[field]),
                f"Witness {wid} parameter/cell mismatch on field {field!r}",
            )
        for cell_obj in w["newly_resolved_cells"]:
            cn = cell_obj["n"]
            cd = cell_obj["d"]
            require(_is_exact_int(cn) and _is_exact_int(cd), f"Non-integer cell in {wid}")
            require(cd == w["q"] and cn in (w["n"], w["projected_n"]), f"Unbound cell {cell_obj} on {wid}")
            derived_cells.append((cn, cd))

    resolved_cells = sorted(derived_cells)
    require(
        strict_type_eq(resolved_cells, EXPECTED_NEWLY_RESOLVED_CELLS),
        f"newly_resolved_cells mismatch: expected {EXPECTED_NEWLY_RESOLVED_CELLS}, got {resolved_cells}",
    )
    expected_summary_cells = [
        {"n": cn, "d": cd, "code_params": f"[[{cn},0,{cn // 2 + 1}]]_{cd}"}
        for cn, cd in EXPECTED_NEWLY_RESOLVED_CELLS
    ]
    require(
        strict_type_eq(certs.get("newly_resolved_universally_open_cells"), expected_summary_cells),
        "Top-level newly_resolved_universally_open_cells mismatch against verified witness records",
    )

    # Verify prior_art_pin.json target matrix is internally consistent AND derived from table/mizopl data
    huber_entries = pin["huber_wyderka_table"]["entries"]
    require(isinstance(huber_entries, list), "Bad Huber-Wyderka entries list")
    huber_lookup: dict[tuple[int, int], Any] = {}
    for e in huber_entries:
        require(isinstance(e, dict) and _is_exact_int(e.get("n")) and _is_exact_int(e.get("D")), "Bad Huber-Wyderka entry")
        huber_lookup[(e["n"], e["D"])] = e.get("exists")
    mizopl_cells = set()
    for c in pin["github_concurrent_prior_art"]["positive_cells_covered"]:
        require(isinstance(c, dict) and _is_exact_int(c.get("n")) and _is_exact_int(c.get("d")), "Bad mizopl cell entry")
        mizopl_cells.add((c["n"], c["d"]))

    targets = pin.get("phase2_unresolved_in_pinned_sources_targets")
    require(isinstance(targets, list) and len(targets) == len(EXPECTED_NEWLY_RESOLVED_CELLS), "Target matrix length mismatch")
    pin_open: set[tuple[int, int]] = set()
    for t in targets:
        require(isinstance(t, dict) and _is_exact_int(t.get("n")) and _is_exact_int(t.get("q")), "Bad target entry")
        tn, tq = t["n"], t["q"]
        hw_raw = huber_lookup.get((tn, tq))
        expected_hw_status = (
            "absent_from_table"
            if hw_raw is None
            else ("explicitly_unresolved" if hw_raw == "Unknown" else f"resolved_in_table:{hw_raw}")
        )
        expected_resolved_hw = hw_raw is not None and hw_raw != "Unknown"
        require(strict_type_eq(t.get("huber_wyderka_status"), expected_hw_status), f"Contradictory huber_wyderka_status at ({tn},{tq})")
        require(strict_type_eq(t.get("resolved_in_huber_wyderka"), expected_resolved_hw), f"Contradictory resolved_in_huber_wyderka at ({tn},{tq})")
        for bkey in (
            "resolved_in_huber_wyderka",
            "in_grassl_rotteler_1502_05267",
            "in_hontarenko_zyczkowski_2609_11796",
            "in_pandya_2611_17216_or_2612_00509",
            "in_mizopl_github_repo",
            "in_phase1_oqp35_note",
            "unresolved_in_pinned_sources",
        ):
            require(isinstance(t.get(bkey), bool), f"Target field {bkey!r} must be bool at ({tn},{tq})")
        require(strict_type_eq(t["in_mizopl_github_repo"], (tn, tq) in mizopl_cells), f"Contradictory mizopl flag at ({tn},{tq})")
        recomputed_unresolved = (
            (not t["resolved_in_huber_wyderka"])
            and (not t["in_grassl_rotteler_1502_05267"])
            and (not t["in_hontarenko_zyczkowski_2609_11796"])
            and (not t["in_pandya_2611_17216_or_2612_00509"])
            and (not t["in_mizopl_github_repo"])
            and (not t["in_phase1_oqp35_note"])
        )
        require(
            strict_type_eq(t["unresolved_in_pinned_sources"], recomputed_unresolved),
            f"Contradictory unresolved_in_pinned_sources aggregate at ({tn},{tq})",
        )
        if recomputed_unresolved:
            pin_open.add((tn, tq))

    for cell in resolved_cells:
        require(cell in pin_open, f"Cell {cell} not confirmed unresolved in prior_art_pin.json")
        require(cell not in mizopl_cells, f"Cell {cell} unexpectedly overlaps mizopl")

    baselines = base_doc.get("baselines")
    require(isinstance(baselines, list), "baselines missing or invalid")
    actual_bids = [b.get("id") for b in baselines if isinstance(b, dict)]
    require(
        len(baselines) == len(EXPECTED_BASELINE_IDS)
        and len(actual_bids) == len(EXPECTED_BASELINE_IDS)
        and len(set(actual_bids)) == len(EXPECTED_BASELINE_IDS)
        and strict_type_eq(actual_bids, EXPECTED_BASELINE_IDS),
        f"baselines portfolio mismatch: expected {EXPECTED_BASELINE_IDS}, got {actual_bids}",
    )

    # 2. Re-derive every AG witness from curve+divisor equations before launching C1/C2 engines
    for w in witnesses:
        rebuilt_A, rebuilt_meta = rebuild_ag_matrix_from_record(w)
        require(strict_type_eq(rebuilt_A, w.get("A")), f"Algebraic-geometry provenance mismatch on {w['id']}: rebuilt A != committed A")
        require(
            strict_type_eq(rebuilt_meta, w.get("algebraic_geometry")),
            f"Algebraic-geometry metadata mismatch on {w['id']}",
        )

    with tempfile.TemporaryDirectory(prefix="oqp35_p2_rep_") as td:
        td_path = Path(td)
        c1_bin, c2_bin = compile_engines(td_path / "bins")

        # 3. Re-certify every AG witness with Python + C1 + C2
        for w in witnesses:
            fresh = certify_matrix_record(
                w["id"], w["p"], w["e"], w["mod_poly"], w["k"], w["A"], c1_bin, c2_bin, threads, td_path
            )
            require(
                strict_type_eq(fresh, w.get("certification")),
                f"Certification digest/metrics mismatch on {w['id']}",
            )
            print(
                f"REPLAY OK {w['id']}: AG provenance exact, C1={fresh['c1']['minors_checked']}, "
                f"C2={fresh['c2']['subminors_checked']}, proj={fresh['c1']['projected_minors_checked']}"
            )

        # 3. Re-derive & re-certify every baseline parameter reproduction
        baseline_builders = {
            "BASELINE_EQR18_F25_AME_18_5": lambda: build_eqr18_baseline(FiniteField(5, 2, [2, 4, 1])),
            "BASELINE_EQR18_F49_AME_18_7": lambda: build_eqr18_baseline(FiniteField(7, 2, [3, 6, 1])),
            "BASELINE_BISPEC_F121_AME_20_11": build_bispec_20_11_baseline,
        }
        for b in baselines:
            bid = b["id"]
            bspec = EXPECTED_BASELINE_SPECS[bid]
            require(
                strict_type_eq(b.get("classification"), "parameter_reproduction"),
                f"Baseline {bid} must be labeled parameter_reproduction",
            )
            for field in ("p", "e", "mod_poly", "field_order", "q", "n", "k", "projected_n"):
                require(
                    strict_type_eq(b.get(field), bspec[field]),
                    f"Baseline {bid} parameter mismatch on field {field!r}",
                )
            exp_A, exp_meta = baseline_builders[bid]()
            require(strict_type_eq(exp_A, b.get("A")), f"Baseline {bid} matrix A mismatch")
            require(strict_type_eq(exp_meta, b.get("construction_metadata")), f"Baseline {bid} construction_metadata mismatch")
            fresh = certify_matrix_record(
                bid, b["p"], b["e"], b["mod_poly"], b["k"], b["A"], c1_bin, c2_bin, threads, td_path
            )
            require(
                strict_type_eq(fresh, b.get("certification")),
                f"Baseline certification mismatch on {bid}",
            )
            print(
                f"REPLAY OK {bid} (parameter_reproduction): "
                f"C1={fresh['c1']['minors_checked']}, C2={fresh['c2']['subminors_checked']}"
            )

    print("REPLAY PASS")


def main() -> int:
    parser = argparse.ArgumentParser(description="Phase 2 dual-engine certifier and replay runner for IQOQI OQP #35.")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--generate", action="store_true", help="Generate and certify all Phase 2 JSON artifacts.")
    mode.add_argument("--replay", action="store_true", help="Replay and re-certify all committed Phase 2 artifacts.")
    parser.add_argument("--threads", type=int, default=4, help="Worker threads for C1/C2 engines (1..24).")
    args = parser.parse_args()
    require(1 <= args.threads <= 24, f"--threads must be in 1..24, got {args.threads}")
    if args.generate:
        run_generate(args.threads)
    else:
        run_replay(args.threads)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
