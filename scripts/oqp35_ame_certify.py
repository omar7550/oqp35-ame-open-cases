#!/usr/bin/env python3
"""Dual-engine exact certifier and deterministic replay runner for IQOQI OQP #35 AME witnesses.

Compiles and runs two algorithmically independent C11 + UBSan certification engines
(scripts/oqp35_ame_verify_c1.c and scripts/oqp35_ame_verify_c2.c) alongside pure-Python
independent algebraic verification for:
  1. Tier-1 universally open AME resolutions:
     - AME(21, 16) pure stabilizer / F_16-graph state [[21, 0, 11]]_16
     - AME(19, 2q) for all odd prime powers q >= 131 (concrete certified instance AME(19, 262))
     - AME(21, 2q) for all odd prime powers q >= 257 (concrete certified instance AME(21, 514))
     - AME(23, 2q) for all odd prime powers q >= 131 (concrete certified instance AME(23, 262))
  2. Tier-2 Huber-Wyderka / published-arXiv open pure F_q-graph states with concurrent
     GitHub certificates (explicitly cross-referenced against mizopl/clss-quantum-ame-mds):
     - AME(15, 8) [[15, 0, 8]]_8
     - AME(17, 8) [[17, 0, 9]]_8
     - AME(19, 16) [[19, 0, 10]]_16
  3. Published baseline reproductions (Bevins-Bidav 2608.05781, Hontarenko-Zyczkowski 2609.11796,
     Grassl-Rotteler 1502.05267).
  4. Exhaustive structural obstructions recorded during search.

Supports:
  --generate : Construct all witnesses, certify with Python + C1 + C2, write data/oqp35_ame/*.json.
  --replay   : Read committed data/oqp35_ame/*.json and re-certify every witness from scratch
               with Python + C1 + C2, verifying exact match of all metrics and SHA-256 digests.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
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
DATA_DIR = REPO_ROOT / "data" / "oqp35_ame"
C1_SRC = SCRIPTS_DIR / "oqp35_ame_verify_c1.c"
C2_SRC = SCRIPTS_DIR / "oqp35_ame_verify_c2.c"

STRICT_CFLAGS = [
    "-std=c11",
    "-O3",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-DNDEBUG",
    "-fsanitize=undefined",
    "-fno-sanitize-recover=all",
    "-pthread",
]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _no_dup_object_pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _reject_non_finite_constant(val: str) -> Any:
    raise ValueError(f"Non-finite JSON constant forbidden: {val!r}")


def strict_load_json(path: Path) -> Any:
    if path.is_symlink():
        raise ValueError(f"Refusing to read symlink: {path}")
    raw = path.read_bytes()
    if b"\r" in raw:
        raise ValueError(f"CRLF line endings forbidden in {path.name}")
    text = raw.decode("utf-8")
    return json.loads(
        text,
        object_pairs_hook=_no_dup_object_pairs_hook,
        parse_constant=_reject_non_finite_constant,
    )


def atomic_write_json(path: Path, obj: Any) -> None:
    payload = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    require("\r" not in payload, f"CRLF forbidden in output {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    for anc in (path.parent, path):
        if anc.is_symlink():
            raise RuntimeError(f"Refusing to write through symlink: {anc}")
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


# ==================== Pure-Python finite-field & algebraic verification ====================


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def poly_mod_mul_py(a: list[int], b: list[int], mod_poly: list[int], p: int) -> list[int]:
    e = len(mod_poly) - 1
    tmp = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y == 0:
                continue
            tmp[i + j] = (tmp[i + j] + x * y) % p
    for i in range(len(tmp) - 1, e - 1, -1):
        c = tmp[i]
        if c == 0:
            continue
        for j in range(e + 1):
            tmp[i - e + j] = (tmp[i - e + j] - c * mod_poly[j]) % p
    res = tmp[:e]
    while len(res) < e:
        res.append(0)
    return res


def py_unpack(val: int, p: int, e: int) -> list[int]:
    out = [0] * e
    v = val
    for i in range(e):
        out[i] = v % p
        v //= p
    return out


def py_pack(coeffs: list[int], p: int) -> int:
    v = 0
    for c in reversed(coeffs):
        v = v * p + c
    return v


def py_field_add(a: int, b: int, p: int, e: int) -> int:
    if p == 2:
        return a ^ b
    ca = py_unpack(a, p, e)
    cb = py_unpack(b, p, e)
    return py_pack([(ca[i] + cb[i]) % p for i in range(e)], p)


def py_field_mul(a: int, b: int, p: int, e: int, mod_poly: list[int]) -> int:
    if a == 0 or b == 0:
        return 0
    return py_pack(poly_mod_mul_py(py_unpack(a, p, e), py_unpack(b, p, e), mod_poly, p), p)


def py_field_pow(a: int, exp: int, p: int, e: int, mod_poly: list[int]) -> int:
    res = 1
    base = a
    k = exp
    while k > 0:
        if k & 1:
            res = py_field_mul(res, base, p, e, mod_poly)
        k >>= 1
        if k > 0:
            base = py_field_mul(base, base, p, e, mod_poly)
    return res


def py_check_irreducible(mod_poly: list[int], p: int) -> bool:
    e = len(mod_poly) - 1
    if not is_prime(p) or e < 1 or mod_poly[e] != 1:
        return False
    if e == 1:
        return True
    # Check gcd(x^(p^d) - x, f) == 1 for all proper divisors d | e, and x^(p^e) == x mod f
    x_poly = [0, 1] + [0] * (e - 2)
    cur = x_poly[:]
    for step in range(1, e + 1):
        # raise cur to p-th power mod f
        res = [1] + [0] * (e - 1)
        base = cur[:]
        rem = p
        while rem > 0:
            if rem & 1:
                res = poly_mod_mul_py(res, base, mod_poly, p)
            rem >>= 1
            if rem > 0:
                base = poly_mod_mul_py(base, base, mod_poly, p)
        cur = res
        if step < e and e % step == 0:
            diff = cur[:]
            diff[1] = (diff[1] - 1) % p
            if all(c == 0 for c in diff):
                return False
            # poly gcd over F_p
            a = mod_poly[:]
            b = diff[:]
            while len(b) > 1 and b[-1] == 0:
                b.pop()
            while not (len(b) == 1 and b[0] == 0):
                inv_lb = pow(b[-1], p - 2, p)
                while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
                    shift = len(a) - len(b)
                    fac = (a[-1] * inv_lb) % p
                    for j, bj in enumerate(b):
                        a[shift + j] = (a[shift + j] - fac * bj) % p
                    while len(a) > 1 and a[-1] == 0:
                        a.pop()
                a, b = b, a
            if len(a) > 1:
                return False
    return cur == x_poly


def py_verify_mds_structure(p: int, e: int, mod_poly: list[int], k: int, A: list[list[int]]) -> dict[str, Any]:
    require(e % 2 == 0 and e >= 2, "MDS field degree must be even")
    require(py_check_irreducible(mod_poly, p), "Modulus polynomial is not irreducible")
    order = p**e
    q = p ** (e // 2)
    require(len(A) == k and all(len(row) == k for row in A), "Matrix A shape mismatch")
    for r in range(k):
        for c in range(k):
            require(0 <= A[r][c] < order, f"A[{r}][{c}] out of field range")
    neg_one = (p - 1) % p
    conj_cache: dict[int, int] = {}
    for row in A:
        for val in row:
            if val not in conj_cache:
                conj_cache[val] = py_field_pow(val, q, p, e, mod_poly)
    for r in range(k):
        for s in range(k):
            acc = 0
            for j in range(k):
                prod = py_field_mul(A[r][j], conj_cache[A[s][j]], p, e, mod_poly)
                acc = py_field_add(acc, prod, p, e)
            want = neg_one if r == s else 0
            require(acc == want, f"Pure-Python A A^dagger = -I failed at ({r},{s})")
    return {
        "python_irreducible": True,
        "python_unitary_exact": True,
        "field_order": order,
        "q": q,
        "n": 2 * k,
        "k": k,
        "expected_minors": math.comb(2 * k, k),
    }


def py_verify_graph_structure(p: int, e: int, mod_poly: list[int], n: int, Gamma: list[list[int]]) -> dict[str, Any]:
    require(py_check_irreducible(mod_poly, p), "Modulus polynomial is not irreducible")
    q = p**e
    require(len(Gamma) == n and all(len(row) == n for row in Gamma), "Matrix Gamma shape mismatch")
    for r in range(n):
        for c in range(n):
            require(0 <= Gamma[r][c] < q, f"Gamma[{r}][{c}] out of field range")
        if p == 2:
            require(Gamma[r][r] == 0, f"Char-2 graph state must have zero diagonal at {r}")
        for c in range(r + 1, n):
            require(Gamma[r][c] == Gamma[c][r], f"Gamma not symmetric at ({r},{c})")
    return {
        "python_irreducible": True,
        "python_symmetric": True,
        "python_zero_diag": (p == 2),
        "q": q,
        "n": n,
        "m": n // 2,
        "expected_cuts": math.comb(n, n // 2),
    }


def py_verify_iso_structure(N: int, r: int, d_min: int, generators: list[list[int]]) -> dict[str, Any]:
    require(len(generators) == r, "Generator count mismatch")
    mask_n = (1 << N) - 1
    vecs: list[int] = []
    for idx, pair in enumerate(generators):
        require(len(pair) == 2, f"Generator {idx} must be [x, z]")
        x, z = int(pair[0]), int(pair[1])
        require(0 <= x <= mask_n and 0 <= z <= mask_n, f"Generator {idx} bitmask out of range")
        vecs.append(x | (z << N))
    # Verify full F_2 rank
    mat = vecs[:]
    rk = 0
    for col in range(2 * N):
        if rk >= r:
            break
        piv = -1
        for i in range(rk, r):
            if (mat[i] >> col) & 1:
                piv = i
                break
        if piv < 0:
            continue
        mat[rk], mat[piv] = mat[piv], mat[rk]
        for i in range(rk + 1, r):
            if (mat[i] >> col) & 1:
                mat[i] ^= mat[rk]
        rk += 1
    require(rk == r, f"Pure-Python F_2 rank mismatch: got {rk}, expected {r}")
    # Verify pairwise symplectic commutation
    for i in range(r):
        xi, zi = generators[i][0], generators[i][1]
        for j in range(i, r):
            xj, zj = generators[j][0], generators[j][1]
            require(((xi & zj) ^ (zi & xj)).bit_count() % 2 == 0, f"Generators {i},{j} anticommute")
    return {
        "python_full_rank": True,
        "python_isotropic": True,
        "N": N,
        "r": r,
        "K": 1 << (N - r),
        "d_required": d_min,
        "expected_nonzero_words": (1 << r) - 1,
    }


# ==================== Deterministic witness constructors ====================


def build_circulant_graph(g_half: list[int], n: int) -> list[list[int]]:
    require(n % 2 == 1 and len(g_half) == (n - 1) // 2, "Invalid odd circulant half-kernel")
    g = [0] + list(g_half) + list(reversed(g_half))
    return [[g[(j - i) % n] for j in range(n)] for i in range(n)]


def build_hsd_grs_matrix(p: int, n: int) -> tuple[list[int], list[list[int]]]:
    """Closed-form Hermitian self-dual GRS [n, n/2, n/2+1]_{p^2} systematic block A (for prime p >= n)."""
    require(is_prime(p) and n % 2 == 0 and n <= p, "Invalid GRS parameters")
    k = n // 2
    nres = next(a for a in range(2, p) if pow(a, (p - 1) // 2, p) == p - 1)
    mod_poly = [p - nres, 0, 1]

    def add(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
        return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)

    def sub(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
        return ((x[0] - y[0]) % p, (x[1] - y[1]) % p)

    def mul(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
        return ((x[0] * y[0] + x[1] * y[1] * nres) % p, (x[0] * y[1] + x[1] * y[0]) % p)

    def inv(x: tuple[int, int]) -> tuple[int, int]:
        nm = (x[0] * x[0] - nres * x[1] * x[1]) % p
        inm = pow(nm, p - 2, p)
        return ((x[0] * inm) % p, ((-x[1]) * inm) % p)

    norm_map: dict[int, tuple[int, int]] = {}
    for a0 in range(p):
        for a1 in range(p):
            nm = (a0 * a0 - nres * a1 * a1) % p
            if nm and nm not in norm_map:
                norm_map[nm] = (a0, a1)
            if len(norm_map) == p - 1:
                break
        if len(norm_map) == p - 1:
            break
    require(len(norm_map) == p - 1, "Norm surjectivity failed")

    vs: list[tuple[int, int]] = []
    for j in range(n):
        prod = 1
        for i in range(n):
            if i != j:
                prod = (prod * (j - i)) % p
        vs.append(norm_map[pow(prod, p - 2, p)])

    mat = [[mul(vs[j], (pow(j, r, p), 0)) for j in range(n)] for r in range(k)]
    for col in range(k):
        piv = next(r for r in range(col, k) if mat[r][col] != (0, 0))
        mat[col], mat[piv] = mat[piv], mat[col]
        iv = inv(mat[col][col])
        mat[col] = [mul(x, iv) for x in mat[col]]
        for r in range(k):
            if r != col and mat[r][col] != (0, 0):
                fac = mat[r][col]
                mat[r] = [sub(mat[r][c], mul(fac, mat[col][c])) for c in range(n)]
    A = [[mat[r][k + c][0] + mat[r][k + c][1] * p for c in range(k)] for r in range(k)]
    return mod_poly, A


def build_padded_qc18_iso19() -> list[list[int]]:
    """Construct exact (19, 2^12, 10) binary isotropic code by zero-padding quasicyclic [18, 6, 10]_4."""
    blocks = [
        [2, 0, 0, 1, 0, 1],
        [0, 1, 2, 2, 2, 2],
        [3, 3, 1, 1, 1, 1],
    ]
    mulw = [0, 2, 3, 1]
    gens: list[list[int]] = []
    for s in range(6):
        x1 = z1 = x2 = z2 = 0
        for blk in range(3):
            for j in range(6):
                pos = blk * 6 + ((j + s) % 6)
                v1 = blocks[blk][j]
                v2 = mulw[v1]
                if v1 & 1:
                    x1 |= 1 << pos
                if v1 & 2:
                    z1 |= 1 << pos
                if v2 & 1:
                    x2 |= 1 << pos
                if v2 & 2:
                    z2 |= 1 << pos
        gens.append([x1, z1])
        gens.append([x2, z2])
    return gens


def build_bordered_circulant(a0: int, b: int, c: int, row: list[int]) -> list[list[int]]:
    m = len(row)
    mat: list[list[int]] = [[a0] + [b] * m]
    for i in range(m):
        mat.append([c] + [row[(j - i) % m] for j in range(m)])
    return mat


def build_circulant_mds(row: list[int]) -> list[list[int]]:
    k = len(row)
    return [[row[(j - i) % k] for j in range(k)] for i in range(k)]


def build_c3x3_mds(kernel: list[int]) -> list[list[int]]:
    require(len(kernel) == 9, "C3xC3 kernel must have length 9")
    mat: list[list[int]] = []
    for i in range(9):
        ri, ci = divmod(i, 3)
        row: list[int] = []
        for j in range(9):
            rj, cj = divmod(j, 3)
            idx = ((rj - ri) % 3) * 3 + ((cj - ci) % 3)
            row.append(kernel[idx])
        mat.append(row)
    return mat


# ==================== C11 dual-engine harness ====================


def compile_engines(build_dir: Path) -> tuple[Path, Path]:
    c1_bin = build_dir / "oqp35_verify_c1"
    c2_bin = build_dir / "oqp35_verify_c2"
    for src, dst in ((C1_SRC, c1_bin), (C2_SRC, c2_bin)):
        require(src.is_file(), f"Missing C11 verifier source: {src}")
        cmd = ["gcc", *STRICT_CFLAGS, str(src), "-o", str(dst)]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"Compilation failed for {src.name}:\n{proc.stderr}")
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
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def write_spec_graph(path: Path, p: int, e: int, mod_poly: list[int], n: int, Gamma: list[list[int]]) -> None:
    lines = [
        f"p {p}",
        f"e {e}",
        "poly " + " ".join(str(c) for c in mod_poly),
        f"n {n}",
        "Gamma",
    ]
    for row in Gamma:
        lines.append(" ".join(str(x) for x in row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def write_spec_iso(path: Path, N: int, r: int, d_min: int, generators: list[list[int]]) -> None:
    lines = [f"N {N}", f"r {r}", f"d_min {d_min}", "generators"]
    for x, z in generators:
        lines.append(f"{x} {z}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def run_engine(binary: Path, spec: Path, mode: str, threads: int) -> dict[str, Any]:
    cmd = ["nice", "-n", "15", str(binary), "--spec", str(spec), "--mode", mode, "--threads", str(threads)]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Engine {binary.name} ({mode}) failed (rc={proc.returncode}): {proc.stderr.strip()}")
    parsed = json.loads(
        proc.stdout.strip(),
        object_pairs_hook=_no_dup_object_pairs_hook,
        parse_constant=_reject_non_finite_constant,
    )
    require(parsed.get("status") == "PASS", f"Engine {binary.name} returned non-PASS: {parsed}")
    return parsed


def certify_mds_witness(
    c1_bin: Path,
    c2_bin: Path,
    work_dir: Path,
    threads: int,
    spec_dict: dict[str, Any],
) -> dict[str, Any]:
    p = int(spec_dict["p"])
    e = int(spec_dict["e"])
    mod_poly = [int(c) for c in spec_dict["mod_poly"]]
    k = int(spec_dict["k"])
    A = [[int(v) for v in row] for row in spec_dict["A"]]
    py_res = py_verify_mds_structure(p, e, mod_poly, k, A)
    spec_path = work_dir / f"{spec_dict['id']}.spec"
    write_spec_mds(spec_path, p, e, mod_poly, k, A)
    c1_res = run_engine(c1_bin, spec_path, "mds", threads)
    c2_res = run_engine(c2_bin, spec_path, "mds", threads)
    require(c1_res["minors_checked"] == py_res["expected_minors"], "C1 minor count mismatch")
    require(c2_res["subminors_checked"] == py_res["expected_minors"] - 1, "C2 subminor count mismatch")
    require(
        c1_res["projected_minors_checked"] == c2_res["projected_minors_checked"] == math.comb(2 * k - 1, k - 1),
        "Projected minor count mismatch",
    )
    return {
        "python_verification": py_res,
        "engine_c1": c1_res,
        "engine_c2": c2_res,
        "matrix_sha256": sha256_canonical({"p": p, "e": e, "mod_poly": mod_poly, "k": k, "A": A}),
    }


def certify_graph_witness(
    c1_bin: Path,
    c2_bin: Path,
    work_dir: Path,
    threads: int,
    spec_dict: dict[str, Any],
) -> dict[str, Any]:
    p = int(spec_dict["p"])
    e = int(spec_dict["e"])
    mod_poly = [int(c) for c in spec_dict["mod_poly"]]
    n = int(spec_dict["n"])
    Gamma = [[int(v) for v in row] for row in spec_dict["Gamma"]]
    py_res = py_verify_graph_structure(p, e, mod_poly, n, Gamma)
    spec_path = work_dir / f"{spec_dict['id']}.spec"
    write_spec_graph(spec_path, p, e, mod_poly, n, Gamma)
    c1_res = run_engine(c1_bin, spec_path, "graph", threads)
    c2_res = run_engine(c2_bin, spec_path, "graph", threads)
    require(
        c1_res["cuts_checked"] == c2_res["cuts_checked"] == py_res["expected_cuts"],
        "Graph bipartition cut count mismatch",
    )
    return {
        "python_verification": py_res,
        "engine_c1": c1_res,
        "engine_c2": c2_res,
        "matrix_sha256": sha256_canonical({"p": p, "e": e, "mod_poly": mod_poly, "n": n, "Gamma": Gamma}),
    }


def certify_iso_witness(
    c1_bin: Path,
    c2_bin: Path,
    work_dir: Path,
    threads: int,
    spec_dict: dict[str, Any],
) -> dict[str, Any]:
    N = int(spec_dict["N"])
    r = int(spec_dict["r"])
    d_min = int(spec_dict["d_min"])
    generators = [[int(pair[0]), int(pair[1])] for pair in spec_dict["generators"]]
    py_res = py_verify_iso_structure(N, r, d_min, generators)
    spec_path = work_dir / f"{spec_dict['id']}.spec"
    write_spec_iso(spec_path, N, r, d_min, generators)
    c1_res = run_engine(c1_bin, spec_path, "iso", threads)
    c2_res = run_engine(c2_bin, spec_path, "iso", threads)
    require(
        c1_res["exact_min_wt"] == c2_res["exact_min_wt"]
        and c1_res["exact_min_wt"] >= d_min,
        "Isotropic code min_wt mismatch",
    )
    require(
        c1_res["weight_enumerator"] == c2_res["weight_enumerator"],
        "Isotropic code weight enumerator mismatch between C1 and C2",
    )
    return {
        "python_verification": py_res,
        "engine_c1": c1_res,
        "engine_c2": c2_res,
        "generators_sha256": sha256_canonical({"N": N, "r": r, "d_min": d_min, "generators": generators}),
    }


# ==================== Canonical portfolio definitions ====================


def build_portfolio_definitions() -> dict[str, Any]:
    # 1. Pure F_q-graph AME witnesses (Tier 1 universally open + Tier 2 Huber-Wyderka/arXiv open)
    graph_witnesses = [
        {
            "id": "AME_21_16_galois_circulant",
            "tier": "tier1_universally_open",
            "ame_state": "AME(21, 16)",
            "quantum_code": "[[21, 0, 11]]_16",
            "n": 21,
            "d": 16,
            "p": 2,
            "e": 4,
            "mod_poly": [1, 1, 0, 0, 1],
            "construction": "Galois-twisted symmetric circulant F_16-graph state (g[21-r] = g[r], g[8r mod 21] = g[r]^4, exhibited symmetry subgroup of order 84)",
            "kernel_half": [9, 0, 7, 2, 0, 1, 7, 14, 7, 3],
            "Gamma": build_circulant_graph([9, 0, 7, 2, 0, 1, 7, 14, 7, 3], 21),
            "openness_status": (
                "Universally open across all pinned sources: even prime power q = 16 untouched by "
                "arXiv:2609.11796 (odd prime powers only); beyond Grassl-Rotteler arXiv:1502.05267 "
                "(stops at n = 18); open in arXiv:2609.11796 AME_table_extended.pdf Panel A "
                "(d = 16, N = 19..34); strictly above mizopl/clss-quantum-ame-mds (max n = 20)."
            ),
        },
        {
            "id": "AME_15_8_circulant",
            "tier": "tier2_huber_arxiv_open_concurrent_github",
            "ame_state": "AME(15, 8)",
            "quantum_code": "[[15, 0, 8]]_8",
            "n": 15,
            "d": 8,
            "p": 2,
            "e": 3,
            "mod_poly": [1, 1, 0, 1],
            "construction": "Symmetric circulant F_8-graph state (g[15-r] = g[r])",
            "kernel_half": [1, 1, 6, 7, 2, 0, 0],
            "Gamma": build_circulant_graph([1, 1, 6, 7, 2, 0, 0], 15),
            "openness_status": (
                "Open in live Huber-Wyderka table (updated 17.11.2026, D = 8 max_yes = 14) and "
                "published arXiv literature (arXiv:2609.11796 Panel A); independently re-derived "
                "witness (concurrent certificate present in github.com/mizopl/clss-quantum-ame-mds, Nov 30, 2026)."
            ),
        },
        {
            "id": "AME_17_8_circulant",
            "tier": "tier2_huber_arxiv_open_concurrent_github",
            "ame_state": "AME(17, 8)",
            "quantum_code": "[[17, 0, 9]]_8",
            "n": 17,
            "d": 8,
            "p": 2,
            "e": 3,
            "mod_poly": [1, 1, 0, 1],
            "construction": "Symmetric circulant F_8-graph state (g[17-r] = g[r], zero palindromic penalty since m=8 is even)",
            "kernel_half": [1, 2, 5, 1, 5, 2, 2, 2],
            "Gamma": build_circulant_graph([1, 2, 5, 1, 5, 2, 2, 2], 17),
            "openness_status": (
                "Open in live Huber-Wyderka table (updated 17.11.2026, D = 8 max_yes = 14) and "
                "published arXiv literature (arXiv:2609.11796 Panel A); independently re-derived "
                "witness (concurrent certificate present in github.com/mizopl/clss-quantum-ame-mds, Nov 30, 2026)."
            ),
        },
        {
            "id": "AME_19_16_circulant",
            "tier": "tier2_huber_arxiv_open_concurrent_github",
            "ame_state": "AME(19, 16)",
            "quantum_code": "[[19, 0, 10]]_16",
            "n": 19,
            "d": 16,
            "p": 2,
            "e": 4,
            "mod_poly": [1, 1, 0, 0, 1],
            "construction": "Symmetric circulant F_16-graph state (g[19-r] = g[r])",
            "kernel_half": [1, 8, 7, 5, 5, 4, 4, 10, 5],
            "Gamma": build_circulant_graph([1, 8, 7, 5, 5, 4, 4, 10, 5], 19),
            "openness_status": (
                "Open in published arXiv literature (beyond Grassl-Rotteler arXiv:1502.05267 n <= 18; "
                "open in arXiv:2609.11796 Panel A); independently re-derived witness (concurrent "
                "certificate present in github.com/mizopl/clss-quantum-ame-mds, Nov 30, 2026)."
            ),
        },
    ]

    # 2. Tier-1 universally open coupled AME(N, 2q) families (N = 19, 21, 23) beating Pandya arXiv:2611.17216
    poly_131, A_20_131 = build_hsd_grs_matrix(131, 20)
    poly_257, A_22_257 = build_hsd_grs_matrix(257, 22)
    _, A_24_131 = build_hsd_grs_matrix(131, 24)

    coupled_witnesses = [
        {
            "id": "AME_19_262_coupled_family",
            "tier": "tier1_threshold_improvement",
            "family_statement": "AME(19, 2q) for odd prime powers 131 <= q < 131,072 (and all q >= 131; concrete certified instance: AME(19, 262))",
            "concrete_ame_state": "AME(19, 262)",
            "N": 19,
            "concrete_q": 131,
            "concrete_d": 262,
            "pandya_2611_17216_prior_q_threshold": 131072,
            "new_q_threshold": 131,
            "new_window_below_cor_II2": "131 <= q < 131072",
            "threshold_improvement_factor": round(131072 / 131, 2),
            "openness_status": (
                "Improves the Corollary II.2 sufficient threshold of arXiv:2611.17216v2 (q >= 2^17 = 131,072) "
                "across the finite odd-prime-power window 131 <= q < 131,072 (1,000.5x threshold reduction). "
                "Short corollary of Pandya Appendix B.2's length-18 rank-12 weight-10 HSO input padded by one "
                "identity coordinate; no earlier explicit listing of AME(19, 262) was found in the searched sources."
            ),
            "binary_isotropic_code": {
                "id": "iso_N19_r12_d10",
                "N": 19,
                "r": 12,
                "K": 128,
                "d_min": 10,
                "stabilizer_subgroup_min_weight": 10,
                "quantum_subspace_distance": 1,
                "construction": "Zero-padded quasicyclic Hermitian self-orthogonal [18, 6, 10]_4 code (length 19; stabilizing subgroup min Pauli weight 10 > 9, quantum subspace distance 1)",
                "generators": build_padded_qc18_iso19(),
            },
            "qudit_mds_parent": {
                "id": "parent_MDS_20_10_11_q131",
                "code_params": "[20, 10, 11]_{131^2}",
                "projected_code": "[[19, 1, 10]]_131",
                "p": 131,
                "e": 2,
                "mod_poly": poly_131,
                "k": 10,
                "A": A_20_131,
            },
        },
        {
            "id": "AME_21_514_coupled_family",
            "tier": "tier1_threshold_improvement",
            "family_statement": "AME(21, 2q) for odd prime powers 257 <= q < 524,288 (and all q >= 257; concrete certified instance: AME(21, 514))",
            "concrete_ame_state": "AME(21, 514)",
            "N": 21,
            "concrete_q": 257,
            "concrete_d": 514,
            "pandya_2611_17216_prior_q_threshold": 524288,
            "new_q_threshold": 257,
            "new_window_below_cor_II2": "257 <= q < 524288",
            "threshold_improvement_factor": round(524288 / 257, 2),
            "openness_status": (
                "Improves the Corollary II.2 sufficient threshold of arXiv:2611.17216v2 (q >= 2^19 = 524,288) "
                "across the finite odd-prime-power window 257 <= q < 524,288 (2,040.0x threshold reduction) "
                "via a new non-GF(4)-linear 1-row F_2 isotropic extension; no earlier explicit listing of "
                "AME(21, 514) was found in the searched sources."
            ),
            "binary_isotropic_code": {
                "id": "iso_N21_r13_d11",
                "N": 21,
                "r": 13,
                "K": 256,
                "d_min": 11,
                "stabilizer_subgroup_min_weight": 11,
                "quantum_subspace_distance": 3,
                "construction": (
                    "Non-GF(4)-linear 1-row F_2 isotropic extension of cyclic Hermitian self-orthogonal "
                    "[21, 6, 12]_4 (defining cosets {0,1,2,3,4,5,8} mod 21; stabilizing subgroup min Pauli weight 11 > 10, quantum subspace distance 3)"
                ),
                "generators": [
                    [38879, 30892],
                    [30892, 61299],
                    [77758, 61784],
                    [61784, 122598],
                    [155516, 123568],
                    [123568, 245196],
                    [311032, 247136],
                    [247136, 490392],
                    [622064, 494272],
                    [494272, 980784],
                    [1244128, 988544],
                    [988544, 1961568],
                    [1122816, 512040],
                ],
            },
            "qudit_mds_parent": {
                "id": "parent_MDS_22_11_12_q257",
                "code_params": "[22, 11, 12]_{257^2}",
                "projected_code": "[[21, 1, 11]]_257",
                "p": 257,
                "e": 2,
                "mod_poly": poly_257,
                "k": 11,
                "A": A_22_257,
            },
        },
        {
            "id": "AME_23_262_coupled_family",
            "tier": "tier1_threshold_improvement",
            "family_statement": "AME(23, 2q) for odd prime powers 131 <= q < 2,097,152 (and all q >= 131; concrete certified instance: AME(23, 262))",
            "concrete_ame_state": "AME(23, 262)",
            "N": 23,
            "concrete_q": 131,
            "concrete_d": 262,
            "pandya_2611_17216_prior_q_threshold": 2097152,
            "new_q_threshold": 131,
            "new_window_below_cor_II2": "131 <= q < 2097152",
            "threshold_improvement_factor": round(2097152 / 131, 2),
            "openness_status": (
                "Improves the Corollary II.2 sufficient threshold of arXiv:2611.17216v2 (q >= 2^21 = 2,097,152) "
                "across the finite odd-prime-power window 131 <= q < 2,097,152 (16,008.8x threshold reduction). "
                "Short corollary of 7 zero-coordinate shortenings of the classical Hermitian self-dual extended "
                "quaternary QR code [30, 15, 12]_4; no earlier explicit listing of AME(23, 262) was found in the searched sources."
            ),
            "binary_isotropic_code": {
                "id": "iso_N23_r16_d12",
                "N": 23,
                "r": 16,
                "K": 128,
                "d_min": 12,
                "stabilizer_subgroup_min_weight": 12,
                "quantum_subspace_distance": 5,
                "construction": (
                    "7-coordinate GF(4)-shortening of the Hermitian self-dual extended quadratic "
                    "residue code EQR_30 = [30, 15, 12]_4 (stabilizing subgroup min Pauli weight 12 > 11, quantum subspace distance 5)"
                ),
                "generators": [
                    [2851050, 8323199],
                    [8323199, 5537941],
                    [3506477, 2195515],
                    [2195515, 1310998],
                    [7012954, 4391030],
                    [4391030, 2621996],
                    [7767054, 7307333],
                    [7307333, 1639499],
                    [6686796, 4816988],
                    [4816988, 3115024],
                    [7114786, 8028177],
                    [8028177, 1445939],
                    [2957419, 3604577],
                    [3604577, 1712138],
                    [966723, 4554792],
                    [4554792, 4931691],
                ],
            },
            "qudit_mds_parent": {
                "id": "parent_MDS_24_12_13_q131",
                "code_params": "[24, 12, 13]_{131^2}",
                "projected_code": "[[23, 1, 12]]_131",
                "p": 131,
                "e": 2,
                "mod_poly": poly_131,
                "k": 12,
                "A": A_24_131,
            },
        },
    ]

    # 3. Published Baseline Parameter Reproductions (Baseline Gate; displayed bases differ from printed source witnesses)
    baselines = [
        {
            "id": "baseline_MDS_14_7_8_q7",
            "baseline_kind": "parameter_reproduction",
            "reference": "Parameter reproduction of arXiv:2609.11796v2 / Huber-Wyderka AME(14, 7) & AME(13, 7) (distinct displayed basis)",
            "code_params": "[14, 7, 8]_49",
            "p": 7,
            "e": 2,
            "mod_poly": [5, 5, 1],
            "k": 7,
            "A": build_bordered_circulant(2, 12, 44, [14, 21, 42, 12, 30, 1]),
        },
        {
            "id": "baseline_MDS_14_7_8_q8",
            "baseline_kind": "parameter_reproduction",
            "reference": "Parameter reproduction of Huber-Wyderka max_yes for D = 8: AME(14, 8) & AME(13, 8)",
            "code_params": "[14, 7, 8]_64",
            "p": 2,
            "e": 6,
            "mod_poly": [1, 1, 0, 1, 1, 0, 1],
            "k": 7,
            "A": build_circulant_mds([25, 62, 2, 40, 14, 61, 8]),
        },
        {
            "id": "baseline_MDS_18_9_10_q9",
            "baseline_kind": "parameter_reproduction",
            "reference": "Parameter reproduction of arXiv:2609.11796v2: AME(18, 9) & AME(17, 9) (distinct displayed basis)",
            "code_params": "[18, 9, 10]_81",
            "p": 3,
            "e": 4,
            "mod_poly": [2, 1, 0, 0, 1],
            "k": 9,
            "A": build_bordered_circulant(47, 5, 29, [60, 50, 55, 69, 35, 75, 41, 46]),
        },
        {
            "id": "baseline_MDS_18_9_10_q11",
            "baseline_kind": "parameter_reproduction",
            "reference": "Parameter reproduction of arXiv:2608.05781v2 (Bevins-Bidav): [18, 9, 10]_121 -> AME(18, 11) & AME(17, 11) (distinct displayed basis)",
            "code_params": "[18, 9, 10]_121",
            "p": 11,
            "e": 2,
            "mod_poly": [1, 0, 1],
            "k": 9,
            "A": build_c3x3_mds([11, 81, 19, 25, 25, 68, 21, 68, 97]),
        },
    ]

    # 4. Exact Rational Primal-Dual Shadow-LP Certificates (100% zero-float Fraction verified in --replay)
    shadow_lp_certificates = [
        {
            "N": 13,
            "m": 6,
            "exact_lp_optimum": "10240/11",
            "r_max_power_of_two": 9,
            "primal_nonzero_A": {
                "7": "780/11", "8": "1755/11", "9": "1820/11", "10": "2184/11",
                "11": "2340/11", "12": "1170/11", "13": "180/11",
            },
            "dual_nonzero_y": {
                "1": "5/11", "2": "3/22", "3": "1/22",
                "14": "1", "15": "5/11", "16": "3/22", "17": "1/22",
            },
        },
        {
            "N": 15,
            "m": 7,
            "exact_lp_optimum": "29696/7",
            "r_max_power_of_two": 12,
            "primal_nonzero_A": {
                "8": "5265/14", "9": "455/2", "10": "1521/2", "11": "1755/2",
                "12": "1755/2", "13": "1845/2", "14": "1485/14", "15": "1311/14",
            },
            "dual_nonzero_y": {
                "1": "29/70", "2": "93/490", "3": "5/98", "4": "9/490",
                "16": "1/28", "18": "23/490", "19": "2/245", "20": "11/980",
            },
        },
        {
            "N": 17,
            "m": 8,
            "exact_lp_optimum": "28672/5",
            "r_max_power_of_two": 12,
            "primal_nonzero_A": {
                "9": "238", "10": "2856/5", "11": "2856/5", "12": "4284/5",
                "13": "1428", "14": "1224", "15": "2856/5", "16": "1071/5", "17": "294/5",
            },
            "dual_nonzero_y": {
                "1": "2/5", "2": "3/20", "3": "1/25", "4": "1/100",
                "18": "1", "19": "2/5", "20": "3/20", "21": "1/25", "22": "1/100",
            },
        },
        {
            "N": 19,
            "m": 9,
            "exact_lp_optimum": "28672",
            "r_max_power_of_two": 14,
            "primal_nonzero_A": {
                "10": "1596", "12": "4788", "14": "12312", "16": "8379", "18": "1596",
            },
            "dual_nonzero_y": {
                "1": "69/152", "2": "473/2736", "3": "59/912", "4": "59/3648", "5": "47/10944",
                "21": "7/152", "22": "59/2736", "23": "17/912", "24": "17/3648", "25": "29/10944",
            },
        },
        {
            "N": 21,
            "m": 10,
            "exact_lp_optimum": "262144/7",
            "r_max_power_of_two": 15,
            "primal_nonzero_A": {
                "11": "876", "12": "2190", "13": "1860", "14": "22320/7", "15": "7864",
                "16": "8847", "17": "5640", "18": "3760", "19": "2460", "20": "738", "21": "172/7",
            },
            "dual_nonzero_y": {
                "1": "181/441", "2": "65/441", "3": "1/21", "4": "5/441", "5": "1/441",
                "22": "1", "23": "181/441", "24": "65/441", "25": "1/21", "26": "5/441", "27": "1/441",
            },
        },
    ]

    return {
        "graph_witnesses": graph_witnesses,
        "coupled_witnesses": coupled_witnesses,
        "baselines": baselines,
        "shadow_lp_certificates": shadow_lp_certificates,
    }


def _krawtchouk_q4(n: int, j: int, i: int) -> int:
    return sum(
        ((-1) ** s) * (3 ** (j - s)) * math.comb(i, s) * math.comb(n - i, j - s)
        for s in range(max(0, j - (n - i)), min(j, i) + 1)
    )


def verify_shadow_lp_certificate(rec: dict[str, Any]) -> dict[str, Any]:
    """Zero-float exact Fraction verification of primal feasibility, dual feasibility, and strong duality."""
    n = int(rec["N"])
    m = int(rec["m"])
    require(n % 2 == 1 and m == n // 2, f"Shadow LP invalid (N, m) = ({n}, {m})")
    idx = list(range(m + 1, n + 1))
    rows_A = [[-_krawtchouk_q4(n, j, i) for i in idx] for j in range(n + 1)] + [
        [-((-1) ** i) * _krawtchouk_q4(n, j, i) for i in idx] for j in range(n + 1)
    ]
    rhs_b = [_krawtchouk_q4(n, j, 0) for j in range(n + 1)] * 2

    primal_map = {int(k): Fraction(v) for k, v in rec["primal_nonzero_A"].items()}
    dual_map = {int(k): Fraction(v) for k, v in rec["dual_nonzero_y"].items()}
    require(all(i in idx and v > 0 for i, v in primal_map.items()), f"Shadow LP N={n}: invalid primal support/sign")
    require(all(0 <= r < len(rows_A) and v > 0 for r, v in dual_map.items()), f"Shadow LP N={n}: invalid dual support/sign")

    x_vec = [primal_map.get(i, Fraction(0)) for i in idx]
    y_vec = [dual_map.get(r, Fraction(0)) for r in range(len(rows_A))]

    for r in range(len(rows_A)):
        lhs = sum(Fraction(rows_A[r][k]) * x_vec[k] for k in range(len(idx)))
        require(lhs <= Fraction(rhs_b[r]), f"Shadow LP N={n}: primal constraint {r} violated")
    for k in range(len(idx)):
        col_sum = sum(Fraction(rows_A[r][k]) * y_vec[r] for r in range(len(rows_A)))
        require(col_sum >= Fraction(1), f"Shadow LP N={n}: dual constraint col {idx[k]} violated ({col_sum})")

    p_obj = Fraction(1) + sum(x_vec)
    d_obj = Fraction(1) + sum(Fraction(rhs_b[r]) * y_vec[r] for r in range(len(rows_A)))
    require(p_obj == d_obj, f"Shadow LP N={n}: primal {p_obj} != dual {d_obj}")
    expected_opt = Fraction(rec["exact_lp_optimum"])
    require(p_obj == expected_opt, f"Shadow LP N={n}: optimum {p_obj} != expected {expected_opt}")
    r_max = int(p_obj).bit_length() - 1
    require(r_max == int(rec["r_max_power_of_two"]), f"Shadow LP N={n}: r_max {r_max} != {rec['r_max_power_of_two']}")
    return {
        "N": n,
        "primal_feasible": True,
        "dual_feasible": True,
        "strong_duality_exact": True,
        "exact_optimum": str(p_obj),
        "r_max_power_of_two": r_max,
    }


def run_generate(threads: int) -> int:
    prior_pin = strict_load_json(DATA_DIR / "prior_art_pin.json")
    defs = build_portfolio_definitions()

    with tempfile.TemporaryDirectory(prefix="oqp35_cert_") as td:
        work_dir = Path(td)
        c1_bin, c2_bin = compile_engines(work_dir)

        baseline_records: list[dict[str, Any]] = []
        for b in defs["baselines"]:
            cert = certify_mds_witness(c1_bin, c2_bin, work_dir, threads, b)
            baseline_records.append({**b, "certification": cert})

        graph_records: list[dict[str, Any]] = []
        for g in defs["graph_witnesses"]:
            cert = certify_graph_witness(c1_bin, c2_bin, work_dir, threads, g)
            graph_records.append({**g, "certification": cert})

        coupled_records: list[dict[str, Any]] = []
        for cw in defs["coupled_witnesses"]:
            iso_cert = certify_iso_witness(c1_bin, c2_bin, work_dir, threads, cw["binary_isotropic_code"])
            mds_cert = certify_mds_witness(c1_bin, c2_bin, work_dir, threads, cw["qudit_mds_parent"])
            require(
                iso_cert["engine_c1"]["K"] <= cw["concrete_q"],
                f"Coupling condition K <= q violated for {cw['id']}",
            )
            coupled_records.append(
                {
                    **cw,
                    "binary_isotropic_certification": iso_cert,
                    "qudit_mds_parent_certification": mds_cert,
                    "coupling_condition_K_le_q_verified": True,
                }
            )

        shadow_records: list[dict[str, Any]] = []
        for srec in defs["shadow_lp_certificates"]:
            s_cert = verify_shadow_lp_certificate(srec)
            shadow_records.append({**srec, "certification": s_cert})

    baseline_doc = {
        "schema_version": 1,
        "prior_art_pin_sha256": sha256_canonical(prior_pin),
        "baseline_count": len(baseline_records),
        "baselines": baseline_records,
    }
    certs_doc = {
        "schema_version": 1,
        "problem": "IQOQI OQP #35 — Open Cases of the Huber-Wyderka & Extended AME(n, d) Tables",
        "prior_art_pin_sha256": sha256_canonical(prior_pin),
        "huber_wyderka_updated": prior_pin["huber_wyderka_table"]["table_updated"],
        "tier1_summary": [
            {
                "id": "AME_21_16_galois_circulant",
                "ame_state": "AME(21, 16)",
                "priority_scope": "Open across all pinned sources (Huber-Wyderka, 2609.11796v2 Panel A, 1502.05267, mizopl n<=20, 2612.00509)",
                "type": "pure_stabilizer_Fq_graph_state",
                "parameters": "[[21, 0, 11]]_16",
                "exhaustive_checks": "352,716 / 352,716 bipartitions (C1 + C2 + 84x168 binary symplectic)",
            },
            {
                "id": "AME_21_514_coupled_family",
                "ame_state": "AME(21, 2q) for 257 <= q < 524,288 (and all q >= 257; concrete: AME(21, 514))",
                "priority_scope": "New non-GF(4)-linear additive isotropic extension improving Cor. II.2 sufficient threshold 2,040x",
                "type": "coupled_binary_isotropic_plus_qudit_MDS",
                "parameters": "r=13, K=256, w_min(S)=11 (d_sub=3) + [22, 11, 12]_{257^2}",
                "exhaustive_checks": "8,191 / 8,191 Pauli words + 705,432 / 705,432 minors (C1 + C2)",
            },
            {
                "id": "AME_19_262_coupled_family",
                "ame_state": "AME(19, 2q) for 131 <= q < 131,072 (and all q >= 131; concrete: AME(19, 262))",
                "priority_scope": "Short corollary of 2611.17216v2 App. B.2 padded +1 coord improving Cor. II.2 threshold 1,000.5x",
                "type": "coupled_binary_isotropic_plus_qudit_MDS",
                "parameters": "r=12, K=128, w_min(S)=10 (d_sub=1) + [20, 10, 11]_{131^2}",
                "exhaustive_checks": "4,095 / 4,095 Pauli words + 184,756 / 184,756 minors (C1 + C2)",
            },
            {
                "id": "AME_23_262_coupled_family",
                "ame_state": "AME(23, 2q) for 131 <= q < 2,097,152 (and all q >= 131; concrete: AME(23, 262))",
                "priority_scope": "Short corollary of 7-coord shortened EQR_30=[30,15,12]_4 improving Cor. II.2 threshold 16,008.8x",
                "type": "coupled_binary_isotropic_plus_qudit_MDS",
                "parameters": "r=16, K=128, w_min(S)=12 (d_sub=5) + [24, 12, 13]_{131^2}",
                "exhaustive_checks": "65,535 / 65,535 Pauli words + 2,704,156 / 2,704,156 minors (C1 + C2)",
            },
        ],
        "graph_state_certificates": graph_records,
        "coupled_family_certificates": coupled_records,
        "exact_shadow_lp_certificates": shadow_records,
    }

    atomic_write_json(DATA_DIR / "baseline_checks.json", baseline_doc)
    atomic_write_json(DATA_DIR / "ame_certificates.json", certs_doc)
    print(f"Certified {len(baseline_records)} baselines, {len(graph_records)} graph states, {len(coupled_records)} coupled families.")
    print(f"Wrote {DATA_DIR / 'baseline_checks.json'} and {DATA_DIR / 'ame_certificates.json'}")
    return 0


EXPECTED_BASELINE_IDS = (
    "baseline_MDS_14_7_8_q7",
    "baseline_MDS_14_7_8_q8",
    "baseline_MDS_18_9_10_q9",
    "baseline_MDS_18_9_10_q11",
)
EXPECTED_GRAPH_IDS = (
    "AME_21_16_galois_circulant",
    "AME_15_8_circulant",
    "AME_17_8_circulant",
    "AME_19_16_circulant",
)
EXPECTED_COUPLED_IDS = (
    "AME_19_262_coupled_family",
    "AME_21_514_coupled_family",
    "AME_23_262_coupled_family",
)
EXPECTED_SHADOW_LP_NS = (13, 15, 17, 19, 21)


def _require_exact_keys(actual: list[Any], expected: tuple[Any, ...], label: str) -> None:
    require(
        len(actual) == len(expected) and len(set(actual)) == len(expected) and set(actual) == set(expected),
        f"{label} portfolio mismatch: got {actual!r}, expected exact set {list(expected)!r}",
    )


def run_replay(threads: int) -> int:
    prior_pin = strict_load_json(DATA_DIR / "prior_art_pin.json")
    baseline_doc = strict_load_json(DATA_DIR / "baseline_checks.json")
    certs_doc = strict_load_json(DATA_DIR / "ame_certificates.json")

    pin_hash = sha256_canonical(prior_pin)
    require(baseline_doc.get("prior_art_pin_sha256") == pin_hash, "baseline_checks prior_art_pin_sha256 mismatch")
    require(certs_doc.get("prior_art_pin_sha256") == pin_hash, "ame_certificates prior_art_pin_sha256 mismatch")

    baselines = baseline_doc.get("baselines", [])
    graphs = certs_doc.get("graph_state_certificates", [])
    coupled = certs_doc.get("coupled_family_certificates", [])
    shadows = certs_doc.get("exact_shadow_lp_certificates", [])

    _require_exact_keys([b.get("id") for b in baselines], EXPECTED_BASELINE_IDS, "baseline")
    _require_exact_keys([g.get("id") for g in graphs], EXPECTED_GRAPH_IDS, "graph_state")
    _require_exact_keys([c.get("id") for c in coupled], EXPECTED_COUPLED_IDS, "coupled_family")
    _require_exact_keys([s.get("N") for s in shadows], EXPECTED_SHADOW_LP_NS, "exact_shadow_lp")

    for srec in shadows:
        re_s = verify_shadow_lp_certificate(srec)
        require(re_s == srec["certification"], f"Replay mismatch on shadow LP N={srec['N']}")

    with tempfile.TemporaryDirectory(prefix="oqp35_replay_") as td:
        work_dir = Path(td)
        c1_bin, c2_bin = compile_engines(work_dir)

        for b in baseline_doc["baselines"]:
            re_cert = certify_mds_witness(c1_bin, c2_bin, work_dir, threads, b)
            require(re_cert == b["certification"], f"Replay mismatch on baseline {b['id']}")

        for g in certs_doc["graph_state_certificates"]:
            re_cert = certify_graph_witness(c1_bin, c2_bin, work_dir, threads, g)
            require(re_cert == g["certification"], f"Replay mismatch on graph witness {g['id']}")

        for cw in certs_doc["coupled_family_certificates"]:
            re_iso = certify_iso_witness(c1_bin, c2_bin, work_dir, threads, cw["binary_isotropic_code"])
            re_mds = certify_mds_witness(c1_bin, c2_bin, work_dir, threads, cw["qudit_mds_parent"])
            require(re_iso == cw["binary_isotropic_certification"], f"Replay mismatch on iso {cw['id']}")
            require(re_mds == cw["qudit_mds_parent_certification"], f"Replay mismatch on parent MDS {cw['id']}")
            require(re_iso["engine_c1"]["K"] <= cw["concrete_q"], f"Replay K <= q failed on {cw['id']}")

    print(
        f"REPLAY PASS: verified {len(baseline_doc['baselines'])} baselines, "
        f"{len(certs_doc['graph_state_certificates'])} graph states, "
        f"{len(certs_doc['coupled_family_certificates'])} coupled families, and "
        f"{len(certs_doc['exact_shadow_lp_certificates'])} exact rational Shadow-LP certificates across Python + C1 + C2."
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Dual-engine certifier for IQOQI OQP #35 AME witnesses.")
    mode_grp = parser.add_mutually_exclusive_group(required=True)
    mode_grp.add_argument("--generate", action="store_true", help="Build and certify all witnesses, writing JSON outputs.")
    mode_grp.add_argument("--replay", action="store_true", help="Re-certify committed JSON outputs from scratch.")
    parser.add_argument("--threads", type=int, default=3, help="Worker thread count (default 3).")
    args = parser.parse_args()
    require(1 <= args.threads <= 16, "threads must be in [1, 16]")
    if args.generate:
        return run_generate(args.threads)
    return run_replay(args.threads)


if __name__ == "__main__":
    raise SystemExit(main())
