"""Comprehensive verification and tamper-resistance test suite for IQOQI OQP #35 Phase 2."""

from __future__ import annotations

import ast
import copy
import importlib.util
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = REPO_ROOT / "scripts"
DATA_DIR = REPO_ROOT / "data" / "oqp35_ame_phase2"
NOTE_PATH = REPO_ROOT / "docs" / "oqp35_ame_phase2_note.pdf"

NON_TEST_PY_SCRIPTS = [
    SCRIPTS_DIR / "oqp35_ame_phase2_prior_art_pin.py",
    SCRIPTS_DIR / "oqp35_ame_phase2_certify.py",
    SCRIPTS_DIR / "render_oqp35_ame_phase2_note.py",
]

COMMITTED_DELIVERABLES = [
    *NON_TEST_PY_SCRIPTS,
    SCRIPTS_DIR / "oqp35_ame_phase2_verify_c1.c",
    SCRIPTS_DIR / "oqp35_ame_phase2_verify_c2.c",
    DATA_DIR / "prior_art_pin.json",
    DATA_DIR / "baseline_checks.json",
    DATA_DIR / "ame_phase2_certificates.json",
    NOTE_PATH,
]


def _load_certify_module() -> Any:
    spec = importlib.util.spec_from_file_location(
        "oqp35_ame_phase2_certify", SCRIPTS_DIR / "oqp35_ame_phase2_certify.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def compiled_engines(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, Path]:
    cert_mod = _load_certify_module()
    build_dir = tmp_path_factory.mktemp("oqp35_p2_bins")
    return cert_mod.compile_engines(build_dir)


def test_zero_asserts_in_non_test_python() -> None:
    for path in NON_TEST_PY_SCRIPTS:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        asserts = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
        assert len(asserts) == 0, f"Found {len(asserts)} assert statement(s) in {path.name}"


def test_hygiene_lf_only_and_no_path_or_metadata_leaks() -> None:
    forbidden_patterns = [
        re.compile(r"/home" + r"/"),
        re.compile(r"/Users" + r"/"),
        re.compile(r"/tmp" + r"/"),
        re.compile(r"Co-Authored-" + r"By"),
        re.compile(r"\btr_[0-9a-f]{12}\b"),
    ]
    for path in COMMITTED_DELIVERABLES:
        assert path.is_file() and not path.is_symlink(), f"Missing deliverable: {path}"
        raw = path.read_bytes()
        if path.suffix == ".pdf":
            assert raw[:5] == b"%PDF-", f"Invalid PDF header in {path.name}"
            text = raw.decode("latin-1")
        else:
            assert b"\r" not in raw, f"CRLF line ending found in {path.name}"
            assert b"\x00" not in raw, f"NUL byte found in {path.name}"
            text = raw.decode("utf-8")
        for pat in forbidden_patterns:
            assert pat.search(text) is None, f"Forbidden pattern {pat.pattern!r} leaked in {path.name}"


def test_prior_art_pin_and_universally_open_non_overlap() -> None:
    cert_mod = _load_certify_module()
    pin = cert_mod.strict_load_json(DATA_DIR / "prior_art_pin.json")
    certs = cert_mod.strict_load_json(DATA_DIR / "ame_phase2_certificates.json")
    base_doc = cert_mod.strict_load_json(DATA_DIR / "baseline_checks.json")

    assert pin["huber_wyderka_table"]["entry_count"] >= 500
    assert len(pin["arxiv_prior_art"]) >= 14
    mizopl = pin["github_concurrent_prior_art"]
    assert mizopl["max_n_covered"] == 20
    mizopl_cells = {(c["n"], c["d"]) for c in mizopl["positive_cells_covered"]}

    # Verify all 7 newly resolved cells AME(22..28, 16) are strictly beyond every prior source
    resolved = [(c["n"], c["d"]) for c in certs["newly_resolved_universally_open_cells"]]
    assert resolved == [(22, 16), (23, 16), (24, 16), (25, 16), (26, 16), (27, 16), (28, 16)]
    for n_val, d_val in resolved:
        assert d_val == 16
        assert n_val > 18  # strictly beyond Grassl-Rotteler 1502.05267
        assert n_val > mizopl["max_n_covered"]  # strictly beyond mizopl n <= 20
        assert n_val > 21  # strictly disjoint from Phase 1 AME(21, 16)
        assert (n_val, d_val) not in mizopl_cells

    # Verify exact genus-2 defect identity holds on both genus-2 witnesses
    for w in certs["mds_witnesses"]:
        ag = w["algebraic_geometry"]
        if ag["curve_genus"] == 2:
            n1 = ag["N1_F16_points"]
            w_pts = ag["rational_weierstrass_points_w"]
            q = w["q"]
            expected_free = ((2 * q + 1 - n1) ** 2 + w_pts - 1) // 2
            assert ag["L_minus_1_im_size"] - ag["bad_locus_size"] == expected_free
            assert ag["free_defect_margin"] == expected_free
            assert expected_free > 0

    # Verify all baselines are explicitly labeled parameter_reproduction
    assert len(base_doc["baselines"]) == 3
    for b in base_doc["baselines"]:
        assert b["classification"] == "parameter_reproduction"


def test_replay_rejects_portfolio_deletion_duplication_and_ag_tamper(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cert_mod = _load_certify_module()
    for fname in ("prior_art_pin.json", "baseline_checks.json", "ame_phase2_certificates.json"):
        (tmp_path / fname).write_bytes((DATA_DIR / fname).read_bytes())

    monkeypatch.setattr(cert_mod, "DATA_DIR", tmp_path)

    # 1. Deleting a witness must fail replay
    c_del = cert_mod.strict_load_json(DATA_DIR / "ame_phase2_certificates.json")
    c_del["mds_witnesses"] = [w for w in c_del["mds_witnesses"] if w["id"] != "AME_28_16_genus2_hyperelliptic"]
    (tmp_path / "ame_phase2_certificates.json").write_text(json.dumps(c_del, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="mds_witnesses portfolio mismatch"):
        cert_mod.run_replay(1)

    # 2. Duplicating a witness must fail replay
    c_dup = cert_mod.strict_load_json(DATA_DIR / "ame_phase2_certificates.json")
    c_dup["mds_witnesses"][-1] = c_dup["mds_witnesses"][0]
    (tmp_path / "ame_phase2_certificates.json").write_text(json.dumps(c_dup, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="mds_witnesses portfolio mismatch"):
        cert_mod.run_replay(1)

    # 3. Restoring witnesses and deleting a baseline must fail replay
    (tmp_path / "ame_phase2_certificates.json").write_bytes((DATA_DIR / "ame_phase2_certificates.json").read_bytes())
    b_del = cert_mod.strict_load_json(DATA_DIR / "baseline_checks.json")
    b_del["baselines"] = b_del["baselines"][:-1]
    (tmp_path / "baseline_checks.json").write_text(json.dumps(b_del, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="baselines portfolio mismatch"):
        cert_mod.run_replay(1)

    # 4. Restoring baselines and tampering with a single entry of A must fail AG provenance check
    (tmp_path / "baseline_checks.json").write_bytes((DATA_DIR / "baseline_checks.json").read_bytes())
    c_tamper = cert_mod.strict_load_json(DATA_DIR / "ame_phase2_certificates.json")
    c_tamper["mds_witnesses"][0]["A"][0][0] ^= 1
    (tmp_path / "ame_phase2_certificates.json").write_text(json.dumps(c_tamper, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="Algebraic-geometry provenance mismatch"):
        cert_mod.run_replay(1)

    # 5. Boolean-for-integer, float, decimal-overflow, and contradictory-pin mutations MUST fail replay (B2)
    base_certs = cert_mod.strict_load_json(DATA_DIR / "ame_phase2_certificates.json")
    base_pin = cert_mod.strict_load_json(DATA_DIR / "prior_art_pin.json")
    base_bl = cert_mod.strict_load_json(DATA_DIR / "baseline_checks.json")

    def _reset() -> None:
        (tmp_path / "ame_phase2_certificates.json").write_text(json.dumps(base_certs, indent=2) + "\n", encoding="utf-8")
        (tmp_path / "prior_art_pin.json").write_text(json.dumps(base_pin, indent=2) + "\n", encoding="utf-8")
        (tmp_path / "baseline_checks.json").write_text(json.dumps(base_bl, indent=2) + "\n", encoding="utf-8")

    # 5a. Boolean for integer in algebraic_geometry (curve_genus, divisor_Q, mumford_divisor_u)
    _reset()
    c_bool = copy.deepcopy(base_certs)
    c_bool["mds_witnesses"][0]["algebraic_geometry"]["curve_genus"] = True
    (tmp_path / "ame_phase2_certificates.json").write_text(json.dumps(c_bool, indent=2) + "\n", encoding="utf-8")
    with pytest.raises((RuntimeError, ValueError)):
        cert_mod.run_replay(1)

    _reset()
    c_dq_bool = copy.deepcopy(base_certs)
    c_dq_bool["mds_witnesses"][0]["algebraic_geometry"]["divisor_Q"][0] = False
    (tmp_path / "ame_phase2_certificates.json").write_text(json.dumps(c_dq_bool, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="divisor_Q"):
        cert_mod.run_replay(1)

    _reset()
    c_g2_bool = copy.deepcopy(base_certs)
    c_g2_bool["mds_witnesses"][2]["algebraic_geometry"]["mumford_divisor_u"][2] = True
    (tmp_path / "ame_phase2_certificates.json").write_text(json.dumps(c_g2_bool, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="mumford_divisor_u"):
        cert_mod.run_replay(1)

    # 5b. Float lexeme (705432.0 or 22.9) rejected by strict_load_json
    _reset()
    raw_flt = (tmp_path / "ame_phase2_certificates.json").read_text(encoding="utf-8").replace("705432", "705432.0", 1)
    (tmp_path / "ame_phase2_certificates.json").write_text(raw_flt, encoding="utf-8")
    with pytest.raises(ValueError, match="Floating-point"):
        cert_mod.run_replay(1)

    # 5c. Decimal overflow 1e400 rejected by strict_load_json
    _reset()
    raw_ovf = (tmp_path / "prior_art_pin.json").read_text(encoding="utf-8").replace('"schema_version": 1', '"schema_version": 1, "overflow_probe": 1e400', 1)
    (tmp_path / "prior_art_pin.json").write_text(raw_ovf, encoding="utf-8")
    with pytest.raises(ValueError, match="Floating-point"):
        cert_mod.run_replay(1)

    # 5d. Contradictory pin flag (resolved_in_huber_wyderka=True while aggregate=True)
    _reset()
    p_bad = copy.deepcopy(base_pin)
    p_bad["phase2_unresolved_in_pinned_sources_targets"][0]["resolved_in_huber_wyderka"] = True
    (tmp_path / "prior_art_pin.json").write_text(json.dumps(p_bad, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="Contradictory"):
        cert_mod.run_replay(1)

    # 5e. Baseline parameter mismatch
    _reset()
    b_bad = copy.deepcopy(base_bl)
    b_bad["baselines"][0]["k"] = 8
    (tmp_path / "baseline_checks.json").write_text(json.dumps(b_bad, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="parameter mismatch"):
        cert_mod.run_replay(1)

    # 5f. Verify build_phase2_target_matrix dynamically detects a Huber-Wyderka resolution (B5)
    pin_spec = importlib.util.spec_from_file_location(
        "oqp35_ame_phase2_prior_art_pin", SCRIPTS_DIR / "oqp35_ame_phase2_prior_art_pin.py"
    )
    assert pin_spec is not None and pin_spec.loader is not None
    pin_mod = importlib.util.module_from_spec(pin_spec)
    pin_spec.loader.exec_module(pin_mod)
    hw_mut = copy.deepcopy(base_pin["huber_wyderka_table"])
    hw_mut["entries"].append({"D": 16, "n": 22, "exists": "Yes", "const": "test", "comments": "", "refs": ""})
    with pytest.raises(RuntimeError, match="Unexpected Huber-Wyderka resolution"):
        pin_mod.build_phase2_target_matrix(hw_mut, base_pin["github_concurrent_prior_art"], base_pin["arxiv_prior_art"])


def test_full_replay_and_note_check_under_optimize_O() -> None:
    r_replay = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(SCRIPTS_DIR / "oqp35_ame_phase2_certify.py"), "--replay", "--threads", "8"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_replay.returncode == 0, f"Replay failed:\n{r_replay.stdout}\n{r_replay.stderr}"
    assert "REPLAY PASS" in r_replay.stdout

    r_note = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(SCRIPTS_DIR / "render_oqp35_ame_phase2_note.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_note.returncode == 0, f"Note check failed:\n{r_note.stdout}\n{r_note.stderr}"
    assert "CHECK PASS" in r_note.stdout


def test_negative_tamper_controls_c1_and_c2(compiled_engines: tuple[Path, Path], tmp_path: Path) -> None:
    cert_mod = _load_certify_module()
    c1_bin, c2_bin = compiled_engines
    b = cert_mod.strict_load_json(DATA_DIR / "baseline_checks.json")["baselines"][0]  # EQR_18 over GF(25)

    # 1. Single-entry mutation breaking Hermitian unitarity
    A_bad = [row[:] for row in b["A"]]
    A_bad[0][0] = (A_bad[0][0] + 1) % b["field_order"]
    sp1 = tmp_path / "bad_unitary.spec"
    cert_mod.write_spec_mds(sp1, b["p"], b["e"], b["mod_poly"], b["k"], A_bad)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp1), "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject non-unitary matrix"

    # 2. Unitary matrix with zero minor (I_4 over GF(16))
    I4 = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
    sp2 = tmp_path / "zero_minor.spec"
    cert_mod.write_spec_mds(sp2, 2, 4, [1, 1, 0, 0, 1], 4, I4)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp2), "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject zero minor"

    # 3. Reducible modulus polynomial x^2 + 1 = (x+2)(x+3) mod 5
    sp3 = tmp_path / "reducible.spec"
    cert_mod.write_spec_mds(sp3, 5, 2, [1, 0, 1], 4, I4)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp3), "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject reducible modulus polynomial"

    # 4. Out-of-range field element
    A_oor = [row[:] for row in b["A"]]
    A_oor[1][2] = b["field_order"]
    sp4 = tmp_path / "oor.spec"
    cert_mod.write_spec_mds(sp4, b["p"], b["e"], b["mod_poly"], b["k"], A_oor)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp4), "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject out-of-range field element"

    # 5. Trailing garbage token
    sp5 = tmp_path / "trailing.spec"
    cert_mod.write_spec_mds(sp5, b["p"], b["e"], b["mod_poly"], b["k"], b["A"])
    sp5.write_text(sp5.read_text(encoding="utf-8") + "999\n", encoding="utf-8")
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp5), "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject trailing garbage"

    # 6. Wrapped 32-bit overflow scalars, INT_MAX prime, and embedded NUL bytes (B3)
    for label, text in (
        ("wrap_p", "p 4294967301\ne 2\npoly 2 4 1\nk 2\nA\n1 0\n0 1\n"),
        ("wrap_k", "p 5\ne 2\npoly 2 4 1\nk 4294967298\nA\n1 0\n0 1\n"),
        ("big_prime", "p 2147483647\ne 2\npoly 1 0 1\nk 2\nA\n1 0\n0 1\n"),
    ):
        sp_b3 = tmp_path / f"{label}.spec"
        sp_b3.write_text(text, encoding="utf-8")
        for eng in (c1_bin, c2_bin):
            r = subprocess.run([str(eng), "--spec", str(sp_b3), "--threads", "1"], capture_output=True, text=True)
            assert r.returncode != 0 and "runtime error" not in r.stderr, f"{eng.name} failed B3 check {label}"

    valid_spec = tmp_path / "valid_b0.spec"
    cert_mod.write_spec_mds(valid_spec, b["p"], b["e"], b["mod_poly"], b["k"], b["A"])
    valid_bytes = valid_spec.read_bytes()
    for label, bad_bytes in (
        ("nul_in_prime", valid_bytes.replace(b"p 5\n", b"p 5\x00\n", 1)),
        ("nul_in_trailing", valid_bytes + b"\x00"),
    ):
        sp_nul = tmp_path / f"{label}.spec"
        sp_nul.write_bytes(bad_bytes)
        for eng in (c1_bin, c2_bin):
            r = subprocess.run([str(eng), "--spec", str(sp_nul), "--threads", "1"], capture_output=True, text=True)
            assert r.returncode == 2 and "runtime error" not in r.stderr, (
                f"{eng.name} failed to reject {label} with exit 2 (got rc={r.returncode})"
            )


def test_strict_json_crlf_duplicate_key_and_symlink_hardening(tmp_path: Path) -> None:
    cert_mod = _load_certify_module()

    dup_path = tmp_path / "dup.json"
    dup_path.write_text('{"a": 1, "a": 2}\n', encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        cert_mod.strict_load_json(dup_path)

    nan_path = tmp_path / "nan.json"
    nan_path.write_text('{"x": NaN}\n', encoding="utf-8")
    with pytest.raises(ValueError, match="Non-finite"):
        cert_mod.strict_load_json(nan_path)

    crlf_path = tmp_path / "crlf.json"
    crlf_path.write_bytes(b'{"a": 1}\r\n')
    with pytest.raises(ValueError, match="CRLF"):
        cert_mod.strict_load_json(crlf_path)

    target_path = tmp_path / "real.json"
    target_path.write_text('{"ok": true}\n', encoding="utf-8")
    link_path = tmp_path / "link.json"
    link_path.symlink_to(target_path)
    with pytest.raises(ValueError, match="symlink"):
        cert_mod.strict_load_json(link_path)
    with pytest.raises(RuntimeError, match="symlink"):
        cert_mod.atomic_write_json(link_path, {"ok": True})

    # Leading directory symlink check
    real_dir = tmp_path / "real_dir"
    real_dir.mkdir()
    (real_dir / "nested.json").write_text('{"ok": true}\n', encoding="utf-8")
    dir_link = tmp_path / "dir_link"
    dir_link.symlink_to(real_dir)
    with pytest.raises(ValueError, match="symlink"):
        cert_mod.strict_load_json(dir_link / "nested.json")
    with pytest.raises(RuntimeError, match="symlink"):
        cert_mod.atomic_write_json(dir_link / "out.json", {"ok": True})


def test_pthread_create_eagain(compiled_engines: tuple[Path, Path], tmp_path: Path) -> None:
    """Verify both Phase 2 C11 engines fail closed if pthread_create returns EAGAIN."""
    cert_mod = _load_certify_module()
    c1_bin, c2_bin = compiled_engines

    shim_c = tmp_path / "eagain_shim.c"
    shim_so = tmp_path / "libeagain_shim.so"
    shim_c.write_text(
        """
#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <pthread.h>

typedef int (*real_pthread_create_fn)(pthread_t *, const pthread_attr_t *, void *(*)(void *), void *);

int pthread_create(pthread_t *thread, const pthread_attr_t *attr, void *(*start_routine)(void *), void *arg) {
    static int call_count = 0;
    call_count++;
    if (call_count >= 2) {
        return EAGAIN;
    }
    real_pthread_create_fn real_fn = (real_pthread_create_fn)dlsym(RTLD_NEXT, "pthread_create");
    return real_fn(thread, attr, start_routine, arg);
}
""".lstrip(),
        encoding="utf-8",
    )
    build_shim = subprocess.run(
        ["gcc", "-shared", "-fPIC", "-O2", str(shim_c), "-ldl", "-o", str(shim_so)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert build_shim.returncode == 0, f"Failed to build EAGAIN shim: {build_shim.stderr}"

    b = cert_mod.strict_load_json(DATA_DIR / "baseline_checks.json")["baselines"][0]
    sp = tmp_path / "b0.spec"
    cert_mod.write_spec_mds(sp, b["p"], b["e"], b["mod_poly"], b["k"], b["A"])

    env = dict(os.environ)
    env["LD_PRELOAD"] = str(shim_so)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run(
            [str(eng), "--spec", str(sp), "--threads", "3"],
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        assert r.returncode != 0, f"{eng.name} did NOT fail closed on pthread_create EAGAIN"
        assert "pthread_create failed" in r.stderr, f"Missing fail-closed diagnostic in {eng.name}: {r.stderr}"
