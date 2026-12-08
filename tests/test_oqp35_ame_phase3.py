"""Tamper-resistant verification & hardening test suite for IQOQI OQP #35 Phase 3."""

from __future__ import annotations

import ast
import importlib.util
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data" / "oqp35_ame_phase3"
SCRIPTS_DIR = REPO_ROOT / "scripts"
NOTE_PATH = REPO_ROOT / "docs" / "oqp35_ame_phase3_note.pdf"

PHASE3_PY_SCRIPTS = [
    SCRIPTS_DIR / "oqp35_ame_phase3_prior_art_pin.py",
    SCRIPTS_DIR / "oqp35_ame_phase3_certify.py",
    SCRIPTS_DIR / "render_oqp35_ame_phase3_note.py",
]
PHASE3_ALL_TRACKED_FILES = [
    *PHASE3_PY_SCRIPTS,
    SCRIPTS_DIR / "oqp35_ame_phase3_verify_c1.c",
    SCRIPTS_DIR / "oqp35_ame_phase3_verify_c2.c",
    DATA_DIR / "prior_art_pin.json",
    DATA_DIR / "baseline_checks.json",
    DATA_DIR / "ame_phase3_certificates.json",
    NOTE_PATH,
]


def _load_certify_module() -> Any:
    spec = importlib.util.spec_from_file_location("oqp35_p3_cert", SCRIPTS_DIR / "oqp35_ame_phase3_certify.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def compiled_engines(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, Path]:
    cert = _load_certify_module()
    td = tmp_path_factory.mktemp("oqp35_p3_bins")
    c1 = td / "verify_c1"
    c2 = td / "verify_c2"
    cert.compile_engine(cert.C1_SRC, c1)
    cert.compile_engine(cert.C2_SRC, c2)
    return c1, c2


def test_no_ast_assert_in_phase3_scripts() -> None:
    for script in PHASE3_PY_SCRIPTS:
        tree = ast.parse(script.read_text(encoding="utf-8"), filename=str(script))
        asserts = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
        assert asserts == [], f"Forbidden ast.Assert found in {script.name}: lines {[n.lineno for n in asserts]}"


def test_no_host_or_tmp_paths_and_lf_only() -> None:
    for path in PHASE3_ALL_TRACKED_FILES:
        raw = path.read_bytes()
        if path.suffix == ".pdf":
            assert raw.startswith(b"%PDF-") and len(raw) >= 1024, f"Invalid PDF deliverable: {path}"
            continue
        assert b"\r" not in raw, f"CRLF detected in {path}"
        assert b"\x00" not in raw, f"NUL byte detected in {path}"
        text = raw.decode("utf-8")
        assert "/home/" not in text, f"Host /home/ path leaked into {path}"
        assert "/Users/" not in text, f"Host /Users/ path leaked into {path}"
        assert "/tmp/" not in text, f"/tmp/ path leaked into {path}"


def test_prior_art_pin_dynamically_open_and_disjoint() -> None:
    cert = _load_certify_module()
    pin = cert.load_json_strict(DATA_DIR / "prior_art_pin.json")
    assert pin["schema_version"] == "oqp35_ame_phase3_prior_art_pin_v1"
    statuses = pin["target_cell_statuses"]
    assert len(statuses) == 16
    dims = {row["D"] for row in statuses}
    assert dims == {5, 7, 8, 9, 11}
    assert 16 not in dims
    for row in statuses:
        assert row["n"] <= 26
        assert row["huber_wyderka_status"].startswith("open")
        assert row["covered_by_2609_11796v2"] is False
        assert row["unresolved_in_pinned_sources"] is True


def test_strict_json_loader_rejects_malformed_inputs(tmp_path: Path) -> None:
    cert = _load_certify_module()
    bad_cases = {
        "dup_keys.json": b'{"a": 1, "a": 2}\n',
        "nan.json": b'{"a": NaN}\n',
        "inf.json": b'{"a": Infinity}\n',
        "float.json": b'{"a": 1.5}\n',
        "big_exp.json": b'{"a": 1e400}\n',
        "crlf.json": b'{"a": 1}\r\n',
        "nul.json": b'{"a": 1}\x00\n',
    }
    for name, payload in bad_cases.items():
        p = tmp_path / name
        p.write_bytes(payload)
        with pytest.raises(RuntimeError):
            cert.load_json_strict(p)

    real_ok = tmp_path / "ok.json"
    real_ok.write_bytes(b'{"a": 1}\n')
    assert cert.load_json_strict(real_ok) == {"a": 1}

    sym = tmp_path / "sym.json"
    sym.symlink_to(real_ok)
    with pytest.raises(RuntimeError):
        cert.load_json_strict(sym)


def test_strict_type_eq_rejects_bool_for_int() -> None:
    cert = _load_certify_module()
    assert cert.strict_type_eq({"x": [1, 0]}, {"x": [1, 0]}) is True
    assert cert.strict_type_eq({"x": [True, 0]}, {"x": [1, 0]}) is False
    assert cert.strict_type_eq({"x": [1, False]}, {"x": [1, 0]}) is False
    assert cert.strict_type_eq(True, 1) is False


def test_builders_reject_bool_parameters() -> None:
    cert = _load_certify_module()
    with pytest.raises(RuntimeError):
        cert.FiniteField(True, 6, [1, 1, 0, 0, 0, 0, 1])
    with pytest.raises(RuntimeError):
        cert.build_circulant_mds([True, 2, 3])
    with pytest.raises(RuntimeError):
        cert.build_bordered_circulant(True, 1, 2, [3, 4])
    gf64 = cert.FiniteField(2, 6, [1, 1, 0, 0, 0, 0, 1])
    with pytest.raises(RuntimeError):
        cert.build_char2_additive_cauchy_record(gf64, [0, True, 14, 15, 22, 23, 24, 25], 34, [0, 0, 0, 0], [0, 0, 0, 0])


def test_full_replay_and_note_check_under_O_Werror() -> None:
    r1 = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(SCRIPTS_DIR / "oqp35_ame_phase3_certify.py"), "--replay", "--threads", "8"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r1.returncode == 0, f"Replay failed:\nSTDOUT:\n{r1.stdout}\nSTDERR:\n{r1.stderr}"
    assert "PASS" in r1.stdout

    r2 = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(SCRIPTS_DIR / "render_oqp35_ame_phase3_note.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r2.returncode == 0, f"Note --check failed:\nSTDOUT:\n{r2.stdout}\nSTDERR:\n{r2.stderr}"
    assert "PASS" in r2.stdout


def test_c1_c2_reject_tampered_spec_and_bad_cli(compiled_engines: tuple[Path, Path], tmp_path: Path) -> None:
    cert = _load_certify_module()
    c1_bin, c2_bin = compiled_engines
    b0 = cert.load_json_strict(DATA_DIR / "baseline_checks.json")["baselines"][0]
    good_spec = cert.format_spec(b0["p"], b0["e"], b0["mod_poly"], b0["k"], b0["A"])

    # 1. Tamper 1 entry of A -> non-unitary -> both C1 and C2 must reject
    bad_A = [row[:] for row in b0["A"]]
    bad_A[0][0] ^= 1
    sp_bad_mat = tmp_path / "bad_mat.spec"
    sp_bad_mat.write_text(cert.format_spec(b0["p"], b0["e"], b0["mod_poly"], b0["k"], bad_A), encoding="utf-8", newline="\n")

    # 2. Reducible polynomial x^6 + 1 over F_2
    sp_red = tmp_path / "red.spec"
    sp_red.write_text(cert.format_spec(2, 6, [1, 0, 0, 0, 0, 0, 1], b0["k"], b0["A"]), encoding="utf-8", newline="\n")

    # 3. CRLF, NUL, and trailing garbage
    sp_crlf = tmp_path / "crlf.spec"
    sp_crlf.write_bytes(good_spec.replace("\n", "\r\n").encode("utf-8"))
    sp_nul = tmp_path / "nul.spec"
    sp_nul.write_bytes(good_spec.encode("utf-8") + b"\x00")
    sp_garb = tmp_path / "garb.spec"
    sp_garb.write_text(good_spec + "999\n", encoding="utf-8", newline="\n")
    sp_good = tmp_path / "good.spec"
    sp_good.write_text(good_spec, encoding="utf-8", newline="\n")

    for eng in (c1_bin, c2_bin):
        for bad_sp in (sp_bad_mat, sp_red, sp_crlf, sp_nul, sp_garb):
            r = subprocess.run([str(eng), "--spec", str(bad_sp), "--threads", "2"], capture_output=True, text=True, check=False)
            assert r.returncode != 0, f"{eng.name} unexpectedly accepted {bad_sp.name}"
        for bad_t in ("0", "999", "-1", "abc", "18446744073709551616"):
            r = subprocess.run([str(eng), "--spec", str(sp_good), "--threads", bad_t], capture_output=True, text=True, check=False)
            assert r.returncode == 2, f"{eng.name} did not reject --threads {bad_t} with rc=2 (got {r.returncode})"


def test_c1_c2_exact_parity_on_ame16_8_record_and_tamper_detection(
    compiled_engines: tuple[Path, Path], tmp_path: Path
) -> None:
    cert = _load_certify_module()
    c1_bin, c2_bin = compiled_engines
    rec = cert.load_json_strict(DATA_DIR / "ame_phase3_certificates.json")["ame_16_8_near_mds_record"]
    spec_txt = cert.format_spec(rec["p"], rec["e"], rec["mod_poly"], rec["k"], rec["A"])
    sp = tmp_path / "rec.spec"
    sp.write_text(spec_txt, encoding="utf-8", newline="\n")

    # Without --allow-nonzero, both C1 and C2 MUST fail (since minor_failures = 34 != 0 — honest near-MDS!)
    for eng in (c1_bin, c2_bin):
        r_strict = subprocess.run([str(eng), "--spec", str(sp), "--threads", "4"], capture_output=True, text=True, check=False)
        assert r_strict.returncode == 1, f"{eng.name} must return FAIL on nonzero minor_failures without --allow-nonzero"

    # With --allow-nonzero, both C1 and C2 report exact matching minor counts
    c1_out = cert.run_c_mds(c1_bin, spec_txt, 4, allow_nonzero=True)
    c2_out = cert.run_c_mds(c2_bin, spec_txt, 4, allow_nonzero=True)
    assert c1_out["minors_checked"] == c2_out["minors_checked"] == 12870
    assert c1_out["minor_failures"] == c2_out["minor_failures"] == 34
    assert (c1_out["f1"], c1_out["f2"], c1_out["f3"], c1_out["f4"]) == (0, 0, 16, 2)
    assert (c2_out["f1"], c2_out["f2"], c2_out["f3"], c2_out["f4"]) == (0, 0, 16, 2)


def test_pthread_create_eagain(compiled_engines: tuple[Path, Path], tmp_path: Path) -> None:
    """Verify both Phase 3 C11 engines fail closed cleanly if pthread_create returns EAGAIN."""
    cert = _load_certify_module()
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
        newline="\n",
    )
    build_shim = subprocess.run(
        ["gcc", "-shared", "-fPIC", "-O2", str(shim_c), "-ldl", "-o", str(shim_so)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert build_shim.returncode == 0, f"Failed to build EAGAIN shim: {build_shim.stderr}"

    b0 = cert.load_json_strict(DATA_DIR / "baseline_checks.json")["baselines"][0]
    sp = tmp_path / "b0.spec"
    sp.write_text(cert.format_spec(b0["p"], b0["e"], b0["mod_poly"], b0["k"], b0["A"]), encoding="utf-8", newline="\n")

    env = dict(os.environ)
    env["LD_PRELOAD"] = str(shim_so)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run(
            [str(eng), "--spec", str(sp), "--threads", "3"],
            env=env,
            capture_output=True,
            text=True,
            check=False,
            timeout=15,
        )
        assert r.returncode == 1, f"{eng.name} did not fail closed on EAGAIN (rc={r.returncode})"
        assert "pthread_create failed" in r.stderr, f"{eng.name} missing clean error message on stderr: {r.stderr}"


def test_gfm_note_honesty_and_no_unescaped_math_pipes() -> None:
    cert = _load_certify_module()
    spec = importlib.util.spec_from_file_location("oqp35_p3_render", SCRIPTS_DIR / "render_oqp35_ame_phase3_note.py")
    assert spec is not None and spec.loader is not None
    ren = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ren)
    prior_art = cert.load_json_strict(DATA_DIR / "prior_art_pin.json")
    certs = cert.load_json_strict(DATA_DIR / "ame_phase3_certificates.json")
    baselines = cert.load_json_strict(DATA_DIR / "baseline_checks.json")
    assert certs["positive_open_cells_resolved"] == 0
    note = ren.render_note(prior_art, certs, baselines)
    assert "New zero-failure open-cell AME witnesses resolved" in note
    assert "`0`" in note
    # Check every GFM table header & row for uniform column count and no unescaped '|' inside $...$ math
    expected_cols: int | None = None
    for lineno, line in enumerate(note.splitlines(), start=1):
        if line.startswith("|"):
            cells = line.split("|")[1:-1]
            if expected_cols is None:
                expected_cols = len(cells)
            else:
                assert len(cells) == expected_cols, f"GFM table column mismatch on line {lineno}: {line}"
            for cell in cells:
                assert cell.count("$") % 2 == 0, f"Unescaped pipe inside math in table line {lineno}: {line}"
        else:
            expected_cols = None
