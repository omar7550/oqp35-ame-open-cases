"""Comprehensive verification and tamper-resistance test suite for IQOQI OQP #35 AME artifacts."""

from __future__ import annotations

import ast
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = REPO_ROOT / "scripts"
DATA_DIR = REPO_ROOT / "data" / "oqp35_ame"
NOTE_PATH = REPO_ROOT / "docs" / "oqp35_ame_open_cases_note.pdf"

NON_TEST_PY_SCRIPTS = [
    SCRIPTS_DIR / "oqp35_ame_prior_art_pin.py",
    SCRIPTS_DIR / "oqp35_ame_certify.py",
    SCRIPTS_DIR / "render_oqp35_ame_note.py",
]

COMMITTED_DELIVERABLES = [
    *NON_TEST_PY_SCRIPTS,
    SCRIPTS_DIR / "oqp35_ame_verify_c1.c",
    SCRIPTS_DIR / "oqp35_ame_verify_c2.c",
    SCRIPTS_DIR / "oqp35_ame_search.c",
    DATA_DIR / "prior_art_pin.json",
    DATA_DIR / "baseline_checks.json",
    DATA_DIR / "ame_certificates.json",
    NOTE_PATH,
]


def _load_certify_module() -> Any:
    spec = importlib.util.spec_from_file_location("oqp35_ame_certify", SCRIPTS_DIR / "oqp35_ame_certify.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def compiled_engines(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, Path]:
    cert_mod = _load_certify_module()
    build_dir = tmp_path_factory.mktemp("oqp35_bins")
    return cert_mod.compile_engines(build_dir)


def test_zero_asserts_in_non_test_python() -> None:
    for path in NON_TEST_PY_SCRIPTS:
        tree = ast.parse(path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8"), filename=str(path))
        asserts = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
        assert len(asserts) == 0, f"Found {len(asserts)} assert statement(s) in {path.name}"


def test_hygiene_lf_only_and_no_path_or_metadata_leaks() -> None:
    forbidden_substrings = [
        "/home/",
        "/Users/",
        "/tmp/",
        "Co-Authored-By",
    ]
    for path in COMMITTED_DELIVERABLES:
        assert path.is_file() and not path.is_symlink(), f"Missing deliverable: {path}"
        raw = path.read_bytes()
        assert (str(path).endswith(".pdf") if "path" in locals() else (str(p).endswith(".pdf") if "p" in locals() else False)) or b"\r" not in raw, f"CRLF line ending found in {path.name}"
        text = raw.decode("latin-1" if str(path).endswith(".pdf") else "utf-8")
        for tok in forbidden_substrings:
            assert tok not in text, f"Forbidden token {tok!r} leaked in {path.name}"


def test_prior_art_pin_and_tier1_openness_boundaries() -> None:
    cert_mod = _load_certify_module()
    pin = cert_mod.strict_load_json(DATA_DIR / "prior_art_pin.json")
    certs = cert_mod.strict_load_json(DATA_DIR / "ame_certificates.json")

    assert pin["huber_wyderka_table"]["entry_count"] >= 500
    assert len(pin["arxiv_prior_art"]) >= 10
    mizopl = pin["github_concurrent_prior_art"]
    assert mizopl["max_n_covered"] == 20
    mizopl_cells = {(c["n"], c["d"]) for c in mizopl["positive_cells_covered"]}

    # Verify Tier-1 AME(21, 16) is strictly beyond all prior art
    g21 = next(g for g in certs["graph_state_certificates"] if g["id"] == "AME_21_16_galois_circulant")
    assert g21["tier"] == "tier1_universally_open"
    assert g21["n"] == 21 and g21["d"] == 16
    assert g21["n"] > g21["d"]  # strictly beyond GRS n <= q
    assert g21["n"] > 18  # strictly beyond Grassl-Rotteler 1502.05267
    assert g21["n"] > mizopl["max_n_covered"]  # strictly beyond mizopl n <= 20
    assert (21, 16) not in mizopl_cells

    # Verify Tier-1 coupled families strictly beat arXiv:2611.17216 thresholds
    pandya_thresholds = pin["explicit_exclusions_beyond_huber_table"]["arXiv:2611.17216"]["explicit_q_thresholds"]
    for cw in certs["coupled_family_certificates"]:
        n_key = str(cw["N"])
        assert cw["tier"] == "tier1_threshold_improvement"
        assert cw["concrete_q"] < pandya_thresholds[n_key]
        assert cw["new_q_threshold"] < pandya_thresholds[n_key]
        assert cw["binary_isotropic_code"]["K"] <= cw["concrete_q"]
        assert (cw["N"], cw["concrete_d"]) not in mizopl_cells

    # Verify exact rational Shadow-LP certificates are replay-checked and reject tamper
    assert len(certs["exact_shadow_lp_certificates"]) == 5
    for srec in certs["exact_shadow_lp_certificates"]:
        assert cert_mod.verify_shadow_lp_certificate(srec) == srec["certification"]
    bad_s = json.loads(json.dumps(certs["exact_shadow_lp_certificates"][0]))
    bad_s["exact_lp_optimum"] = "10241/11"
    with pytest.raises(RuntimeError):
        cert_mod.verify_shadow_lp_certificate(bad_s)


def test_replay_rejects_shadow_lp_deletion_and_duplication(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    cert_mod = _load_certify_module()
    for fname in ("prior_art_pin.json", "baseline_checks.json", "ame_certificates.json"):
        (tmp_path / fname).write_bytes((DATA_DIR / fname).read_bytes())

    monkeypatch.setattr(cert_mod, "DATA_DIR", tmp_path)

    # 1. Deleting N=13 must fail replay
    certs_del = cert_mod.strict_load_json(tmp_path / "ame_certificates.json")
    certs_del["exact_shadow_lp_certificates"] = [
        s for s in certs_del["exact_shadow_lp_certificates"] if s["N"] != 13
    ]
    (tmp_path / "ame_certificates.json").write_text(json.dumps(certs_del, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="exact_shadow_lp portfolio mismatch"):
        cert_mod.run_replay(1)

    # 2. Replacing N=13 with a duplicate of N=15 must fail replay
    certs_dup = cert_mod.strict_load_json(DATA_DIR / "ame_certificates.json")
    certs_dup["exact_shadow_lp_certificates"][0] = certs_dup["exact_shadow_lp_certificates"][1]
    (tmp_path / "ame_certificates.json").write_text(json.dumps(certs_dup, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="exact_shadow_lp portfolio mismatch"):
        cert_mod.run_replay(1)


def test_full_replay_and_note_check_under_optimize_O() -> None:
    r_replay = subprocess.run(
        [sys.executable, "-O", str(SCRIPTS_DIR / "oqp35_ame_certify.py"), "--replay", "--threads", "3"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_replay.returncode == 0, f"Replay failed:\n{r_replay.stdout}\n{r_replay.stderr}"
    assert "REPLAY PASS" in r_replay.stdout

    r_note = subprocess.run(
        [sys.executable, "-O", str(SCRIPTS_DIR / "render_oqp35_ame_note.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r_note.returncode == 0, f"Note check failed:\n{r_note.stdout}\n{r_note.stderr}"
    assert "CHECK PASS" in r_note.stdout


def test_negative_tamper_controls_mds(compiled_engines: tuple[Path, Path], tmp_path: Path) -> None:
    cert_mod = _load_certify_module()
    c1_bin, c2_bin = compiled_engines
    baselines = cert_mod.strict_load_json(DATA_DIR / "baseline_checks.json")["baselines"]
    b = baselines[0]  # [14, 7, 8]_49

    # 1. Single-entry mutation breaking Hermitian unitarity
    A_bad_unitary = [row[:] for row in b["A"]]
    A_bad_unitary[0][0] = (A_bad_unitary[0][0] + 1) % (b["p"] ** b["e"])
    sp1 = tmp_path / "mds_bad_unitary.spec"
    cert_mod.write_spec_mds(sp1, b["p"], b["e"], b["mod_poly"], b["k"], A_bad_unitary)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp1), "--mode", "mds", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject non-unitary MDS matrix"

    # 2. Unitary matrix with zero minor: identity matrix I_4 over GF(16) (char 2: I*I^dag = I = -I, but off-diag = 0)
    I4 = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
    sp2 = tmp_path / "mds_zero_minor.spec"
    cert_mod.write_spec_mds(sp2, 2, 4, [1, 1, 0, 0, 1], 4, I4)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp2), "--mode", "mds", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject unitary matrix with zero minors"

    # 3. Reducible modulus polynomial: x^2 + 1 = (x+2)(x+3) mod 5
    sp3 = tmp_path / "mds_reducible.spec"
    cert_mod.write_spec_mds(sp3, 5, 2, [1, 0, 1], 4, I4)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp3), "--mode", "mds", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject reducible modulus polynomial"

    # 4. Out-of-range field element
    A_oor = [row[:] for row in b["A"]]
    A_oor[1][2] = b["p"] ** b["e"]
    sp4 = tmp_path / "mds_oor.spec"
    cert_mod.write_spec_mds(sp4, b["p"], b["e"], b["mod_poly"], b["k"], A_oor)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp4), "--mode", "mds", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject out-of-range field element"

    # 5. Trailing garbage token
    sp5 = tmp_path / "mds_trailing.spec"
    cert_mod.write_spec_mds(sp5, b["p"], b["e"], b["mod_poly"], b["k"], b["A"])
    sp5.write_text(sp5.read_text(encoding="utf-8") + "999\n", encoding="utf-8")
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp5), "--mode", "mds", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject trailing garbage"


def test_negative_tamper_controls_graph(compiled_engines: tuple[Path, Path], tmp_path: Path) -> None:
    cert_mod = _load_certify_module()
    c1_bin, c2_bin = compiled_engines
    certs = cert_mod.strict_load_json(DATA_DIR / "ame_certificates.json")
    g15 = next(g for g in certs["graph_state_certificates"] if g["id"] == "AME_15_8_circulant")

    # 1. Break symmetry Gamma[0][1] != Gamma[1][0]
    G_asym = [row[:] for row in g15["Gamma"]]
    G_asym[0][1] ^= 1
    sp1 = tmp_path / "graph_asym.spec"
    cert_mod.write_spec_graph(sp1, g15["p"], g15["e"], g15["mod_poly"], g15["n"], G_asym)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp1), "--mode", "graph", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject asymmetric graph matrix"

    # 2. Nonzero diagonal in char 2
    G_diag = [row[:] for row in g15["Gamma"]]
    G_diag[3][3] = 1
    sp2 = tmp_path / "graph_diag.spec"
    cert_mod.write_spec_graph(sp2, g15["p"], g15["e"], g15["mod_poly"], g15["n"], G_diag)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp2), "--mode", "graph", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject nonzero char-2 diagonal"

    # 3. Symmetric zero-diagonal matrix with rank-deficient cut (zero out vertex 0)
    G_rank = [row[:] for row in g15["Gamma"]]
    for j in range(g15["n"]):
        G_rank[0][j] = 0
        G_rank[j][0] = 0
    sp3 = tmp_path / "graph_rankdef.spec"
    cert_mod.write_spec_graph(sp3, g15["p"], g15["e"], g15["mod_poly"], g15["n"], G_rank)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp3), "--mode", "graph", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject rank-deficient graph state"


def test_negative_tamper_controls_iso(compiled_engines: tuple[Path, Path], tmp_path: Path) -> None:
    cert_mod = _load_certify_module()
    c1_bin, c2_bin = compiled_engines
    certs = cert_mod.strict_load_json(DATA_DIR / "ame_certificates.json")
    iso = certs["coupled_family_certificates"][0]["binary_isotropic_code"]  # N=19, r=12, d=10

    # 1. Break isotropy by flipping a bit so row 0 and row 1 anticommute
    gens_noncomm = [pair[:] for pair in iso["generators"]]
    # Find a bit position where row 1 has z=1, flip x on row 0
    bit_pos = (gens_noncomm[1][1] & -gens_noncomm[1][1]).bit_length() - 1
    gens_noncomm[0][0] ^= 1 << bit_pos
    sp1 = tmp_path / "iso_noncomm.spec"
    cert_mod.write_spec_iso(sp1, iso["N"], iso["r"], iso["d_min"], gens_noncomm)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp1), "--mode", "iso", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject non-commuting iso generators"

    # 2. Break full rank (duplicate generator)
    gens_dup = [pair[:] for pair in iso["generators"]]
    gens_dup[-1] = gens_dup[0][:]
    sp2 = tmp_path / "iso_rankdef.spec"
    cert_mod.write_spec_iso(sp2, iso["N"], iso["r"], iso["d_min"], gens_dup)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp2), "--mode", "iso", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject rank-deficient iso generators"

    # 3. Demand impossible d_min = 11 on (19, 2^12, 10)
    sp3 = tmp_path / "iso_lowwt.spec"
    cert_mod.write_spec_iso(sp3, iso["N"], iso["r"], iso["d_min"] + 1, iso["generators"])
    for eng in (c1_bin, c2_bin):
        r = subprocess.run([str(eng), "--spec", str(sp3), "--mode", "iso", "--threads", "2"], capture_output=True, text=True)
        assert r.returncode != 0, f"{eng.name} failed to reject min_wt < d_required"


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


def test_pthread_create_eagain(compiled_engines: tuple[Path, Path], tmp_path: Path) -> None:
    """Verify both C11 engines fail closed (non-zero exit) if pthread_create returns EAGAIN."""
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

    certs = cert_mod.strict_load_json(DATA_DIR / "ame_certificates.json")
    g15 = next(g for g in certs["graph_state_certificates"] if g["id"] == "AME_15_8_circulant")
    sp = tmp_path / "g15.spec"
    cert_mod.write_spec_graph(sp, g15["p"], g15["e"], g15["mod_poly"], g15["n"], g15["Gamma"])

    env = dict(os.environ)
    env["LD_PRELOAD"] = str(shim_so)
    for eng in (c1_bin, c2_bin):
        r = subprocess.run(
            [str(eng), "--spec", str(sp), "--mode", "graph", "--threads", "3"],
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        assert r.returncode != 0, f"{eng.name} did NOT fail closed on pthread_create EAGAIN"
        assert "pthread_create failed" in r.stderr, f"Missing fail-closed diagnostic in {eng.name}: {r.stderr}"
