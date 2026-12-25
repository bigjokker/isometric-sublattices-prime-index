"""Verify SHA-256 digests listed in SHA256SUMS next to this script.

Python 3.10+ (tested on 3.11.9), standard library only, no network, no file writes.
Rejects omitted, duplicate, malformed, escaping, absolute, backslash, symlink, missing, altered,
and unlisted files inside the package directory, excluding Git metadata and bytecode caches.
"""
import hashlib
import os
import re
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")
if sys.version_info < (3, 10):
    raise RuntimeError(f"Python 3.10+ required; found {sys.version_info[0]}.{sys.version_info[1]}")

REQUIRED = {
    ".gitattributes",
    ".gitignore",
    "arith_core/family.py",
    "CITATION.cff",
    "LICENSE.md",
    "LICENSES/CC-BY-4.0.txt",
    "LICENSES/MIT.txt",
    "README.md",
    "VERIFY.md",
    "arith_core/__init__.py",
    "arith_core/cert_check.py",
    "arith_core/classes.py",
    "arith_core/examples.py",
    "arith_core/fields.py",
    "arith_core/hull_engine.py",
    "arith_core/join400_check.py",
    "arith_core/level2_checks.py",
    "arith_core/linalg.py",
    "arith_core/prime_checks.py",
    "arith_core/rebuild_driver.py",
    "arith_core/sample_check.py",
    "arith_core/subspace_fast.py",
    "arith_core/traps.py",
    "arith_core/weil_types.py",
    "data/certs/CERTS_rank2.json",
    "data/certs/CERTS_rank3.json",
    "data/certs/CERTS_rank4.json",
    "data/reference/KEYS_rank2.json",
    "data/reference/KEYS_rank3.json",
    "data/reference/KEYS_rank4.json",
    "data/reference/KEYS_rank5.json",
    "data/reference/ROWS_rank4.json",
    "data/reference/ROWS_rank5.json",
    "data/samples/NEG_rank2_index7_det171_nonisometric.json",
    "data/samples/NEG_rank3_index5_det99_nonisometric.json",
    "data/samples/NEG_rank5_det400_wrong_mark.json",
    "data/samples/NEG_rank5_h3_damaged_witness.json",
    "data/samples/NEG_rank5_h3_odd_label.json",
    "data/samples/NEG_rank5_h3_wrong_mark.json",
    "data/samples/rank2_index7_det171.json",
    "data/samples/rank3_index5_det99.json",
    "data/samples/rank4_det1156_level2.json",
    "data/samples/rank4_det2116_odd_level2.json",
    "data/samples/rank4_det280_level4.json",
    "data/samples/rank4_diag1135_level1.json",
    "data/samples/rank4_index3_det133.json",
    "data/samples/rank5_cycle_with_line_level2.json",
    "data/samples/rank5_det400_level3.json",
    "data/samples/rank5_h3_level3.json",
    "data/samples/rank5_h3_positive_control_level1.json",
    "data/samples/rank5_h4_level3.json",
    "data/samples/rank5_h5_level3.json",
    "data/samples/rank6_h4_level3.json",
    "data/samples/rank6_h5_level3.json",
    "data/witnesses/five_small.json",
    "data/witnesses/five_verified.json",
    "data/witnesses/level2_minimum.json",
    "data/witnesses/level2_odd.json",
    "data/witnesses/prime_tables.json",
    "data/witnesses/rank3_index5_det99_witness.json",
    "data/witnesses/rank5_parent400_a.json",
    "data/witnesses/rank5_parent400_b.json",
    "data/witnesses/sharp_three.json",
    "data/witnesses/tri_cover.json",
    "data/witnesses/tri_verified.json",
    "expected_output.txt",
    "integrity.py",
    "level4/README.md",
    "level4/__init__.py",
    "level4/cli.py",
    "level4/damage.py",
    "level4/data/lattice-theta-1.2.0-content.json",
    "level4/data/pins.json",
    "level4/enumeration.py",
    "level4/exact.py",
    "level4/external.py",
    "level4/families.py",
    "level4/inputs.py",
    "level4/marked.py",
    "paper.pdf",
    "paper.tex",
    "reader.py",
    "tests/__init__.py",
    "tests/damage.py",
}


def _unsafe_reason(rel):
    if not rel:
        return "empty path"
    if "\\" in rel:
        return "backslash not allowed"
    if rel.startswith("/") or (len(rel) >= 2 and rel[1] == ":"):
        return "absolute or drive path"
    parts = rel.split("/")
    if any(p in ("", ".", "..") for p in parts):
        return "unsafe path component"
    return None


def main() -> int:
    root = Path(__file__).resolve().parent
    sums_path = root / "SHA256SUMS"
    if not sums_path.is_file():
        print("FAIL integrity: SHA256SUMS not found", file=sys.stderr)
        return 2
    checked = 0
    errors = []
    seen = set()
    raw_lines = sums_path.read_text(encoding="utf-8").splitlines()
    for lineno, line in enumerate(raw_lines, 1):
        match = re.fullmatch(r"([0-9a-fA-F]{64})  (.+)", line)
        if match is None:
            errors.append(f"line {lineno}: malformed entry")
            continue
        digest, rel = match.groups()
        unsafe = _unsafe_reason(rel)
        if unsafe is not None:
            errors.append(f"line {lineno}: unsafe path {rel!r} ({unsafe})")
            continue
        if rel in seen:
            errors.append(f"line {lineno}: repeated path {rel!r}")
            continue
        if rel not in REQUIRED:
            errors.append(f"line {lineno}: unexpected path {rel!r}")
            continue
        seen.add(rel)
        target = root / rel
        if target.is_symlink():
            errors.append(f"line {lineno}: symlink not allowed {rel!r}")
            continue
        resolved = target.resolve()
        try:
            resolved.relative_to(root)
        except ValueError:
            errors.append(f"line {lineno}: escaping path {rel!r}")
            continue
        if not resolved.is_file():
            errors.append(f"line {lineno}: missing file {rel}")
            continue
        actual = hashlib.sha256(resolved.read_bytes()).hexdigest()
        if actual != digest.lower():
            errors.append(f"line {lineno}: digest mismatch for {rel} ({actual} != {digest.lower()})")
            continue
        checked += 1
    errors.extend(f"omitted entry: {name}" for name in sorted(REQUIRED - seen))
    # Also reject any unlisted files inside the package tree (excluding __pycache__ bytecode cache)
    present = set()
    for dp, dn, fn in os.walk(root):
        if Path(dp) == root:
            dn[:] = [d for d in dn if d != ".git"]
            fn[:] = [f for f in fn if f != ".git"]
        for d in dn:
            if (Path(dp) / d).is_symlink():
                errors.append(f"symlink directory in package: {d}")
        dn[:] = [d for d in dn if d != "__pycache__"]
        for name in fn:
            p = Path(dp) / name
            rel = p.relative_to(root).as_posix()
            if p.is_symlink():
                errors.append(f"symlink present in package: {rel}")
            present.add(rel)
    for extra in sorted(present - REQUIRED - {"SHA256SUMS"}):
        errors.append(f"unlisted file in package: {extra}")
    if errors:
        for err in errors:
            print(f"FAIL integrity: {err}", file=sys.stderr)
        return 2
    print(f"PASS integrity: {checked} files verified (hash identity only; not a mathematical proof)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
