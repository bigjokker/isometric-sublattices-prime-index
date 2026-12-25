"""Failure tests of the Level 4 checks.

marked_cases(): every marked check is run once on damaged data and must FAIL (a check that cannot fail proves
nothing).  input_cases(): damaged, missing, mislabelled and repacked copies of the two published inputs are built in a
work folder outside the tree; identification must reject exactly the damaged ones, and each case first asserts that
its damage really happened.
"""
import shutil
import zipfile
from fractions import Fraction as Fr
from pathlib import Path

from . import enumeration as E
from . import families as F
from . import inputs as INP
from . import marked as M
from .exact import add, mat, mul, scal, tr


def _bump(Mx, i, j, d=1):
    out = [r[:] for r in Mx]
    out[i][j] += d
    if i != j:
        out[j][i] += d
    return out


def marked_cases():
    cases = [
        ("H0 with one entry changed (2,3)", lambda: M.normalization(H0=_bump(F.H0, 1, 2))),
        ("the paper's 2N with one entry changed", lambda: M.normalization(N2=_bump(F.N2_PAPER, 3, 0))),
        ("V's pullback replaced by the wrong conjugate KHK", lambda: M.period_maps(K=F.KHK())),
        ("label of the pencil with a and b exchanged (0100/0010)", lambda: M.configurations(a105=[0, 1, 0, 0],
                                                                                           b105=[0, 0, 1, 0])),
        ("Conway-Sloane label 1111/1110", lambda: M.configurations(bcs=[1, 1, 1, 0])),
        ("second reflection K replaced by KHK", lambda: M.reflections(K=F.KHK())),
        ("slope census reduced with H and KHK instead of H and HKH", lambda: M.slope_census(second="KHK")),
        ("eleven points with (2,12) replaced by (2,8)",
         lambda: M.eleven_points(eleven=[p for p in F.ELEVEN if p[:2] != (2, 12)] + [(2, 8, 48)])),
        ("784 transport W transposed", lambda: M.transport_784(W=tr(F.W784))),
        ("784 transport W with one entry changed", lambda: M.transport_784(W=_bump(F.W784, 3, 3))),
        ("1600 parent with minimum 5 claimed", lambda: M.parent_1600(minimum_of_H0_half=Fr(5))),
        ("exit table with r = 3 claimed as 2/2/2", lambda: E.exit_table(table={**F.EXIT_TABLE, Fr(3): (2, 2, 2)})),
        ("whole interval searched on [-1, 9]: the search leaves the positive interval",
         lambda: _interval_shifted()),
    ]
    res = []
    for name, fn in cases:
        try:
            r = fn()
            failed = not r["passed"]
            how = "check returned FAIL"
        except Exception as ex:                      # a damaged input may also break an internal assertion
            failed, how = True, "check raised %s" % type(ex).__name__
        res.append({"case": name, "behaved": failed, "how": how})
    return res


def _interval_shifted():
    try:
        return E.whole_interval(hi=Fr(9))
    except Exception:
        return {"passed": False}


def _flip(src, dst, pos=None):
    b = bytearray(Path(src).read_bytes())
    i = len(b) // 2 if pos is None else pos
    b[i] ^= 0x01
    Path(dst).write_bytes(bytes(b))
    return Path(dst).read_bytes() != Path(src).read_bytes()


def _rezip(src, dst, edit, extra=None):
    hit = []
    with zipfile.ZipFile(src) as zi, zipfile.ZipFile(dst, "w", zipfile.ZIP_DEFLATED) as zo:
        for info in zi.infolist():
            if info.is_dir():
                continue
            r = edit(info.filename, zi.read(info.filename))
            if r is None or r[0] != info.filename or r[1] is not None and r[1] != zi.read(info.filename):
                hit.append(info.filename)
            if r is not None:
                zo.writestr(r[0], r[1])
        for n, d in (extra or []):
            zo.writestr(n, d)
            hit.append(n)
    return hit


def input_cases(index_two, lattice_theta, work):
    pins, man = INP.load_pins()
    w = Path(work)
    w.mkdir(parents=True, exist_ok=False)
    out = []

    def case(name, damaged_ok, fn, expect_accept, expect_text):
        if not damaged_ok:
            out.append({"case": name, "behaved": False, "how": "the damage did not happen"})
            return
        acc, why = fn()
        ok = acc == expect_accept and all(t in why for t in expect_text)
        out.append({"case": name, "behaved": ok, "verdict": ("ACCEPT " if acc else "REJECT ") + why[:200]})

    it = lambda p: INP.identify_index_two(p, pins)
    lt = lambda p: INP.identify_lattice_theta(p, pins, man)[:2]
    case("C1 control: the published IndexTwo file", True, lambda: it(index_two), True, ["accepted"])
    case("C2 control: the supplied lattice-theta archive", True, lambda: lt(lattice_theta), True, ["accepted by content"])
    case("M1 missing: no IndexTwo file at the path", True, lambda: it(w / "absent.zip"), False, ["missing input"])
    case("M2 missing: no lattice-theta file at the path", True, lambda: lt(w / "absent.zip"), False, ["missing input"])
    case("M3 changed: one byte of the IndexTwo file", _flip(index_two, w / "it_flip.zip"),
         lambda: it(w / "it_flip.zip"), False, ["is not the published IndexTwo file"])
    hit = _rezip(index_two, w / "it_repacked.zip", lambda n, d: (n, d))
    case("M4 repacked: the IndexTwo members in a new zip", (w / "it_repacked.zip").read_bytes() != Path(index_two).read_bytes(),
         lambda: it(w / "it_repacked.zip"), False, ["is not the published IndexTwo file"])
    shutil.copyfile(index_two, w / "renamed-index-two.zip")
    case("C3 control: the exact IndexTwo bytes under another file name", True,
         lambda: it(w / "renamed-index-two.zip"), True, ["accepted", "file name differs"])
    target = "code/verify_rank4_parity.py"
    hit = _rezip(lattice_theta, w / "lt_changed.zip",
                 lambda n, d: (n, d + b"\n# changed\n") if n.endswith("/" + target) else (n, d))
    case("M5 changed: one file inside the lattice-theta archive (%s)" % target, len(hit) == 1,
         lambda: lt(w / "lt_changed.zip"), False, ["1 changed"])
    hit = _rezip(lattice_theta, w / "lt_missing.zip",
                 lambda n, d: None if n.endswith("/papers/rank-four-follow-up-results.md") else (n, d))
    case("M6 missing member: lattice-theta without the Theorem D text", len(hit) == 1,
         lambda: lt(w / "lt_missing.zip"), False, ["1 missing"])
    hit = _rezip(lattice_theta, w / "lt_renamed.zip",
                 lambda n, d: (n.replace("verify_rank4_parity.py", "verify_rank4_parity_v2.py"), d)
                 if n.endswith("/" + target) else (n, d))
    case("M7 renamed member: one lattice-theta file under another name", len(hit) == 1,
         lambda: lt(w / "lt_renamed.zip"), False, ["1 missing", "1 extra"])
    with zipfile.ZipFile(lattice_theta) as z:
        top = z.namelist()[0].split("/")[0]
    hit = _rezip(lattice_theta, w / "lt_extra.zip", lambda n, d: (n, d), extra=[(top + "/extra.txt", b"x\n")])
    case("M8 extra member: one file added to lattice-theta", len(hit) == 1, lambda: lt(w / "lt_extra.zip"), False,
         ["1 extra"])
    hit = _rezip(lattice_theta, w / "lt_unsafe.zip", lambda n, d: (n, d), extra=[(top + "/../escape.txt", b"x\n")])
    case("M9 unsafe path: a member with a parent reference", len(hit) == 1, lambda: lt(w / "lt_unsafe.zip"), False,
         ["not a usable archive"])
    case("M10 mislabelled: lattice-theta in the IndexTwo slot", True, lambda: it(lattice_theta), False, ["mislabelled"])
    case("M11 mislabelled: IndexTwo in the lattice-theta slot", True, lambda: lt(index_two), False, ["mislabelled"])
    hit = _rezip(lattice_theta, w / "lt_container.zip", lambda n, d: (n, d))
    case("C4 control: lattice-theta repacked into another container (same content)",
         (w / "lt_container.zip").read_bytes() != Path(lattice_theta).read_bytes(),
         lambda: lt(w / "lt_container.zip"), True, ["accepted by content", "another container"])
    return out
