"""Rebuild and common-group statistics driver linking hull_engine and standalone cert_check.

workers counts EXTRA worker processes beside the driver (total processes = workers + 1).
Derived from the prior internal rebuild and quotes scripts (MIT license).
"""
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from multiprocessing import Pool
from pathlib import Path
from . import cert_check as rd
from . import hull_engine as E
from . import linalg as L
from . import fields as NF
from . import weil_types as T

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")


class Defect(AssertionError):
    pass


def need(cond, msg):
    if not cond:
        raise Defect(msg)


def matrix(a):
    return [[Q(x) for x in r] for r in a]


def identindex(Z):
    return rd.integral(Z) and abs(rd.determinant(Z)) == 1


def digest(keys):
    return hashlib.sha256(json.dumps(sorted([[list(r) for r in k] for k in keys])).encode()).hexdigest()


def except5(t):
    q = [u[0] for k, u in t if k == "Q"]
    return len(t) == 3 and len(q) == 2 and q[0] == q[1] and q[0] in (-2, 0, 2) and sum(k == "L" for k, _ in t) == 1


def _rebuild_work(job):
    n, t, certs = job
    results = []
    for c in E.class_tuples(t):
        name = E.row_name(t, c)
        R = E.Row(t, c)
        Ms = E.enumerate_prefiltered(R)
        keys = [NF.hnf_key(M) for M in Ms]
        need(len(set(keys)) == len(keys), "generator produced a duplicated module in " + name)
        need(all(R.saturated(M) and R.index_g(M) == 2 for M in Ms), "unsaturated or wrong index module in " + name)
        counts = Counter()
        if n < 5:
            support = set(keys)
            bound = set()
            Li = L.inv(R.LamP)
            for z in certs.get(name, []):
                V = matrix(z["M_pow"])
                U = L.mmul(Li, V)
                need(rd.integral(U), "certificate module not inside the hull: " + z["id"])
                k = NF.hnf_key(U)
                need(k not in bound, "certificate bound twice to one module: " + z["id"])
                need(k in support, "certificate module is not a generated module of its row: " + z["id"])
                bound.add(k)
                need(L.mmul(R.gP, V) == L.mmul(V, matrix(z["g"])), "certificate g is not the row operator: " + z["id"])
                need(L.mmul(L.tr(V), L.mmul(R.Q0P, V)) == matrix(z["P"]), "certificate form mismatch: " + z["id"])
                ok, msg = rd.check(z)
                need(ok, "reader rejects %s: %s" % (z["id"], msg))
                counts[z["kind"]] += 1
                if z["kind"] == "cycle":
                    need(
                        len(t) == 2 and t[0] == t[1] and t[0] in [("Q", (-2,)), ("Q", (2,))],
                        "cycle certificate outside the pure Eisenstein types: " + z["id"],
                    )
            need(bound == support, "generated module without certificate in %s (%d unbound)" % (name, len(support - bound)))
        elif except5(t):
            counts["exempt"] = len(Ms)
        elif Ms:
            R.compute_U()
            Bs = rd.g_invariant_forms(matrix(R.g))
            assert rd.positive_definite(R.Q0) and rd.mm(rd.T(R.g), rd.mm(R.Q0, R.g)) == R.Q0
            W = []
            for a in R.U:
                assert identindex(a)
                assert all(rd.mm(rd.T(a), rd.mm(H, a)) == H for H in Bs)
                W.append((a, L.mmul(R.g, L.mmul(a, R.g))))
            for M in Ms:
                I = L.inv(M)

                def stable(A):
                    return rd.integral(L.mmul(I, L.mmul(A, M)))

                need(any(stable(a) and stable(gag) for a, gag in W), "no exchange in " + name)
                counts["exchange"] += 1
        assert sum(counts.values()) == len(Ms)
        results.append((name, R.N, len(Ms), digest(keys), dict(counts)))
    return n, results


def load_refs(refdir, n, filt):
    data = json.loads((Path(refdir) / ("KEYS_rank%d.json" % n)).read_bytes())
    need(data["rank"] == n, "key reference of the wrong rank")
    out = {}
    for r in data["rows"]:
        need(r["row"] not in out, "duplicated reference row: " + r["row"])
        out[r["row"]] = (r["N"], r["count"], r["keys_sha256"])
    if filt:
        out = {k: v for k, v in out.items() if k.split(" | classes")[0] in filt}
    return out, data


def run_rebuild(workers, ranks, certdir, refdir, filt="", verbose=True):
    need(workers > 0, "workers must be >= 1")
    certdir = Path(certdir)
    refdir = Path(refdir)
    filt_set = set(filt.split("|")) if filt else set()
    jobs = []
    summary = {}
    expected = {}
    rows4 = {}
    for n in ranks:
        need(n in (2, 3, 4, 5), "unsupported rank %r" % (n,))
        types = T.types_rank(n)
        assert len(set(types)) == len(types) == {2: 7, 3: 14, 4: 105, 5: 196}[n]
        if n == 5:
            assert sum(map(except5, types)) == 6
        certs = {}
        if n < 5:
            data = json.loads((certdir / ("CERTS_rank%d.json" % n)).read_bytes())
            cnt = Counter()
            for z in data["certificates"]:
                cnt[z["expect"]] += 1
                if z["expect"] == "FAIL":
                    need(not rd.check(z)[0], "damaged certificate accepted: " + z["id"])
                    continue
                assert z["expect"] == "PASS"
                certs.setdefault(z["id"].rsplit(" #", 1)[0], []).append(z)
            if not filt_set:
                need(cnt == {"PASS": {2: 14, 3: 148, 4: 1956}[n], "FAIL": 12}, "certificate count %s" % dict(cnt))
        expected[n], _ = load_refs(refdir, n, filt_set)
        if n >= 4:
            refs = json.loads((refdir / ("ROWS_rank%d.json" % n)).read_bytes())
            rows4[n] = {}
            for r in refs:
                need(r["row"] not in rows4[n], "duplicated row in ROWS_rank%d: %s" % (n, r["row"]))
                rows4[n][r["row"]] = (r["N"], r["stats"]["index2"])
        sel = [t for t in types if not filt_set or " * ".join(T.fac_name(f) for f in t) in filt_set]
        need(sel, "type filter matches nothing")
        for t in sel:
            bucket = {}
            for c in E.class_tuples(t):
                name = E.row_name(t, c)
                if name in certs:
                    bucket[name] = certs.pop(name)
            jobs.append((n, t, bucket))
        if not filt_set:
            need(not certs, "certificates for rows that do not exist: %s" % sorted(certs)[:3])
        summary[n] = Counter()
    completed = Counter()
    seen = {n: set() for n in ranks}
    if workers == 1:
        iterator = map(_rebuild_work, jobs)
        for n, items in iterator:
            completed[n] += 1
            for name, N, size, dg, counts in items:
                need(name in expected[n], "row missing from KEYS_rank%d: %s" % (n, name))
                need(expected[n].pop(name) == (N, size, dg), "module keys differ from the reference: " + name)
                if n >= 4:
                    need(rows4[n].get(name) == (N, size), "ROWS_rank%d disagrees: %s" % (n, name))
                seen[n].add(name)
                summary[n]["classes"] += 1
                summary[n].update(counts)
    else:
        with Pool(workers) as pool:
            for n, items in pool.imap_unordered(_rebuild_work, jobs, chunksize=1):
                completed[n] += 1
                for name, N, size, dg, counts in items:
                    need(name in expected[n], "row missing from KEYS_rank%d: %s" % (n, name))
                    need(expected[n].pop(name) == (N, size, dg), "module keys differ from the reference: " + name)
                    if n >= 4:
                        need(rows4[n].get(name) == (N, size), "ROWS_rank%d disagrees: %s" % (n, name))
                    seen[n].add(name)
                    summary[n]["classes"] += 1
                    summary[n].update(counts)
                if verbose and completed[n] % 25 == 0:
                    print("rank", n, "types finished", completed[n], flush=True)
    for n in ranks:
        need(not expected[n], "reference rows never generated in rank %d: %s" % (n, sorted(expected[n])[:3]))
        if n >= 4 and not filt_set:
            need(set(rows4[n]) == seen[n], "ROWS_rank%d has rows that were not generated" % n)
    out = {}
    for n, s in summary.items():
        if verbose:
            print("rank", n, "types", completed[n], dict(s), flush=True)
        if not filt_set:
            if n == 2:
                assert s == dict(classes=9, exchange=14)
            if n == 3:
                assert s == dict(classes=18, exchange=148)
            if n == 4:
                assert s == dict(classes=174, cycle=30, exchange=1926)
            if n == 5:
                assert s == dict(classes=330, exchange=22156, exempt=1212)
        out[str(n)] = {"types": completed[n], **dict(s)}
    if verbose:
        print("PASS arithmetic coverage and module keys", ranks, ("restricted to types " + repr(sorted(filt_set))) if filt_set else "")
    return out


def _quotes_work(job):
    rank, i = job
    t = T.types_rank(rank)[i]
    out = []
    for c in E.class_tuples(t):
        R = E.Row(t, c)
        Ms = E.enumerate_prefiltered(R)
        R.compute_U()
        for M in Ms:
            d = R.decide(M)
            gM = L.mmul(R.g, M)
            S = E.lat_sum(M, gM)
            I = d["Kp"]
            cyc_perm = 0
            for a in R.U:
                if not E.contained_in(L.mmul(a, M), M):
                    continue
                h = L.mmul(R.g, a)
                if not E.contained_in(L.mmul(h, I), I):
                    continue
                hgM = L.mmul(h, gM)
                if E.contained_in(hgM, S) and E.contained_in(I, hgM) and not E.same(hgM, M) and not E.same(hgM, gM):
                    cyc_perm += 1
            out.append({
                "row": E.row_name(t, c),
                "type": [T.fac_name(f) for f in t],
                "KeqKp": d["KeqKp"],
                "R": len(d["R"]),
                "E": len(d["E"]),
                "Cy": len(d["Cy"]),
                "cycle_perm": cyc_perm,
                "key_sha": hashlib.sha256(repr(NF.hnf_key(M)).encode()).hexdigest()[:16],
            })
    return rank, i, out


def run_quotes(workers=2):
    need(workers > 0, "workers must be >= 1")
    jobs = []
    for i, t in enumerate(T.types_rank(4)):
        if len(t) == 2 and t[0] == t[1] and T.fac_name(t[0]) in ("x^2+2x+4", "x^2-2x+4"):
            jobs.append((4, i))
    for i, t in enumerate(T.types_rank(5)):
        if except5(t):
            jobs.append((5, i))
    assert sum(r == 4 for r, _ in jobs) == 2 and sum(r == 5 for r, _ in jobs) == 6
    recs = []
    if workers == 1:
        for r, _, out in map(_quotes_work, jobs):
            recs.extend({"rank": r, **o} for o in out)
    else:
        with Pool(workers) as pool:
            for r, _, out in pool.imap_unordered(_quotes_work, jobs, chunksize=1):
                recs.extend({"rank": r, **o} for o in out)
    c = Counter((x["rank"], x["KeqKp"], x["E"] > 0, x["cycle_perm"] > 0, x["R"] > 0, x["Cy"] > 0) for x in recs)
    want = {
        (4, True, False, True, True, True): 30,
        (5, True, True, False, True, False): 120,
        (5, True, False, True, True, False): 300,
        (5, True, False, False, True, False): 396,
        (5, False, False, False, False, False): 396,
    }
    assert dict(c) == want, dict(c)
    return {
        "rank4_pure_eisenstein_cycles": 30,
        "rank5_exc_exchange": 120,
        "rank5_exc_cycle_perm": 300,
        "rank5_exc_neither_KeqKp": 396,
        "rank5_exc_KneKp_no_conj": 396,
        "rank5_exc_total": 1212,
    }
