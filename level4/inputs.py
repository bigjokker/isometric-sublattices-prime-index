"""Identification of the two published inputs (HASH steps: no mathematics) and their safe extraction.

IndexTwo is accepted only as the exact published file (SHA-256, size, MD5, inner inventory).  lattice-theta 1.2.0 is
accepted by content: the archive's files, one common top folder removed, must be exactly the 566 paths of the shipped
content manifest with their SHA-256 digests, and the Git tree recomputed from the bytes must be the tagged tree.
"""
import hashlib
import json
import tarfile
import zipfile
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def md5_file(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load_pins():
    pins = json.loads((DATA / "pins.json").read_text(encoding="utf-8"))
    man_path = DATA / pins["lattice_theta"]["content_manifest"]
    if sha256_file(man_path) != pins["lattice_theta"]["content_manifest_sha256"]:
        raise SystemExit("integrity: the shipped lattice-theta content manifest differs from its pinned digest")
    return pins, json.loads(man_path.read_text(encoding="utf-8"))


def path_problems(names):
    bad, seen, lower = [], set(), {}
    for n in names:
        if n in seen:
            bad.append("duplicate " + n)
        seen.add(n)
        if n.lower() in lower and lower[n.lower()] != n:
            bad.append("case collision " + n)
        lower[n.lower()] = n
        if n.startswith(("/", "\\")) or (len(n) > 1 and n[1] == ":") or "\\" in n:
            bad.append("unsafe path " + n)
        if any(part == ".." for part in n.split("/")):
            bad.append("parent reference " + n)
    return bad


def read_members(p):
    """{relative path: bytes} with a single common top folder removed (zip or tar); raises ValueError on bad paths"""
    p = Path(p)
    files = {}
    if zipfile.is_zipfile(p):
        with zipfile.ZipFile(p) as z:
            infos = z.infolist()
            bad = path_problems([i.filename for i in infos])
            for i in infos:
                if ((i.external_attr >> 16) & 0o170000) == 0o120000:
                    bad.append("symbolic link " + i.filename)
            if bad:
                raise ValueError("; ".join(bad[:3]))
            for i in infos:
                if not i.is_dir():
                    files[i.filename] = z.read(i)
    elif tarfile.is_tarfile(p):
        with tarfile.open(p) as t:
            members = t.getmembers()
            bad = path_problems([m.name for m in members]) + ["link " + m.name for m in members if m.issym() or m.islnk()]
            if bad:
                raise ValueError("; ".join(bad[:3]))
            for m in members:
                if m.isfile():
                    files[m.name] = t.extractfile(m).read()
    else:
        raise ValueError("not a zip or tar archive")
    tops = {n.split("/", 1)[0] for n in files}
    if len(tops) == 1 and all("/" in n for n in files):
        top = tops.pop()
        files = {n[len(top) + 1:]: d for n, d in files.items()}
    return files


def git_tree(entries):
    """entries: {path: blob id}, every file mode 100644; returns the Git tree id"""
    root = {}
    for path, blob in entries.items():
        parts = path.split("/")
        node = root
        for d in parts[:-1]:
            node = node.setdefault(d, {})
        node[parts[-1]] = blob

    def build(node):
        items = []
        for name, v in node.items():
            if isinstance(v, dict):
                items.append((name.encode() + b"/", b"40000 " + name.encode() + b"\0" + bytes.fromhex(build(v))))
            else:
                items.append((name.encode(), b"100644 " + name.encode() + b"\0" + bytes.fromhex(v)))
        items.sort(key=lambda x: x[0])
        body = b"".join(x[1] for x in items)
        return hashlib.sha1(b"tree %d\0" % len(body) + body).hexdigest()

    return build(root)


def identify_index_two(path, pins):
    pin = pins["index_two"]
    p = Path(path)
    if not p.is_file():
        return False, "missing input: no file at the given path"
    digest = sha256_file(p)
    if digest != pin["sha256"]:
        try:
            names = read_members(p).keys()
            if "papers/rank-four-follow-up-results.md" in names or "code/rank4_gap_census.py" in names:
                return False, "mislabelled input: a lattice-theta archive was supplied in the --index-two slot"
        except Exception:
            pass
        return False, "sha256 %s is not the published IndexTwo file %s (changed, repacked or another edition)" % (
            digest, pin["sha256"])
    if p.stat().st_size != pin["size"] or md5_file(p) != pin["md5"]:
        return False, "size or md5 differs although sha256 matched"
    with zipfile.ZipFile(p) as z:
        names = z.namelist()
        es = hashlib.sha256(z.read(pin["inner"]["edition_folder"] + "SHA256SUMS")).hexdigest()
    if len(names) != pin["inner"]["members"] or es != pin["inner"]["edition_SHA256SUMS_sha256"] or path_problems(names):
        return False, "inner inventory differs"
    note = "" if p.name == pin["file_name"] else " (file name differs from the published name %s)" % pin["file_name"]
    return True, "accepted: the published IndexTwo file, sha256 %s, md5 %s, DOI %s%s" % (digest, pin["md5"],
                                                                                      pin["doi_version"], note)


def identify_lattice_theta(path, pins, man):
    pin = pins["lattice_theta"]
    p = Path(path)
    if not p.is_file():
        return False, "missing input: no file at the given path", {}
    try:
        files = read_members(p)
    except Exception as e:
        return False, "not a usable archive: %s" % e, {}
    if "edition/SHA256SUMS" in files or "rank4-index-two/edition/SHA256SUMS" in files:
        return False, "mislabelled input: the IndexTwo archive was supplied in the --lattice-theta slot", {}
    want = {e["path"]: e for e in man["entries"]}
    missing = sorted(set(want) - set(files))
    extra = sorted(set(files) - set(want))
    changed = sorted(n for n in set(want) & set(files) if hashlib.sha256(files[n]).hexdigest() != want[n]["sha256"])
    detail = {"n_missing": len(missing), "n_extra": len(extra), "n_changed": len(changed),
              "first": (missing + extra + changed)[:5]}
    if missing or extra or changed:
        return False, "content differs from lattice-theta 1.2.0: %d missing, %d extra, %d changed; first: %s" % (
            len(missing), len(extra), len(changed), (missing + extra + changed)[:3]), detail
    tree = git_tree({n: hashlib.sha1(b"blob %d\0" % len(files[n]) + files[n]).hexdigest() for n in want})
    if tree != pin["tree"] or man["tree"] != pin["tree"]:
        return False, "recomputed Git tree %s differs from the tag's %s" % (tree, pin["tree"]), detail
    digest = sha256_file(p)
    dep = pin["deposited_file"]
    kind = "the deposited file" if digest == dep["sha256"] else "another container with the same content"
    detail.update(container_sha256=digest, container=kind)
    return True, "accepted by content: lattice-theta 1.2.0 (tree %s recomputed from the bytes, %d files); %s" % (
        tree, len(want), kind), detail


def extract(path, dest):
    """safe extraction (zip or tar) of the regular files into the new folder dest/release, with the single common top
    folder removed; paths were audited by read_members; returns the release folder"""
    root = Path(dest).resolve() / "release"
    root.mkdir(parents=True, exist_ok=False)
    for rel, data in read_members(path).items():
        target = (root / rel).resolve()
        if not target.is_relative_to(root):
            raise SystemExit("archive path escapes the extraction folder")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    return root
