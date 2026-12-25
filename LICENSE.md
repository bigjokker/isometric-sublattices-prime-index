# Licenses and provenance

Copyright © 2026 bigjokker for the original material in this folder.

- **Python code** and Git configuration (`.gitattributes`, `.gitignore`, `reader.py`, `integrity.py`, `arith_core/*.py`, `tests/*.py`, `level4/*.py`): MIT License, see
  [LICENSES/MIT.txt](LICENSES/MIT.txt).
- **Paper, TeX source, guides, data and expected output** (`paper.pdf`, `paper.tex`, `README.md`, `VERIFY.md`,
  `LICENSE.md`, `CITATION.cff`, `SHA256SUMS`, `expected_output.txt`, `level4/README.md`, `data/**/*.json`,
  `level4/data/*.json`): Creative Commons Attribution 4.0 International, see
  [LICENSES/CC-BY-4.0.txt](LICENSES/CC-BY-4.0.txt).

Every program uses only the Python standard library; there is no third-party code in this folder. No file of the
published archives `rank4-index-two-2026-11-30.zip` (DOI 10.5281/zenodo.24702442) or lattice-theta 1.2.0 (DOI
10.5281/zenodo.23547917) is included. `level4/data/` holds only identities of those archives (sizes and digests, and
the list of the 566 file paths of lattice-theta 1.2.0 with their digests), so that a copy supplied by the reader can
be recognized. The paper cites published work of other authors (Conway and Sloane 1992; Cerviño and Hein 2011) and
reproduces none of it.

The author used AI assistance in the research, proofs, programming, testing, writing and internal review of all
material in this folder. "Derived from an unpublished earlier edition by the author" below means an earlier version
of the same programs or data that was never distributed.

## Per-file provenance

| path | license | provenance |
|---|---|---|
| `paper.pdf`, `paper.tex` | CC BY 4.0 | written for this edition from an unpublished earlier edition by the author |
| `README.md`, `VERIFY.md`, `LICENSE.md`, `CITATION.cff`, `expected_output.txt`, `SHA256SUMS` | CC BY 4.0 | written for this edition |
| `LICENSES/MIT.txt`, `LICENSES/CC-BY-4.0.txt` | license texts | standard texts of the two licenses |
| `reader.py` | MIT | entry point written for this edition: isolated-mode root path insertion, `--level4` dispatch, refusal of output paths inside the folder |
| `integrity.py` | MIT | read-only checksum verifier written for this edition |
| `arith_core/__init__.py` | MIT | package header written for this edition |
| `arith_core/linalg.py`, `fields.py`, `classes.py`, `weil_types.py`, `subspace_fast.py`, `hull_engine.py`, `traps.py` | MIT | derived from an unpublished earlier edition by the author; imports, assertion guards and exact integer square-root bounds revised |
| `arith_core/cert_check.py`, `sample_check.py` | MIT | derived from an unpublished earlier edition by the author; standalone checkers that import only the standard library and nothing from the generator |
| `arith_core/join400_check.py`, `examples.py`, `prime_checks.py`, `level2_checks.py`, `rebuild_driver.py` | MIT | derived from an unpublished earlier edition by the author; several earlier scripts consolidated, the index-seven example added |
| `tests/__init__.py`, `tests/damage.py` | MIT | derived from an unpublished earlier edition by the author and extended with further adverse tests; in this folder the two tests of `reader.py --level4` without `level4/` run on a temporary copy from which `level4/` is removed |
| `data/samples/*.json` (21 files) | CC BY 4.0 | derived from an unpublished earlier edition by the author; prose notes rewritten, mathematical fields unchanged |
| `data/certs/CERTS_rank2.json`, `CERTS_rank3.json`, `CERTS_rank4.json` | CC BY 4.0 | derived from an unpublished earlier edition by the author, unchanged |
| `data/reference/KEYS_rank2.json` ... `KEYS_rank5.json`, `ROWS_rank4.json`, `ROWS_rank5.json` | CC BY 4.0 | derived from an unpublished earlier edition by the author; descriptive text cleaned, rows, counts and digests unchanged |
| `data/witnesses/*.json` (11 files) | CC BY 4.0 | derived from an unpublished earlier edition by the author; descriptive text cleaned and two join keys renamed, mathematical data unchanged |
| `level4/__init__.py`, `cli.py`, `exact.py`, `families.py`, `marked.py`, `enumeration.py`, `inputs.py`, `external.py`, `damage.py` | MIT | written for this edition: the marked-family checks with their own exact lattice routines, written separately from `arith_core`; the printed matrices in `families.py` are typed from the paper's Section 6 and from the cited index-two release (Sections 3.1, 3.2 and Remark 3.4 there), with their sources named in the file |
| `level4/README.md` | CC BY 4.0 | written for this edition |
| `level4/data/pins.json` | CC BY 4.0 | identities (sizes, digests) of the two published archives, written for this edition |
| `level4/data/lattice-theta-1.2.0-content.json` | CC BY 4.0 | the 566 file paths of lattice-theta 1.2.0 with their sizes, SHA-256 digests and Git blob ids, computed from the published archive; it contains names and digests only, no content of that release |
