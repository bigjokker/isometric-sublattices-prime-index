# Verification and dependency guide

Every command runs from inside or outside the extracted folder that contains `reader.py`, with Python 3.10 or newer,
the flags `-I -B` and assertions enabled. Never use `-O` or `-OO`: the programs refuse to run without assertions.
Under `-I` the script folder is not on the import path, so `reader.py` inserts its own folder once; every command
therefore works from any working directory. Output files and folders must lie outside the package folder.

Compare [expected_output.txt](expected_output.txt). Elapsed times vary by machine; counts, verdicts and digests are
deterministic.

## A small proof to inspect

Run `python -I -B reader.py --example`. For the final example, compare the last line of counts
with Section 7. Each row of the printed table counts antipodal pairs in one lattice.
[The short checker](arith_core/family.py) lists an exact integer box, distinguishes the pairs by
their inner products, and checks that they span and form a connected graph. The result through
h = 13 combines with the fixed four-dimensional span proved in the paper. The separate determinant-400
example is the minimum in rank five. This infinite family begins at 588.

## Checking the files

`python -I -B integrity.py` compares every file of the folder with `SHA256SUMS`, using an inventory written into the
script itself. It rejects omitted, repeated, malformed, escaping, absolute, backslash, symbolic-link, missing,
altered and unlisted entries. The inventory excludes the root `.git` metadata and interpreter bytecode caches.
Run on a clean checkout or extraction. Keep logs and TeX outputs in a different directory. A passing check shows that the files are the ones listed; it proves no theorem. The
mathematical checks recompute invariants from definitions and witnesses. Each stage prints its kind:
`LIVE_EXACT` (computed from literal matrices), `LIVE_AND_WITNESS`, `REGENERATED_AND_CERT_BOUND`,
`REGENERATED_CENSUS`, `REGENERATED_EXACT`, `REGENERATED_GENERATOR`, `REGENERATED_AND_WITNESS` or
`ARCHIVE_WITNESS_VERIFIED` (a stored witness re-verified by a checker).

## Commands and the claims they check

Claim names are the theorem labels of `paper.tex`; the printed statement numbers are in `paper.pdf`.

| command or stage | kind | claims | what is verified (domain and equivalence) |
|---|---|---|---|
| `integrity.py` | identity only | – | the folder against `SHA256SUMS` |
| `reader.py --example` | `LIVE_EXACT`, witnesses checked live | `thm:primes`, `thm:primemin(1),(4)`, `thm:kernel`, `thm:five(1),(3)` | the index-seven pair at determinant 171 (one unordered pair of nonconjugate sublattices); a rank-two exchange (type x²+3x+4) with a negative control; a rank-four pure Eisenstein cycle (type (x²+2x+4)²); the rank-five Level 3 pair at determinant 400 with a wrong-mark control, then the 22 short-vector lists for the rank-five family |
| stage `samples` | `LIVE_EXACT` | `thm:primes`, `thm:primemin(1)-(4)`, `thm:min(1),(2)`, `thm:five(1),(3),(5)`, Table `tab:three` | 21 literal inputs (15 correct, including zero isometries at determinant 280, and 6 deliberately wrong) by the standalone sample checker, by complete enumeration of isometries |
| stage `cert_check_standalone` | `ARCHIVE_WITNESS_VERIFIED` | `thm:kernel`, `thm:hier(1),(2)` | every certificate of ranks two to four (14, 148 and 1,956 positive presentations and 12 deliberately wrong certificates per rank; 2,154 records) by the standalone certificate checker |
| stage `examples` | `LIVE_AND_WITNESS` | as `--example` | the structured form of `--example` |
| stage `prime_flag_five_minima` | `REGENERATED_AND_WITNESS` | `thm:primes`, `thm:primemin(1)-(4)`, `thm:five(3)` | binary and ternary rotations (p = 2: 60 stable rows, 54 of rank one, 14 with the same kernel; p = 3: 174 / 168 / 32; p = 5: 710 / 704 / 76); the p = 7 rows; the construction for every prime 7 ≤ p ≤ 9973 (1,226 primes); the index-three flag cover at determinant ≤ 133 (13,490 flags, 4,274 classes, 626,400 tested orbit pairs, one survivor); the rank-five audit at determinant ≤ 400 (33,937 rows: exchanges for all but 64 residual rows at 400, which form one class up to isometry of the unordered member pair) |
| stage `join400` | `LIVE_EXACT` | `thm:primemin(4)`, `thm:five(3)` | complete enumeration at 400 for both members: the isometries C → F are ±g, the reversal, Aut(C) = Aut(F) = {±1}, \|Aut(P)\| = 8, \|Aut(S)\| = 16, integrality, determinants, two ordered and one unordered member class |
| stage `level2_minima` | `REGENERATED_CENSUS` | `thm:min(1),(2)` | the Level 2 census through √det ≤ 34 (391 reduced forms, 703 integral incidences, 691 with a swap, 12 without, all at 1156 and one marked class) and the odd-parent census through m = 46 (612 incidences, 12 without a swap at 2116, one marked class) |
| stage `traps` | `REGENERATED_EXACT` | `lem:cover(1),(3)`, `thm:kernel` | T1a maximality by brute force on all 63 nonlinear factor fields; T1b the non-maximal order Z[2i] loses all 12 lattices of (x²+4)²; T2 without saturation 72 of 135 unsaturated lattices of (x²+3x+4)(x²+4) have no witness in U(Λ), all restored after re-hulling |
| stage `common_group_quotes` | `REGENERATED_GENERATOR` | `thm:kernel`, `thm:five(2)` (statistics only) | single-implementation statistics, not used in any proof: 30 pure Eisenstein rank-four presentations with a common cycle; in the six exceptional rank-five types 1,212 presentations = 120 + 300 + 396 + 396 |
| stage `rebuild` (`--quick`: ranks 2, 3; `--full`: ranks 2-5) | `REGENERATED_AND_CERT_BOUND` | `thm:kernel`, `thm:hier(1),(2)`, `thm:five(2)`, `lem:cover` | regenerates every module and compares Hermite keys: rank 2 (7 types, 9 class rows, 14 presentations), rank 3 (14, 18, 148), rank 4 (105 types, 174 class rows, 1,926 exchange + 30 cycle = 1,956 presentations, each bound to one certificate), rank 5 (196 types, 330 class rows, 22,156 presentations with an exchange checked against a second basis of the invariant forms, and 1,212 in the six exceptional types, which the implication of `thm:five(2)` does not need) |
| `reader.py --damage` | adverse tests | all checked branches | 41 tests on temporary copies, covering mutations, downstream rejection and interface controls |
| `reader.py --level4` | `MATH` | `thm:hier(3)`, `thm:min(3),(4)`, `cor:det` | the marked families: normalization, period maps, reflections and reduction into [−1, 7], the slope census, exits and the whole-interval search, the eleven points, the transport at 784, the parents at 1600, the four distinct weights, Level 4 witnesses; see [level4/README.md](level4/README.md) |
| `reader.py --level4 --index-two A --lattice-theta B --out D` | identification, then `MATH` | `thm:hier(3)`, `thm:min(3),(4)` | identification of the two published archives (by SHA-256, and by content with the Git tree recomputed); then the published verifiers, the det-280 certificate and its Conway–Sloane presentation; `--full-census` replays the census of lattice-theta 1.2.0, Theorem D, region by region against its published replays |

A presentation is one lattice of the enumeration inside the reference hull of its class row; presentations are not
isometry classes. The rank-two and rank-three counts of the rebuild are not comparable with the counts of the
rotation tables, which count triples (binary row, conductor, character).

## Archived lists and live regeneration

- **Live from literal matrices:** the index-seven and determinant-400 examples, `join400`, all 21 samples, the traps,
  the common-group statistics, every module enumeration of the rebuild, and all `level4` steps without inputs.
- **Checked against stored data:** the certificates (re-verified by the standalone checker and bound one to one to
  the regenerated modules); the Hermite keys and row counts (references from unpruned enumerations: ranks two to four
  completely; rank five at every odd prime and at the prime 2 in 314 of the 330 rows); the flag-cover class
  representatives (the cover is regenerated and every assignment is verified by Gram congruence); the rank-five
  exchange witnesses and the residual list (all 33,937 rows regenerated, every exchange re-verified, all 64 residuals
  enumerated and joined); the Level 2 and prime tables (regenerated and compared for equality).

## Dependency guide

| claim | rests on | checked here by | outside the folder |
|---|---|---|---|
| `thm:primes` (p ≥ 7; ranks 2, 3) | hand proofs of Section 3; rotation tables | `prime_flag_five_minima`, `samples` | – |
| `thm:primes` (p = 2) | `thm:kernel`, `thm:conj`, `thm:five(1)` | as for those | – |
| `thm:primemin(1),(2)` | rotation tables, direct enumeration | `--example`, `samples`, `prime_flag_five_minima` | – |
| `thm:primemin(3)` | the index-three flag cover | `prime_flag_five_minima` | – |
| `thm:primemin(4)` | `thm:five(2),(3)` | `prime_flag_five_minima` (400 audit), `join400` | – |
| `thm:kernel` | Lemmas `lem:E`, `lem:cover`, `lem:N`; the arithmetic table | `rebuild`, `cert_check_standalone`, `traps` | none (the classification below is an independent comparison) |
| `thm:hier(1),(2)` | `thm:kernel` | as above | – |
| `thm:hier(3)` | the classification, Cerviño–Hein, the 105 reduction | `--level4` | the index-two archive (for the replay) |
| `thm:min(1),(2)` | `thm:kernel`, the Level 2 censuses | `level2_minima` | – |
| `thm:min(3)` (280) | census route: lattice-theta 1.2.0 Theorem D; arithmetic route: `thm:kernel`, `thm:hier`, `thm:min(1)`, the templates | census route: `--level4` with the archive and `--full-census`; arithmetic route: Section 10 of the paper with `--level4` | lattice-theta 1.2.0 (census route); the index-two archive (arithmetic route) |
| `thm:min(4)` (784, 1600) | the classification, the 105 reduction, transport, minima | `--level4` | the index-two archive |
| `thm:five(1),(5)` | hand proofs of Section 7 and certificates | `samples`, `examples` | – |
| `thm:five(2)` | the rank-five type table | `rebuild` (rank 5), `common_group_quotes` | – |
| `thm:five(3)` | `thm:five(2)`, the rank-five tuples | `prime_flag_five_minima`, `join400` | – |
| `thm:five(4)` | `thm:five(2)` | proof in Section 7 | – |
| `cor:det` | `thm:kernel`, the classification, the templates | proof in Section 8; `--level4` (controls at 5329 and 1729) | the index-two archive |

The cited published results are: the rank-four relative-index-two classification (bigjokker, version 2026-11-30,
Theorem 1.1, [DOI 10.5281/zenodo.24702442](https://doi.org/10.5281/zenodo.24702442)); Cerviño and Hein, *Adv. Math.*
228 (2011) 153–166, Theorem 8 (Theorem 5.1 of arXiv:0910.2127v1), for non-isometry at distinct weights; Conway and
Sloane, *Internat. Math. Res. Notices* 1992, no. 4, Theorem 1, for equal theta series of their family; and
lattice-theta 1.2.0, Theorem D ([DOI 10.5281/zenodo.23547917](https://doi.org/10.5281/zenodo.23547917)), for the
census route to 280. Replaying a published verifier repeats it; it is not an independent proof.

## Platforms, time and memory

- Tested from fresh folders with spaces in their paths and a working directory outside the folder: Windows AMD64 with Python 3.11.9, and Linux (Ubuntu 24.04 under WSL) with Python 3.12.16.
- Minimum version: Python 3.10, by a static scan of all Python files (no syntax node or library name added after 3.10); only the two interpreters above were run.
- `--workers N` starts N worker processes beside the driver; `--workers 1` runs everything in one process.
- Times on the Windows test machine with `--workers 4`: `integrity.py` and `--example` under a second; `--level4` about 5 s; `--damage` about 19 s; `--full` 481 s (Linux: 242 s), of which the traps take about 3 min and the rank-five rebuild about 4 min; memory stays below 300 MiB.
- With both published archives: under 3 minutes on three cores at determinant 280; `--full-census` about 40 minutes with `--workers 2`, peak memory about 400 MB.
- The census replay of lattice-theta 1.2.0 and the replay of the index-two verifier repeat published computations; they are not independent derivations.
