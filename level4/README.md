# Level 4 checks

This folder checks the Level 4 statements of the paper: Theorem `thm:hier`(3) (Level 4 is exactly a Conway–Sloane pair
with four distinct weights or a 105 pair whose reduced slope is not an exit), Theorem `thm:min`(3) (280), Theorem
`thm:min`(4) (784 and 1600) and Corollary `cor:det`. It uses only the Python standard library and imports nothing from
the rest of this tree. Run it through the tree's single entry point, from any folder, with Python 3.10 or newer and
assertions on:

    python -I -B reader.py --level4                                   # marked-family checks, seconds
    python -I -B reader.py --level4 --damage                          # the same, plus failure tests
    python -I -B reader.py --level4 --index-two IT.zip --lattice-theta LT.zip --out NEWDIR --workers 2
    python -I -B reader.py --level4 --index-two IT.zip --lattice-theta LT.zip --out NEWDIR --workers 2 --full-census
    python -I -B reader.py --level4 --index-two IT.zip --lattice-theta LT.zip --out NEWDIR --damage

`IT.zip` is the published IndexTwo file `rank4-index-two-2026-11-30.zip` (DOI 10.5281/zenodo.24702442). `LT.zip` is
lattice-theta 1.2.0 (DOI 10.5281/zenodo.23547917): the deposited `lattice-theta-v1.2.0.zip` or any container with the
same 566 files. Neither is part of this tree. `NEWDIR` must be new or empty and outside the tree; extractions, logs,
the replays and `LEVEL4_RECEIPT.json` go there. `--workers N` gives the two published verifiers N worker processes
beside the driver. Exit codes: 0 every step that ran passed (a route without its input is reported `unrun`), 1 a
mathematical check failed, 2 a missing, damaged or mislabelled input, a refused option or an integrity failure;
`--require-external` turns `unrun` into exit 2.

## The checks (all exact; kind MATH)

| step | what it decides | claims |
|---|---|---|
| `L4.normalization` | the paper's 2N, H0, H1 against IndexTwo's N, A, X (H0 = N^T A N, H1 = N^T X N, det N = 1); the paper's 105 parent is one quarter of IndexTwo's; integral exactly for u ≡ v (mod 2); det = ((20u²+5uv−v²)/2)²; positivity on l < r < h | sec:l4, thm:hier(3), cor:det |
| `L4.period_maps` | IndexTwo's U, V are integral, square to −1, preserve both members and the parent; their pullbacks on (u, v) are the printed H and K | sec:l4, thm:hier(3) |
| `L4.configurations` | the printed parent of each model is its third lattice; the labels 0010/0100 and 1111/1111 give the model members; the Conway–Sloane Gram scale agrees | thm:hier(3) |
| `L4.reflections` | H fixes −1, HKH fixes 7, K fixes −13/5 = H(7), the wrong conjugate KHK fixes −181/69 = K(−1); all four exchange the ends l, h of the positive interval (exact in Q(√105)) | sec:l4 |
| `L4.slope_census` | 236 distinct slopes with an integral point of 1 ≤ u ≤ 12, plus −181/69; the unreduced test fails at exactly 7 + 1 of them | thm:hier(3) |
| `L4.controls` | negative controls: with KHK in place of HKH the reduction never reaches [−1, 7] for slopes above 7; r = −2 at (2, −4) reduces to the exit 1 | thm:hier(3) |
| `L4.eleven_points` | on [−1, 7], √det ≥ 3u²; exactly eleven integral points with √det ≤ 40; off the exits only (2, 12), det 784, and (2, 0), det 1600; reduction keeps integrality and the determinant | thm:min(3), thm:min(4) |
| `L4.transport_784` | the printed W carries the 105 parent (2, 12) with 0010/0100 to the Conway–Sloane parent (1, 4, 7, 28) with 1111/1111 (a as a vector, b as a covector; the three wrong rules miss); W is IndexTwo's common-point map D in parent coordinates | thm:min(4) |
| `L4.parent_1600` | the Conway–Sloane weights with product 1600 are (1,4,10,40), (1,4,16,25), (2,5,8,20) with parent minima 3, 3, 5; the 105 parent H0/2 has minimum 7 | thm:min(4) |
| `L4.weights` | least products of four distinct weights in one class mod 3: 280, 880, 1944; (1,4,7,10) is the only one at 280; integrality needs congruent weights; a transposition of equal weights lifts to an exchange | thm:hier(3), thm:min(3), cor:det |
| `L4.exit_table` | complete isometry enumeration at the exits: all maps F → C, those preserving I, exchanges = 32/8/8, 2/2/2, 8/2/2, 2/2/2, 288/32/32; unreduced images have the counts of their reduced slope | thm:hier(3) |
| `L4.whole_interval` | one exact search over the whole interval [−1, 7]: the members are isometric exactly at −1, 1, 3, 5, 7 | thm:hier(3) |
| `L4.level4_points` | no member isometry at (2,12), (2,0), (3,17), (3,−5) and at Conway–Sloane (1,4,7,10), (1,4,7,28), (1,7,13,19); equal-weight controls have exchanges | thm:hier(3), thm:min(3), thm:min(4), cor:det |
| `L4.parents` | Aut of the 784 parent has 2 elements and both isometries to the Conway–Sloane parent carry the label; Aut(H0/2) has 4, two carry 0010/0100 to 0110/1110; exactly these two of the 105 labels on H0/2 have equal member theta series through norm 40 | thm:min(4) |
| `L4.determinants` | template arithmetic of cor:det (squares for 105; no Conway–Sloane product with at most two prime factors up to 3000; with three, first 1729; even parents have even determinant) | cor:det |
| `L4.example` | the five-minute example below | thm:hier(3) |

With the published inputs (HASH, then MATH): `identify_index_two` (exact published file) and `identify_lattice_theta`
(content against `data/lattice-theta-1.2.0-content.json` and the Git tree recomputed from the bytes); then
`index_two_tests`, `index_two_verify` (IndexTwo's own verifier, compared field by field with its `reference_run.json`;
it needs the edition's pinned packages pycddlib 3.0.2, numpy 2.2.6, sympy 1.14.0, mpmath 1.3.0, python-flint 0.9.0 and
is reported `unrun` without them), `lt_integrity`, `lt_det280`, `join280` (own code) and `lt_census` (the release's
census replay, compared chunk by chunk with its published replays; det 280 by default, the four closure regions with
`--full-census`). lattice-theta's scripts are run as that release documents, with `-E -s -B`.

## A five-minute example

Take the 105 parent at (u, v) = (2, −4), slope r = −2, which is not one of the exits −1, 1, 3, 5, 7:

    G = [[11, 2, 15, -4], [2, 4, 8, 2], [15, 8, 32, -3], [-4, 2, -3, 5]]   (det 144),   a = 0010,  b = 0100.

The integral matrix g = [[-2, 0, -2, 1], [0, 1, 2, 2], [1, 0, 1, -1], [-1, 0, -2, 0]] satisfies gᵀGg = G. The row b g
is 0100 modulo 2, so g keeps the kernel I = ker b. The vector w = (ga − a)/2 = (−1, 1, 0, −1) is integral with b·w = 1
odd, so g carries a/2 into F = I + Z(a/2 + t). Hence g exchanges the two members: the label is Level 1. The reduction
explains it: H maps (2, −4) to (1, 1), the exit 1. Testing the unreduced slope would have called this label Level 4.

## What stays external

- IndexTwo Theorem 1.1 (paper p. 2): equal theta series in rank four give isometric members or one marked
  identification with the Conway–Sloane or the 105 family. Replayed by its own verifier here, not re-derived. Its
  cover rests on Voronoi reduction and the two perfect forms A4 and D4 (IndexTwo Sec. 4.1).
- IndexTwo Theorem 3.2 (p. 6): equal theta series along the whole 105 pencil (a hand proof in that paper).
- Conway–Sloane 1992, Theorem 1 (IndexTwo Theorem 3.1, p. 5, with a written proof): equal theta series for every
  positive weight vector.
- Cerviño and Hein, Adv. Math. 228 (2011): distinct weights give non-isometric members. Checked here only at three
  weight vectors.
- lattice-theta 1.2.0 Theorem D (`papers/rank-four-follow-up-results.md`, Section 4): the census route to 280.
  Replayed by the release's own census code; its class lists rest on the release's reduced-form generator and on the
  lists of release 1.1.0 preserved in the archive.
