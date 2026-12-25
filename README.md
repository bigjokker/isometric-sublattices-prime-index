# Isometric sublattices of prime index and the index-two hierarchy

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25627436.svg)](https://doi.org/10.5281/zenodo.25627436)

**bigjokker · Computer-assisted research preprint · Version 1.0.0 · 25 December 2026**

[Read the paper](paper.pdf) · [Check the results](VERIFY.md) · [TeX source](paper.tex) · [Licenses](LICENSE.md) · [Cite this edition](CITATION.cff)

Two sublattices of prime index in a lattice can be isometric although no symmetry of the lattice carries one onto
the other. The paper determines the ranks in which this can happen for some positive definite metric, finds the least
integral examples for the primes 2, 3, 5 and 7, and explains what index two has to do with equal theta series.

## A pair of index seven you can check by hand

Give the integer plane the Gram matrix

    H = [10   3]      (determinant 171)
        [ 3  18]

and take the two sublattices `K: x + 4y ≡ 0 (mod 7)` and `K': x + 5y ≡ 0 (mod 7)`. They are spanned by the columns of

    B = [3  -1]       D = [ 3  2]
        [1   2]           [-2  1]

and both Gram matrices `BᵀHB` and `DᵀHD` equal `[[126, 21], [21, 70]]`. So `T = D B⁻¹ = (1/7)[[4, 9], [-5, 1]]`
preserves `H` and carries `K` onto `K'`. But `H[x,y] = 10(x + 3y/10)² + 171y²/10`, so the only nonzero vectors of
norm at most 10 are `±(1,0)`, and the only symmetries of `H` are `±1`, which preserve every sublattice. The paper
shows that 171 is the least determinant of such a pair at index seven, and that this pair is the only one there.
`python -I -B reader.py --example` computes it.

## Main results

| prime p | threshold for all real metrics | first failing rank | least integral determinant | failures there |
| --- | --- | --- | --- | --- |
| 2 | 4 | 5 | 400 | 1 |
| 3 | 3 | 4 | 133 | 1 |
| 5 | 2 | 3 | 99 | 1 |
| 7 | 1 | 2 | 171 | 1 |
| p > 7 | 1 | 2 | not determined | – |

The threshold is the largest rank in which isometric sublattices of index p are always conjugate under the
automorphisms of their common ambient lattice, for every positive definite real metric. The last two columns concern
integral Gram matrices and count a failure as an unordered pair of sublattices up to isometry of the ambient lattice.
For p > 7 the paper proves only that failures exist in rank two.

## What index two adds

Take two lattices C and F with **equal theta series**, with I = C ∩ F of index two in each. The third intermediate
lattice strictly between I and C + F is the parent P. A forward map is an isometry carrying C onto F.

| Level | Test |
| --- | --- |
| 1 | Some forward map also carries F onto C. |
| 2 | There is no such exchange, but some forward map takes I onto itself. |
| 3 | Forward maps exist and every one moves I. |
| 4 | There is no forward map. |

Rank four has no Level 3. Level 2 has an Eisenstein description. Its least integral parent determinant is
1156, or 2116 for odd parents. Level 4 uses the published rank-four classification. It consists of the marked
Conway–Sloane pairs with four distinct weights and the marked 105 pairs away from the five exit slopes **after**
reduction to [−1, 7]. The smallest Level 4 determinant is 280. At 784 the same label has both presentations.
The first Level 4 label without a Conway–Sloane presentation has determinant 1600.

In rank five, Level 3 first occurs at determinant 400. Section 7 gives a family of determinant 588(3h − 8)
for every integer h ≥ 3. The last example in `--example` checks the short-vector signatures through h = 13.
The paper explains why this finite test suffices, and extends examples of both parities to every higher rank.

## Run the checks

Extract the archive, open a terminal in the folder that contains `reader.py`, and run

```sh
python -I -B integrity.py
python -I -B reader.py --example
python -I -B reader.py --level4
python -I -B reader.py --level4 --damage
python -I -B reader.py --full --workers 4
python -I -B reader.py --damage
```

The first two commands take only a few seconds. Start there for a quick check.
The full arithmetic rebuild and the Level 4 checks run separately. Use Python 3.10 or later.
On systems where the interpreter is called `python3`, use that name. The programs use only
the standard library, run offline, write nothing inside the folder, and refuse to run with `-O`. `--example` takes
under a second, `--level4` about five seconds, `--full --workers 4` about eight minutes and `--damage` about half a minute.
`--workers N` starts N worker processes beside the driver. Compare [the expected output](expected_output.txt) and read
[the verification guide](VERIFY.md), which says what each command checks and for which theorem.

Two published archives are needed only for the optional replay of the published results: the index-two release
`rank4-index-two-2026-11-30.zip` ([DOI 10.5281/zenodo.24702442](https://doi.org/10.5281/zenodo.24702442)) and
`lattice-theta` release 1.2.0 ([DOI 10.5281/zenodo.23547917](https://doi.org/10.5281/zenodo.23547917)). They are not
included. Download them yourself and run

```sh
python -I -B reader.py --level4 --index-two PATH/rank4-index-two-2026-11-30.zip --lattice-theta PATH/lattice-theta-v1.2.0.zip --out NEW_OUTPUT_FOLDER
```

and add `--full-census --workers 2` for the census of the minimum 280 (about 40 minutes with two workers).
Identification of the archives and mathematical replay are reported as separate steps.

## Mathematical dependencies

The paper separates hand proofs, finite computations that this package regenerates, and cited published results.
These include the rank-four relative-index-two classification
([bigjokker, version 2026-11-30, Theorem 1.1](https://doi.org/10.5281/zenodo.24702442)), the non-isometry of the
Conway–Sloane pairs with distinct weights ([Cerviño and Hein, Adv. Math. 228 (2011), Theorem 8](https://doi.org/10.1016/j.aim.2011.05.016)),
and, for one of two routes to the minimum 280, the census theorem of `lattice-theta` 1.2.0. Section 10 of the paper
and [VERIFY.md](VERIFY.md) list every dependency.

## Authorship, AI assistance and reuse

Please cite bigjokker, *Isometric sublattices of prime index and the index-two hierarchy*, version 1.0.0 (2026). The
author used AI assistance in the research, proofs, programming, testing, writing and internal review. This edition
has no independent human referee report.

The [licenses](LICENSE.md) cover the Python code under MIT and the paper, its source, the guides, the data and the
expected output under CC BY 4.0.
