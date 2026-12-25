"""The two marked families of rank four, as printed in the sources, and the slope reduction of the 105 pencil.

Sources (typed here and cross-checked against each other by level4.marked):
  [IndexTwo] "Four-dimensional lattices with a common index-two sublattice and equal theta series", version
             2026-11-30, DOI 10.5281/zenodo.24702442: Sec. 3.1 (S0, B+-, metric diag(w)/12, parent basis (2 S0)^T),
             Sec. 3.2 (A, X, R), Remark 3.4 (U, V and their pullbacks H, K), the paragraph after Remark 3.4
             (parent basis N, the common point D at s = 1, t = 6, w = (2, 8, 14, 56)).
  [paper]    this paper, Section "Level 4: the two marked families and their exits" (2N, H0, H1, the transport W at
             784, the eleven points).
"""
from fractions import Fraction as Fr

from .exact import Q105, add, det, diag, eye, mat, mul, scal, slope_map, tr

# --------------------------------------------------------------------- the 105 pencil [IndexTwo, Sec. 3.2, Rem. 3.4]
A = mat([[8, 2, 1, -3], [2, 12, 5, -1], [1, 5, 16, 3], [-3, -1, 3, 22]])
X = mat([[0, 2, 1, 1], [2, 4, 1, -1], [1, 1, 0, 3], [1, -1, 3, 6]])
R = mat([[0, 2, 0, -2], [-1, -1, 1, -2], [1, -1, -1, 0], [-1, 1, -1, 0]], Fr(1, 2))
N = [[Fr(1), Fr(0), Fr(0), Fr(0)], [Fr(0), Fr(1, 2), Fr(0), Fr(0)], [Fr(1), Fr(1, 2), Fr(2), Fr(0)],
     [Fr(0), Fr(1, 2), Fr(0), Fr(1)]]
U = mat([[0, 1, 1, 0], [-1, 0, 0, 1], [0, 0, 0, -1], [0, 0, 1, 0]])
V = mat([[-5, 2, 0, 4], [-5, 3, 10, 0], [-1, 0, -3, 2], [-4, 1, -5, 5]])
H = mat([[3, 1], [-5, -3]], Fr(1, 2))            # pullback by U on the column (s, t)
K = mat([[223, 85], [-585, -223]], Fr(1, 2))     # pullback by V
D_COMMON = mat([[-3, -5, 1, 12], [1, 5, -1, -4], [1, 3, 3, 2], [1, 1, 1, 2]])
W_COMMON = [2, 8, 14, 56]
# the paper's normalization: H(u, v) = (u H0 + v H1)/4 with H0 = N^T A N, H1 = N^T X N
N2_PAPER = mat([[2, 0, 0, 0], [0, 1, 0, 0], [2, 1, 4, 0], [0, 1, 0, 2]])
H0 = mat([[26, 12, 34, 0], [12, 16, 24, 12], [34, 24, 64, 6], [0, 12, 6, 22]])
H1 = mat([[2, 4, 2, 4], [4, 4, 4, 4], [2, 4, 0, 6], [4, 4, 6, 6]])
A105, B105 = [0, 0, 1, 0], [0, 1, 0, 0]          # the label in the parent basis N
EXITS = [Fr(x) for x in (-1, 1, 3, 5, 7)]
ELEVEN = [(1, -1, 7), (1, 1, 12), (1, 3, 13), (1, 5, 10), (1, 7, 3), (2, -2, 28), (2, 0, 40), (2, 10, 40),
          (2, 12, 28), (2, 14, 12), (3, 21, 27)]       # (u, v, sqrt det) as printed in the paper
EXIT_TABLE = {Fr(-1): (32, 8, 8), Fr(1): (2, 2, 2), Fr(3): (8, 2, 2), Fr(5): (2, 2, 2), Fr(7): (288, 32, 32)}
L_END = Q105(Fr(5, 2), Fr(-1, 2))                # l = (5 - sqrt 105)/2
H_END = Q105(Fr(5, 2), Fr(1, 2))                 # h = (5 + sqrt 105)/2

# --------------------------------------------------------------------- Conway-Sloane [IndexTwo, Sec. 3.1]
S0 = mat([[0, -1, -1, -1], [1, 0, 1, -1], [1, -1, 0, 1], [1, 1, -1, 0]])
B_PLUS = add(scal(3, eye(4)), S0)
B_MINUS = add(scal(-3, eye(4)), S0)
L_PLUS = tr(B_PLUS)                              # spanned by the ROWS of B+
L_MINUS = tr(B_MINUS)
N_CS = tr(scal(2, S0))                           # parent column basis (2 S0)^T
ACS, BCS = [1, 1, 1, 1], [1, 1, 1, 1]
# the paper's transport at 784, rows
W784 = mat([[-1, -3, 2, 0], [-1, 1, -1, 1], [1, 2, -1, -1], [0, -1, 1, 0]])


def H105(u, v):
    """the paper's 105 parent Gram (u H0 + v H1)/4 in the parent basis N"""
    return scal(Fr(1, 4), add(scal(u, H0), scal(v, H1)))


def HCS(k):
    """the Conway-Sloane parent Gram S0 diag(k) S0^T / 3 = N_CS^T diag(k) N_CS / 12"""
    return scal(Fr(1, 3), mul(S0, diag(k), tr(S0)))


def f105(r):
    return 20 + 5 * r - r * r


def positive(r):
    """H(1, r) positive definite (for u > 0): l < r < h"""
    return f105(Fr(r)) > 0


def HKH():
    return mul(H, K, H)


def KHK():
    return mul(K, H, K)


def reduce_slope(r, second="HKH", cap=200):
    """reduce r into [-1, 7]: H while r < -1, the second generator while r > 7.  Returns (reduced, word); reduced is
    None if the cap is reached or the slope leaves the positive interval (this happens only with a wrong generator)"""
    gens = {"H": H, "HKH": HKH(), "KHK": KHK()}
    word, r = [], Fr(r)
    for _ in range(cap):
        if r < -1:
            r, step = slope_map(gens["H"], r), "H"
        elif r > 7:
            r, step = slope_map(gens[second], r), second
        else:
            return r, word
        word.append(step)
        if not positive(r):
            return None, word
    return None, word


def integral_slopes(umax):
    """{slope: (u, v) with least u} over integral positive points (u = v mod 2) with 1 <= u <= umax"""
    out = {}
    for u in range(1, umax + 1):
        for v in range(-3 * u - 2, 8 * u + 2):
            if (u - v) % 2 == 0 and positive(Fr(v, u)):
                out.setdefault(Fr(v, u), (u, v))
    return out


def det105(u, v):
    return det(H105(u, v))
