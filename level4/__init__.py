"""Level 4 checks of the paper: the two marked families of rank four (Conway-Sloane and the 105 pencil), their exits,
the small determinants 280, 784 and 1600, the determinant corollary, and the replays of the two published inputs.

Standard library only; imports nothing from the rest of the tree.  Entry point: main(argv), called by
'python -I -B reader.py --level4 ...'.
"""
from .cli import main

__all__ = ["main"]
