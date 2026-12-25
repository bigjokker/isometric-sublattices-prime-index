"""Offline arithmetic reader for isometric sublattices of prime index in rank at most five.

Standard library only. Assertions are required (do not run Python with -O or -OO).
Note: cert_check and sample_check are standalone checkers that import only the Python standard library
and nothing from hull_engine, fields, classes, or linalg.
"""

if not __debug__:
    raise RuntimeError("Assertions are required; run Python without -O or -OO.")

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "cert_check",
    "sample_check",
    "examples",
    "join400_check",
    "prime_checks",
    "level2_checks",
    "traps",
    "rebuild_driver",
    "linalg",
    "fields",
    "classes",
    "weil_types",
    "subspace_fast",
    "hull_engine",
]
