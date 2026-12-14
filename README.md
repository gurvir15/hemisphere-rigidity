# Hemisphere rigidity for odd spherical transforms and the Grothendieck constant of order three

Exact arithmetic supplement to **Gurvir Singh, version 3, 14 December 2026**. The equation numbers below refer to this revision.

## Reproduce the checks

Use Python 3.9 or newer with the standard library. From the directory containing the two verification files, run

```sh
python verify_v3.py
```

Use `python3` if that is the Python 3 command on your machine. Keep assertions enabled. The script stops if Python is running with `-O` or `-OO`. It needs no external data, packages, network connection or random seed.

A successful run exits with status zero and ends with `All rational checks passed.` The complete expected output is in [verification.txt](verification.txt). The following optional command checks the output line by line using the same Python interpreter.

```sh
python -c "import pathlib, subprocess, sys; got = subprocess.check_output([sys.executable, 'verify_v3.py'], text=True); sys.exit(0 if got.splitlines() == pathlib.Path('verification.txt').read_text().splitlines() else 1)"
```

## Correspondence with the paper

| Function in [verify_v3.py](verify_v3.py) | Location | Arithmetic checked |
| --- | --- | --- |
| `cubic_checks()` | Section 10.3, Lemma 10.3, (10.15)–(10.17), (11.6) | Multiplies the Fourier polynomials through degree six in the amplitude. Checks the two strip contributions separately, the moment, the maximizing correction −1/4 and the coefficients 9/8 and −45/16. |
| `tilt_checks()` | Sections 9 and 11, Appendix B and Section 13 | Checks the constants used in the shift estimates, the scalar polynomials in Proposition 11.1, the upper bound (11.13) and the finite-matrix comparison. |
| `obstruction()` | (12.1)–(12.3), Appendix D | Uses the contour recurrence (D.1) through order 40, includes the analytic error allowances, and compares the two-frequency score with its first-harmonic pairing. |
| `obstruction(single=True)` | (12.4), Appendix D | Repeats the calculation with only the third frequency and checks the comparison at the right endpoint of the parameter interval. |

The code uses integers and `fractions.Fraction`. Decimal inputs are exact rational strings. The paper proves the analytic inequalities, the validity of contour deformation, the remainder bounds and the reduction from arbitrary responses. The program checks the finite arithmetic that accompanies these proofs.

The interval (0.692377412, 0.692388556) in Theorem 1.7 encloses the minimum sign norm of the specified affine operator family. Its upper endpoint gives an upper bound on the critical visibility for two-qubit Werner states under projective measurements. The lower endpoint applies only to this family of tests.

## File identity

SHA-256 of `verify_v3.py` with LF line endings and one final newline

```text
dfb89cba23be223c88a61a41a5b68919c0e8b691cc2f1443dafb5c73d7c6025b
```
