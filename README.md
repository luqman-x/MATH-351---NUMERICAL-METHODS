# Numerical Analysis and Statistics

This repository contains educational notes and Python examples for numerical methods and introductory statistics. It brings together worked explanations, formula references, and small programs that demonstrate common methods for solving linear systems.

## Repository contents

### Numerical analysis notes

| File | Description |
| --- | --- |
| [`Numerical Analysis Jacobi, Matrix Decomposition, Gauss-Seidel & SOR.md`](Numerical%20Analysis%20Jacobi,%20Matrix%20Decomposition,%20Gauss-Seidel%20%26%20SOR.md) | Study notes on matrix splitting, Jacobi iteration, Gauss–Seidel, successive over-relaxation (SOR), convergence, and matrix decomposition. |
| [`Jacobi iteration mathematical derivation/README.md`](Jacobi%20iteration%20mathematical%20derivation/README.md) | Derives a scalar recurrence for a two-variable Jacobi system and shows how to calculate selected iterations directly, with a worked example. |

### Statistics reference

| File | Description |
| --- | --- |
| [`STAT 253 Mid-Sem Formula Sheet.md`](STAT%20253%20Mid-Sem%20Formula%20Sheet.md) | STAT 253 mid-semester reference covering descriptive statistics, probability, random variables, discrete and continuous distributions, normal approximations, and moment-generating functions. Includes usage notes, source references, exam tags, and common traps. |

### Python examples

| File | Description |
| --- | --- |
| [`Naive_Gaussian_Elimination_Algorithm.py`](Naive_Gaussian_Elimination_Algorithm.py) | Gaussian elimination with forward elimination and back substitution, without pivoting. |
| [`Step_by_Step_Process.py`](Step_by_Step_Process.py) | Gaussian elimination with printed row operations and intermediate matrices. |
| [`Partial_Pivoting.py`](Partial_Pivoting.py) | Gaussian elimination that swaps rows to select a larger-magnitude pivot. |
| [`LU_Decomposition.py`](LU_Decomposition.py) | LU decomposition with partial pivoting, verification of $PA=LU$, and substitution to solve a system. |

The scripts include example systems in their source code. To solve a different system, edit the coefficient matrix `A` and right-hand-side vector `B` in the relevant script.

## Requirements

- Python 3
- NumPy

Install NumPy with:

```bash
python -m pip install numpy
```

## Run the Python examples

From the repository folder, run a script with Python. For example:

```bash
python Partial_Pivoting.py
```

The other examples can be run in the same way:

```bash
python Naive_Gaussian_Elimination_Algorithm.py
python Step_by_Step_Process.py
python LU_Decomposition.py
```

## Methods covered

- **Gaussian elimination** reduces a linear system to upper-triangular form, then solves it by back substitution.
- **Partial pivoting** swaps rows to use a larger-magnitude pivot, helping avoid division by zero and reduce numerical error.
- **LU decomposition** factors a row-permuted matrix as $PA=LU$, then solves with forward and backward substitution.
- **Jacobi, Gauss–Seidel, and SOR** iteratively improve an approximate solution to a linear system. The notes discuss their update rules and convergence.
- **Direct Jacobi iteration formulas** use a scalar recurrence to obtain selected iterations in a two-variable system.
- **STAT 253 formula reference** collects definitions and formulas for core descriptive statistics and probability topics.

## Scope

The Python programs are small instructional examples, not general-purpose linear algebra software. For production work, use established numerical libraries, especially for large or poorly conditioned systems. The notes and formula sheet are study references; check course materials for the conventions used in a particular class.
