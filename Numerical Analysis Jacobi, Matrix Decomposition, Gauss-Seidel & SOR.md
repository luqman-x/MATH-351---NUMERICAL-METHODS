# Numerical Analysis: Jacobi, Matrix Decomposition, Gauss-Seidel & SOR

Dec 2, 2026 · @Lukmanu Ali

## 1. The big picture

Jacobi, Gauss-Seidel and SOR all solve Ax = b by guessing a solution and improving it repeatedly, instead of eliminating variables like LU or Gaussian elimination.

**Why bother?** Direct methods cost about n³/3 operations and destroy sparsity (zeros fill in). For huge sparse systems (PDEs, circuits, finite elements, image reconstruction) each iterative sweep costs only about n operations per nonzero row, and you stop once the error is small enough.

**The one idea behind all three methods: splitting.** Write A = M − N with M easy to invert. Then:

```latex
Ax = b \;\Longleftrightarrow\; Mx = Nx + b \;\Longrightarrow\; x^{(k+1)} = M^{-1}N\,x^{(k)} + M^{-1}b = T\,x^{(k)} + c
```

The matrix T = M⁻¹N is the **iteration matrix**. Everything about convergence is decided by T. The three methods differ only in the choice of M:

| Method | M (the part we invert) | Idea |
| --- | --- | --- |
| Jacobi | D (diagonal) | Use only OLD values from the previous sweep |
| Gauss-Seidel | D − L (lower triangle incl. diagonal) | Use NEW values as soon as they are computed |
| SOR | (D/ω) − L | Gauss-Seidel step, then over- or under-shoot by factor ω |

**Notation used in this guide (check your lecturer's convention):**

```latex
A = D - L - U
```

D is the diagonal of A. L is the NEGATIVE of the strictly lower part, U is the NEGATIVE of the strictly upper part. Many textbooks instead write A = L + D + U with L, U taking A's own signs. The methods are identical; only the signs inside the formulas flip, so always check which one your notes use.

## 2. Matrix decomposition

Two different decompositions appear in this topic. Do not confuse them.

### 2a. The splitting A = D − L − U (used by the iterative methods)

For the 3×3 matrix with entries a\_ij:

```latex
D=\begin{pmatrix}a_{11}&0&0\\0&a_{22}&0\\0&0&a_{33}\end{pmatrix},\quad
L=-\begin{pmatrix}0&0&0\\a_{21}&0&0\\a_{31}&a_{32}&0\end{pmatrix},\quad
U=-\begin{pmatrix}0&a_{12}&a_{13}\\0&0&a_{23}\\0&0&0\end{pmatrix}
```

This is just a way of cutting A into three pieces. It is not a factorisation (A is a SUM here, not a product). Requirement: every a\_ii ≠ 0 so that D⁻¹ exists. If a diagonal entry is zero, swap rows first.

### 2b. LU factorisation (a direct method, for comparison)

A = LU with L unit lower triangular (1s on the diagonal) and U upper triangular. Then Ax = b becomes two easy triangular solves: Ly = b (forward substitution), Ux = y (back substitution).

**Doolittle formulas** (L has the 1s):

```latex
u_{ij}=a_{ij}-\sum_{k=1}^{i-1}l_{ik}u_{kj}\quad(j\ge i),\qquad
l_{ij}=\frac{1}{u_{jj}}\Big(a_{ij}-\sum_{k=1}^{j-1}l_{ik}u_{kj}\Big)\quad(i>j)
```

**Crout** puts the 1s on U instead. **Cholesky** applies only to symmetric positive definite A: A = L Lᵀ, with l\_jj = √(a\_jj − Σ l\_jk²).

**Worked example (Doolittle).** Solve Ax = b with A = \[\[2,1,1\],\[4,3,3\],\[8,7,9\]\] and b = (4, 10, 24).

Row ops: l₂₁ = 4/2 = 2, l₃₁ = 8/2 = 4. After eliminating column 1 the 2×2 block is \[\[1,1\],\[3,5\]\], so l₃₂ = 3/1 = 3, and the last pivot is 5 − 3·1 = 2.

```latex
L=\begin{pmatrix}1&0&0\\2&1&0\\4&3&1\end{pmatrix},\qquad
U=\begin{pmatrix}2&1&1\\0&1&1\\0&0&2\end{pmatrix}
```

Check: row 3 of LU = 4·(2,1,1) + 3·(0,1,1) + (0,0,2) = (8,7,9) ✓.

Forward: y₁ = 4, y₂ = 10 − 2·4 = 2, y₃ = 24 − 4·4 − 3·2 = 2. Backward: x₃ = 2/2 = 1, x₂ = 2 − 1 = 1, x₁ = (4 − 1 − 1)/2 = 1.

**Answer: x = (1, 1, 1).**

**Cholesky example.** A = \[\[4,2,2\],\[2,5,3\],\[2,3,6\]\] gives l₁₁ = 2; l₂₁ = 1, l₃₁ = 1; l₂₂ = √(5−1) = 2; l₃₂ = (3 − 1·1)/2 = 1; l₃₃ = √(6 − 1 − 1) = 2. So L = \[\[2,0,0\],\[1,2,0\],\[1,1,2\]\].

**Exam traps:** (1) LU without pivoting fails if a pivot is 0, so use partial pivoting (PA = LU). (2) Cost: LU is about 2n³/3 flops; each triangular solve is n². (3) det(A) = product of the diagonal of U.

## 3. Jacobi method

**Idea:** solve equation i for x\_i, then plug in the whole previous vector on the right-hand side. All components are updated "simultaneously", so the order of the equations does not matter.

**Component form:**

```latex
x_i^{(k+1)}=\frac{1}{a_{ii}}\Big(b_i-\sum_{j\ne i}a_{ij}\,x_j^{(k)}\Big),\qquad i=1,\dots,n
```

**Matrix form.** Put M = D, N = L + U in Dx = (L+U)x + b:

```latex
x^{(k+1)}=T_J\,x^{(k)}+c_J,\qquad T_J=D^{-1}(L+U),\quad c_J=D^{-1}b
```

(With A = L + D + U conventions this reads T\_J = −D⁻¹(L+U).)

**Algorithm.** Choose x⁽⁰⁾ (usually 0). Compute every x\_i⁽ᵏ⁺¹⁾ from the OLD vector. Stop when ‖x⁽ᵏ⁺¹⁾ − x⁽ᵏ⁾‖∞ < tolerance (or the relative version).

**Worked example.** Solve, starting from x⁽⁰⁾ = (0,0,0):

```latex
4x_1-x_2+x_3=7,\qquad 4x_1-8x_2+x_3=-21,\qquad -2x_1+x_2+5x_3=15
```

The exact solution is (2, 4, 3). Rearrange:

```latex
x_1=\frac{7+x_2-x_3}{4},\qquad x_2=\frac{21+4x_1+x_3}{8},\qquad x_3=\frac{15+2x_1-x_2}{5}
```

Iteration 1: x₁ = 7/4 = 1.75, x₂ = 21/8 = 2.625, x₃ = 15/5 = 3. Iteration 2 (uses 1.75, 2.625, 3): x₁ = (7+2.625−3)/4 = 1.65625; x₂ = (21+7+3)/8 = 3.875; x₃ = (15+3.5−2.625)/5 = 3.175.

| k | x₁ | x₂ | x₃ |
| --- | --- | --- | --- |
| 0 | 0 | 0 | 0 |
| 1 | 1.75 | 2.625 | 3 |
| 2 | 1.65625 | 3.875 | 3.175 |
| 3 | 1.925 | 3.85 | 2.8875 |
| 4 | 1.990625 | 3.948437 | 3 |
| 5 | 1.987109 | 3.995312 | 3.006563 |

It is converging to (2, 4, 3) but slowly: each sweep reduces the error by roughly ρ(T\_J) = 0.335.

**Exam traps:** (1) Do not use a freshly computed x₁ when computing x₂ (that is Gauss-Seidel). (2) Each Jacobi sweep needs the whole old vector stored. (3) Rows must be ordered so the diagonal is large; swap equations if needed. (4) Jacobi is perfectly parallel, which is its one advantage over Gauss-Seidel.

## 4. Gauss-Seidel method

**Idea:** the same formulas as Jacobi, but as soon as a new x\_j⁽ᵏ⁺¹⁾ is computed it is used immediately in the next equations of the same sweep. New information is used earlier, so it normally converges faster and needs only ONE stored vector.

**Component form:**

```latex
x_i^{(k+1)}=\frac{1}{a_{ii}}\Big(b_i-\sum_{j<i}a_{ij}\,x_j^{(k+1)}-\sum_{j>i}a_{ij}\,x_j^{(k)}\Big)
```

**Matrix form.** Take M = D − L (lower triangle with diagonal), N = U:

```latex
(D-L)\,x^{(k+1)}=U\,x^{(k)}+b\;\Longrightarrow\;x^{(k+1)}=T_{GS}\,x^{(k)}+c_{GS},\quad T_{GS}=(D-L)^{-1}U,\quad c_{GS}=(D-L)^{-1}b
```

Unlike Jacobi, the ORDER of the equations matters, so changing it changes T\_GS and the convergence.

**Worked example (same system as Jacobi).** From x⁽⁰⁾ = (0,0,0):

Iteration 1: x₁ = (7+0−0)/4 = 1.75. x₂ uses the NEW x₁: (21 + 4·1.75 + 0)/8 = 3.5. x₃ uses new x₁, x₂: (15 + 2·1.75 − 3.5)/5 = 3. Iteration 2: x₁ = (7 + 3.5 − 3)/4 = 1.875; x₂ = (21 + 7.5 + 3)/8 = 3.9375; x₃ = (15 + 3.75 − 3.9375)/5 = 2.9625.

| k | x₁ | x₂ | x₃ |
| --- | --- | --- | --- |
| 0 | 0 | 0 | 0 |
| 1 | 1.75 | 3.5 | 3 |
| 2 | 1.875 | 3.9375 | 2.9625 |
| 3 | 1.99375 | 3.992188 | 2.999062 |
| 4 | 1.998281 | 3.999023 | 2.999508 |

Compare with Jacobi at k = 4: (1.9906, 3.9484, 3.0000). Gauss-Seidel's x₂ is already accurate to 3.999 while Jacobi's is still at 3.948. Spectral radii: ρ(T\_J) = 0.335 against ρ(T\_GS) = 0.125.

**Warning:** "Gauss-Seidel always beats Jacobi" is false in general. There are matrices where one converges and the other diverges (examples in section 7). It is true for the common special cases: SPD tridiagonal / consistently ordered matrices, where ρ(T\_GS) = ρ(T\_J)², so GS needs about half as many iterations.

## 5. Successive Over-Relaxation (SOR)

**Idea:** compute the Gauss-Seidel value for x\_i, then move from the old value toward (or past) it with a relaxation factor ω. It is a weighted average of the old value and the Gauss-Seidel value.

**Component form:**

```latex
x_i^{(k+1)}=(1-\omega)\,x_i^{(k)}+\frac{\omega}{a_{ii}}\Big(b_i-\sum_{j<i}a_{ij}x_j^{(k+1)}-\sum_{j>i}a_{ij}x_j^{(k)}\Big)
```

**Matrix form.** Multiply Dx = (L+U)x + b by ω and add (1−ω)Dx to both sides:

```latex
(D-\omega L)\,x^{(k+1)}=\big[(1-\omega)D+\omega U\big]x^{(k)}+\omega b,\qquad T_\omega=(D-\omega L)^{-1}\big[(1-\omega)D+\omega U\big]
```

**What ω does:**

| ω | Name | Effect |
| --- | --- | --- |
| ω = 1 | Gauss-Seidel | No relaxation |
| 0 < ω < 1 | Under-relaxation | Damps oscillation; can rescue some non-convergent problems |
| 1 < ω < 2 | Over-relaxation | Accelerates convergence for SPD / tridiagonal-type systems |
| ω ≤ 0 or ω ≥ 2 | Always diverges | Kahan's theorem |

**Optimal ω.** For a consistently ordered matrix (e.g. tridiagonal) that is SPD, with μ = ρ(T\_J):

```latex
\omega_{opt}=\frac{2}{1+\sqrt{1-\mu^{2}}},\qquad \rho(T_{\omega_{opt}})=\omega_{opt}-1
```

**Worked example.** Solve 4x₁ + 3x₂ = 24, 3x₁ + 4x₂ − x₃ = 30, −x₂ + 4x₃ = −24 from x⁽⁰⁾ = (1,1,1) with ω = 1.25. Exact solution: (3, 4, −5).

Iteration 1:

- x₁ = (1−1.25)(1) + 1.25·(24 − 3·1)/4 = −0.25 + 6.5625 = 6.3125
- x₂ = −0.25 + 1.25·(30 − 3·6.3125 + 1)/4 = −0.25 + 3.76953 = 3.51953
- x₃ = −0.25 + 1.25·(−24 + 3.51953)/4 = −0.25 − 6.40015 = −6.65015

| k | Gauss-Seidel (ω = 1): x₁, x₂, x₃ | SOR (ω = 1.25): x₁, x₂, x₃ |
| --- | --- | --- |
| 1 | 5.25, 3.8125, −5.0469 | 6.3125, 3.5195, −6.6501 |
| 2 | 3.1406, 3.8828, −5.0293 | 2.6223, 3.9585, −4.6004 |
| 3 | 3.0879, 3.9268, −5.0183 | 3.1333, 4.0103, −5.0967 |
| 4 | 3.0549, 3.9542, −5.0114 | 2.9571, 4.0075, −4.9735 |

ω = 1.25 overshoots in the first sweep (x₃ = −6.65), then settles quickly. After 4 sweeps the worst error is about 0.043 for SOR against 0.055 for Gauss-Seidel, and SOR keeps pulling ahead because ρ(T\_ω) = ω − 1 = 0.25 is far smaller than ρ(T\_GS) = 0.625. With the optimal ω = 1.2404 the rate improves slightly further (μ² = 10/16, so ω\_opt = 2/(1+√0.375) and ρ = 0.2404).

**Exam traps:** (1) The (1−ω) term multiplies the OLD x\_i of the same component. (2) SOR with ω = 1 must reproduce Gauss-Seidel, so use that as a check. (3) SOR still uses new values inside the sum, exactly like Gauss-Seidel.

## 6. Convergence theory

**Why T decides everything.** If x\* is the exact solution then x\* = T x\* + c, so the error e⁽ᵏ⁾ = x⁽ᵏ⁾ − x\* obeys e⁽ᵏ⁺¹⁾ = T e⁽ᵏ⁾, hence e⁽ᵏ⁾ = Tᵏ e⁽⁰⁾.

**Fundamental theorem.** The iteration converges for EVERY starting vector if and only if the spectral radius is below 1:

```latex
\rho(T)=\max_i|\lambda_i(T)|<1
```

Smaller ρ means faster convergence. Roughly, the error shrinks by a factor ρ per sweep, so reducing it by 10⁻ᵍ needs about m / (−log₁₀ ρ) sweeps.

**Sufficient conditions (quick tests, easier than eigenvalues):**

| Condition | Guarantees |
| --- | --- |
| ‖T‖ < 1 in any induced norm (‖·‖∞, ‖·‖1) | Convergence of that method (since ρ ≤ ‖T‖) |
| A strictly diagonally dominant by rows: \|a\_ii\| > Σ\_{j≠i} \|a\_ij\| | Jacobi AND Gauss-Seidel converge |
| A symmetric positive definite | Gauss-Seidel converges (Jacobi may not) |
| A SPD and 0 < ω < 2 | SOR converges (Ostrowski-Reich) |
| Any A | SOR can converge only if 0 < ω < 2 (Kahan) |
| A SPD tridiagonal | ρ(T\_GS) = ρ(T\_J)² and the formula for ω\_opt holds |

These are sufficient, not necessary. A matrix that is not diagonally dominant can still converge, so if the test fails you must compute ρ(T).

**Stopping criteria and error estimate.** If ‖T‖ < 1:

```latex
\|x^{(k)}-x^*\|\le \frac{\|T\|}{1-\|T\|}\,\|x^{(k)}-x^{(k-1)}\|\quad\text{and}\quad \|x^{(k)}-x^*\|\le \frac{\|T\|^k}{1-\|T\|}\,\|x^{(1)}-x^{(0)}\|
```

The second form tells you in advance how many iterations guarantee a given accuracy.

**Recipe to test convergence by hand:**

1. Check strict diagonal dominance (rows). If true, stop: both converge.
2. Otherwise build T\_J = D⁻¹(L+U) and find its eigenvalues from det(λI − T\_J) = 0. For GS use det(λI − (D−L)⁻¹U) = 0, or equivalently det(λ(D−L) − U) = 0, which avoids inverting.
3. Convergent if every |λ| < 1.

## 7. Exam-style questions with full solutions

Try each question yourself before reading the solution. Every number below has been checked by running the iterations on a computer.

### Question 1: Iteration matrices, spectral radii and the best ω

For A = \[\[4,3,0\],\[3,4,−1\],\[0,−1,4\]\], b = (24, 30, −24): (a) Find T\_J and ρ(T\_J). (b) Find ρ(T\_GS). (c) Is A suitable for the ω\_opt formula? Find ω\_opt and ρ(T\_ω). (d) Estimate the number of sweeps to cut the error by 10⁻⁶ with Jacobi, GS and SOR.

**Solution.**

(a) D = 4I, so T\_J = D⁻¹(L+U) = −(1/4)·(off-diagonal part of A):

```latex
T_J=\begin{pmatrix}0&-3/4&0\\-3/4&0&1/4\\0&1/4&0\end{pmatrix},\qquad \det(\lambda I-T_J)=\lambda^3-\lambda\Big(\tfrac{9}{16}+\tfrac{1}{16}\Big)=\lambda\Big(\lambda^2-\tfrac{10}{16}\Big)
```

Eigenvalues 0, ±√10/4, so ρ(T\_J) = 0.7906.

(b) det(λ(D−L) − U) = det \[\[4λ, 3, 0\],\[3λ, 4λ, −1\],\[0, −λ, 4λ\]\] = 4λ(16λ² − λ) − 3(12λ²) = 64λ³ − 40λ² = 8λ²(8λ − 5). So λ = 0, 0, 5/8 and **ρ(T\_GS) = 0.625 = ρ(T\_J)²**.

(c) A is symmetric, tridiagonal, and positive definite (leading minors 4, 7, 24 are all positive). So the formula applies:

```latex
\omega_{opt}=\frac{2}{1+\sqrt{1-10/16}}=\frac{2}{1+0.6124}=1.2404,\qquad \rho(T_{\omega_{opt}})=\omega_{opt}-1=0.2404
```

(d) Need ρᵏ ≤ 10⁻⁶, so k ≥ 6 / (−log₁₀ ρ) = 13.8155 / (−ln ρ):

| Method | ρ | Sweeps needed |
| --- | --- | --- |
| Jacobi | 0.7906 | 59 |
| Gauss-Seidel | 0.625 | 30 |
| SOR (ω = 1.2404) | 0.2404 | 10 |

SOR with the optimal ω is about six times faster than Jacobi here.

### Question 2: Matrix form and error bound for Jacobi / Gauss-Seidel

For 4x₁ − x₂ + x₃ = 7, 4x₁ − 8x₂ + x₃ = −21, −2x₁ + x₂ + 5x₃ = 15: (a) Show both methods converge. (b) Write T\_J, c\_J, T\_GS, c\_GS. (c) How many Jacobi iterations from x⁽⁰⁾ = 0 guarantee ‖error‖∞ < 10⁻⁴?

**Solution.**

(a) Rows: 4 > |−1|+|1| = 2, 8 > 4+1 = 5, 5 > 2+1 = 3. A is strictly diagonally dominant, so both converge.

(b) With D = diag(4, −8, 5), L = \[\[0,0,0\],\[−4,0,0\],\[2,−1,0\]\], U = \[\[0,1,−1\],\[0,0,−1\],\[0,0,0\]\]:

```latex
T_J=\begin{pmatrix}0&0.25&-0.25\\0.5&0&0.125\\0.4&-0.2&0\end{pmatrix},\;
c_J=\begin{pmatrix}1.75\\2.625\\3\end{pmatrix};\qquad
T_{GS}=\begin{pmatrix}0&0.25&-0.25\\0&0.125&0\\0&0.075&-0.1\end{pmatrix},\;
c_{GS}=\begin{pmatrix}1.75\\3.5\\3\end{pmatrix}
```

T\_GS is triangular, so its eigenvalues are its diagonal: 0, 0.125, −0.1. Hence ρ(T\_GS) = 0.125. For T\_J, ρ = 0.335 (not the square, because this matrix is not tridiagonal / consistently ordered).

(c) ‖T\_J‖∞ = max row sum of |entries| = max(0.5, 0.625, 0.6) = 0.625. First step: x⁽¹⁾ = c\_J, so ‖x⁽¹⁾ − x⁽⁰⁾‖∞ = 3. Use the a priori bound:

```latex
\frac{0.625^{k}}{1-0.625}\cdot 3 = 8(0.625)^k<10^{-4}\;\Rightarrow\;k>\frac{\ln(1.25\times10^{-5})}{\ln 0.625}=24.02
```

So **k = 25 iterations guarantee it.** (In practice far fewer are needed, since the bound is pessimistic and ρ = 0.335.)

### Question 3: Derive SOR from scratch for a 2×2 system

For A = \[\[2,−1\],\[−1,2\]\]: (a) Find T\_ω. (b) Find the range of ω for convergence guaranteed by theory and the optimal ω.

**Solution.** D = 2I, L = \[\[0,0\],\[1,0\]\], U = \[\[0,1\],\[0,0\]\].

```latex
D-\omega L=\begin{pmatrix}2&0\\-\omega&2\end{pmatrix},\;
(D-\omega L)^{-1}=\frac14\begin{pmatrix}2&0\\\omega&2\end{pmatrix},\;
(1-\omega)D+\omega U=\begin{pmatrix}2(1-\omega)&\omega\\0&2(1-\omega)\end{pmatrix}
```

```latex
T_\omega=\begin{pmatrix}1-\omega&\omega/2\\ \omega(1-\omega)/2&\ \omega^2/4+1-\omega\end{pmatrix}
```

det T\_ω = (1−ω)² and trace T\_ω = 2 − 2ω + ω²/4. Eigenvalues solve:

```latex
\lambda^2-\Big(2-2\omega+\tfrac{\omega^2}{4}\Big)\lambda+(1-\omega)^2=0
```

Check ω = 1: λ² − λ/4 = 0 gives λ = 0, 1/4, so ρ(T\_GS) = 1/4 = ρ(T\_J)², since ρ(T\_J) = 1/2 ✓.

Since A is SPD, SOR converges for all 0 < ω < 2. The best ω makes the two eigenvalues equal (zero discriminant): 2 − 2ω + ω²/4 = −2(1−ω), which gives ω² − 16ω + 16 = 0, so ω = 8 − 4√3 = 1.0718 ✓ (matches 2/(1+√(1−1/4))). Then λ = ω − 1 = 0.0718 (double root), so **ρ drops from 0.25 to 0.0718**.

### Question 4: A system where the methods fail, and the fix

A = \[\[1,2\],\[3,1\]\], b = (5, 5), exact solution (1, 2). (a) Show Jacobi and GS diverge. (b) Fix it by reordering and solve with GS and SOR (ω = 1.1).

**Solution.** (a) T\_J = \[\[0,−2\],\[−3,0\]\] has eigenvalues ±√6, ρ = 2.449 > 1. For GS, T\_GS = \[\[0,−2\],\[0,6\]\] has eigenvalues 0, 6, so ρ = 6 > 1. From x⁽⁰⁾ = 0, GS gives (5, −10), then (25, −70): blowing up.

(b) Swap the equations: \[\[3,1\],\[1,2\]\] x = (5, 5). Now 3 > 1 and 2 > 1, strictly diagonally dominant. T\_J = \[\[0,−1/3\],\[−1/2,0\]\] has ρ = √(1/6) = 0.408, and ρ(T\_GS) = 1/6.

GS from 0: x₁ = 5/3 = 1.6667, x₂ = (5 − 1.6667)/2 = 1.6667; then (1.1111, 1.9444); then (1.0185, 1.9907) → (1, 2).

SOR with ω = 1.1: x₁ = 1.1·(5/3) = 1.8333, x₂ = 1.1·(5 − 1.8333)/2 = 1.7417; sweep 2: (1.0114, 2.0196); sweep 3: (0.9917, 2.0026).

**Lesson:** reordering the equations so large entries sit on the diagonal is the first thing to try.

### Question 5: Jacobi and Gauss-Seidel do not dominate each other

(a) A = \[\[1,2,−2\],\[1,1,1\],\[2,2,1\]\]. (b) B = \[\[2,−1,1\],\[2,2,2\],\[−1,−1,2\]\]. For each, decide which method converges.

**Solution.**

(a) T\_J = \[\[0,−2,2\],\[−1,0,−1\],\[−2,−2,0\]\]. Trace 0, sum of 2×2 principal minors = −2 + 4 − 2 = 0, determinant 0, so det(λI − T\_J) = λ³ and ρ(T\_J) = 0. **Jacobi converges (exactly, within 3 sweeps).** For GS, det(λ(D−L) − U) = λ³ − 4λ² + 4λ = λ(λ − 2)², so ρ(T\_GS) = 2. **GS diverges.**

(b) For Jacobi, det(λI − T\_J) = λ³ + (5/4)λ, so λ = 0, ±i√5/2 and ρ = 1.118 > 1: **Jacobi diverges.** For GS, det(λ(D−L) − U) = 2λ(2λ+1)², so λ = 0, −1/2, −1/2, ρ = 0.5: **GS converges.**

This is the standard answer to "Is Gauss-Seidel always better than Jacobi?": no.

## 8. Cheat sheet and common exam mistakes

|  | Jacobi | Gauss-Seidel | SOR |
| --- | --- | --- | --- |
| Splitting M | D | D − L | D/ω − L |
| Iteration matrix | D⁻¹(L+U) | (D−L)⁻¹U | (D−ωL)⁻¹\[(1−ω)D+ωU\] |
| Uses new values in a sweep? | No | Yes | Yes |
| Storage | 2 vectors | 1 vector | 1 vector |
| Order of equations matters? | No | Yes | Yes |
| Parallel? | Yes | Hard | Hard |
| Converges if | ρ(T\_J) < 1 (e.g. strictly diag. dominant) | ρ(T\_GS) < 1 (e.g. diag. dominant or SPD) | SPD and 0 < ω < 2 |

**Key formulas to memorise:**

```latex
\rho(T)<1\iff\text{convergence};\qquad \rho(T_{GS})=\rho(T_J)^2;\qquad \omega_{opt}=\frac{2}{1+\sqrt{1-\rho(T_J)^2}};\qquad \rho(T_{\omega_{opt}})=\omega_{opt}-1
```

```latex
\text{Sweeps for error reduction }10^{-m}:\;k\approx\frac{m\ln 10}{-\ln\rho}
```

**Mistakes that cost marks:**

1. Using the new x in Jacobi, or the old x in Gauss-Seidel.
2. Forgetting the (1 − ω) x\_old term in SOR, or applying ω to it as well.
3. Not rearranging for diagonal dominance before iterating. Check each diagonal entry is nonzero and as large as possible.
4. Claiming "not diagonally dominant, so it diverges". Dominance is only sufficient; compute ρ(T).
5. Using ρ(T\_GS) = ρ(T\_J)² and the ω\_opt formula on matrices that are not consistently ordered (not tridiagonal / block-tridiagonal). Question 2 above is a counter-example.
6. Mixing sign conventions: with A = L + D + U the Jacobi matrix is −D⁻¹(L+U).
7. Stopping on the residual vs the change ‖x⁽ᵏ⁺¹⁾ − x⁽ᵏ⁾‖: say which test you use, and keep 4 to 6 decimals throughout.
8. Confusing the two meanings of "decomposition": LU (a product, direct method) versus D, L, U splitting (a sum, used for the iterative methods).

**Suggested revision order:** (1) practise Question 4's reorder-then-iterate routine by hand, (2) redo Question 1(b) until finding ρ(T\_GS) with det(λ(D−L) − U) is automatic, (3) do three sweeps of each method on a 3×3 system without notes.
