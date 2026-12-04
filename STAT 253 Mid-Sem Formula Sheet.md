# STAT 253 Mid-Sem Formula Sheet

Dec 4, 2026 · @Lukmanu Ali

Every formula you need for the mid-sem is on this sheet, grouped by lecture, with when to use it and where it comes from.

## How to use this sheet

- **Source tags.** "F1 s33" means slide 33 of the Adjei file "1. Probability Intro"; F2 is the discrete file, F3 the continuous file. "PPT s61" means slide 61 of STATISTICS PPT 153. A31, A32, A33, B11 are the handouts. "T2 Q9" means Tutorial Set 2, question 9.
- **\[Fav\]** marks a formula used in past exam papers (2021/22 mid-sem, pre-mid, "stat questions", 2021 end-sem). These are the ones to know cold.
- **\[Supp\]** marks a formula that is not printed on your slides. It is standard textbook material (Montgomery Ch 2–4, which the slides follow) added so the sheet is complete.
- Notation: X′ or A′ is the complement, μ is the mean, σ² the variance, σ the SD, n the sample size or number of trials, p the success probability.

## D. Descriptive statistics

Grouped-data formulas all use the same four ingredients: L (lower class boundary of the class you want), C (class width), f (that class's frequency) and Cf (cumulative frequency of the class just before it).

| Formula | When to use / what the symbols mean | Source |
| --- | --- | --- |
| **Number of classes K = 1 + 3.322 log₁₀ n; width C = Range / K** | Building a frequency table from n raw values (Sturges' rule). The "stat questions" formula sheet uses 2^K > n instead. | PPT s28 |
| **Class boundary = class limit ± half a unit; class mark = (lower limit + upper limit)/2** | Turning "41–49" into 40.5–49.5 and midpoint 45. Class width = upper boundary − lower boundary. **\[Fav\]** pre-mid Q3 | PPT s20–27 |
| **Relative frequency = f / n; cumulative relative frequency = Cf / n** | Reading frequency tables. **\[Fav\]** pre-mid Q4–6 | PPT s32–33 |
| **Mean x̄ = Σx / n; grouped x̄ = Σfx / Σf (x = class mark)** | Average of raw or grouped data. **\[Fav\]** mid Q1, Q23; pre-mid Q9 | PPT s79–84 |
| **Assumed mean: x̄ = A + Σf(x − A) / Σf** | Shortcut with a guessed mean A. | PPT s87 |
| **Weighted mean = Σwx / Σw** | Values with different weights (e.g. credit hours). | PPT s88 |
| **Geometric mean = (x₁x₂…xₙ)^(1/n); harmonic mean = n / Σ(1/x)** | Rates and ratios. | PPT s91–97 |
| **Median (raw) = value at position (n+1)/2 after sorting** | Odd n: middle value; even n: average of the two middle values. | PPT s69–72 |
| **Median (grouped) = L + \[(n/2 − Cf) / f\] × C** | L, f, C belong to the class containing the (n/2)th value. **\[Fav\]** on the stat questions formula sheet | PPT s73–76 |
| **Mode (grouped) = L + \[Δ₁ / (Δ₁ + Δ₂)\] × C** | Δ₁ = modal f − previous class f; Δ₂ = modal f − next class f. | PPT s63–67 |
| **Quartile Qₖ (grouped) = L + \[(kn/4 − Cf) / f\] × C, k = 1, 2, 3** | Q₁, median Q₂, Q₃. Raw-data positions: Q₁ = (n+1)/4, Q₃ = 3(n+1)/4. | PPT s125–129 |
| **Percentile Pₖ (grouped) = L + \[(kn/100 − Cf) / f\] × C** | 10th, 90th percentile etc. Deciles use kn/10. | PPT s131–136 |
| **Range = max − min** | Quickest spread measure. | PPT s104 |
| **Mean deviation = Σ** | x − x̄ | / n; grouped Σf |
| **Sample variance s² = Σ(x − x̄)² / (n − 1) = \[Σx² − n x̄²\] / (n − 1)** | A sample. Divide by n − 1. **\[Fav\]** mid Q1 | PPT s109–117 |
| **Population variance σ² = Σ(x − μ)² / N; grouped Σfx²/Σf − x̄²** | Whole population or grouped table. The mid-sem key used Σfx²/Σf − x̄² for the speeds table (48.57). **\[Fav\]** mid Q24; pre-mid Q10 | PPT s118–119 |
| **Coefficient of variation CV = (s / x̄) × 100%** | Comparing spread of data with different means or units. Smaller CV = more consistent. | PPT s120–123 |
| **Pearson's skewness Sk = (mean − mode)/s = 3(mean − median)/s** | Sk = 0 symmetric, > 0 positive (right) skew, < 0 negative (left) skew; ranges from −3 to 3. Exact form is an equation image on the slide, so I give the standard version. **\[Supp\]** | PPT s147–148 |
| **Empirical relation: mean − mode ≈ 3(mean − median)** | Estimating one average from the other two. | PPT s157 |
| **Positive skew: mode < median < mean. Negative skew: mean < median < mode. Symmetric: all equal** | The single most tested descriptive fact. **\[Fav\]** mid Q10, 11, 13, 14, 26; pre-mid Q12 | PPT s152–157 |
| **Kurtosis: K = 3 mesokurtic (normal); K > 3 leptokurtic (peaked); K < 3 platykurtic (flat)** | **\[Fav\]** mid Q8, Q9. The slides' worked example computes K from quartiles and the 10th and 90th percentiles (percentile coefficient K = ½(Q₃ − Q₁)/(P₉₀ − P₁₀) **\[Supp\]**, normal value 0.263) but still compares it with 3. Follow the "compare with 3" rule your lecturer used. | PPT s158–170 |

## Lecture 1. Probability

Most Lecture 1 questions need only five tools: the complement, the addition rule, conditional probability, total probability and Bayes.

### Counting

| Formula | When to use / what the symbols mean | Source |
| --- | --- | --- |
| **Multiplication rule: n₁ × n₂ × … × nₖ** | A task done in k steps with nᵢ ways for step i (e.g. 4 colours × 3 fonts × 3 positions = 36). | F1 s15–16 |
| **n! = n(n−1)…2·1, 0! = 1** | Arrangements of n distinct items. | F1 s17 |
| **ⁿPᵣ = n! / (n − r)!** | Order matters: choose and arrange r of n. **\[Fav\]** stat Q19 | F1 s18 |
| **n! / (n₁! n₂! … nᵣ!)** | Arrangements when some items are identical, or splitting n people into groups of sizes n₁, n₂, … **\[Fav\]** stat Q25 (12 workers into 3, 4, 5 = 27,720) | F1 s19–20 |
| **ⁿCᵣ = n! / \[r!(n − r)!\]** | Order does not matter: choose r of n. **\[Fav\]** stat Q18, Q19, Q26 | F1 s21 |
| **(ᴷCₓ)(ᴺ⁻ᴷCₙ₋ₓ)** | Ways to pick x from one group of K and n − x from the other N − K, without replacement. | F1 s22–24 |

### Rules of probability

| Formula | When to use / what the symbols mean | Source |
| --- | --- | --- |
| **P(E) = (outcomes in E) / N** | Equally likely outcomes only. | F1 s27 |
| **Axioms: P(S) = 1; 0 ≤ P(E) ≤ 1; P(E₁ ∪ E₂) = P(E₁) + P(E₂) if E₁ ∩ E₂ = ∅** | Definitions questions. **\[Fav\]** stat Q20 | F1 s30 |
| **P(A′) = 1 − P(A); P(∅) = 0** | "At least one" = 1 − P(none). **\[Fav\]** stat Q5–7; end-sem Q14, Q35 | F1 s30 |
| **De Morgan: (A ∪ B)′ = A′ ∩ B′; (A ∩ B)′ = A′ ∪ B′** | "Neither occurs" = (A ∪ B)′. **\[Fav\]** mid Q36 | F1 s13 |
| **P(A ∪ B) = P(A) + P(B) − P(A ∩ B)** | Union of any two events. **\[Fav\]** mid Q30, Q32; pre-mid Q16, Q21 | F1 s33 |
| **P(A ∪ B ∪ C) = ΣP(single) − ΣP(pairs) + P(A ∩ B ∩ C)** | Three events; note the alternating signs. | F1 s34 |
| **Mutually exclusive: P(A ∩ B) = 0, so P(A ∪ B) = P(A) + P(B)** | Events that cannot happen together. **\[Fav\]** mid Q2, Q3, Q28; stat Q15, Q22, Q64 | F1 s11, s33 |
| **P(A ∩ B′) = P(A) − P(A ∩ B)** | "A but not B". **\[Fav\]** mid Q2–3 | \[Supp\] from F1 s42 |

### Conditional probability, independence, Bayes

| Formula | When to use / what the symbols mean | Source |
| --- | --- | --- |
| **P(B∣A) = P(A ∩ B) / P(A), P(A) > 0** | "Given that". From a table: count in both ÷ count in the given row or column. **\[Fav\]** mid Q33–35; pre-mid Q23 | F1 s36–37 |
| **P(A ∩ B) = P(B∣A) P(A) = P(A∣B) P(B)** | Two-stage experiments, drawing without replacement. | F1 s40–41 |
| **Independent if P(A ∩ B) = P(A) P(B) (equivalently P(A∣B) = P(A))** | Test with numbers, or use when told "independent". **\[Fav\]** stat Q16–17; pre-mid Q22, Q24 | F1 s47 |
| **Independent events: P(E₁ ∩ … ∩ Eₖ) = P(E₁)…P(Eₖ)** | Many independent trials, e.g. no defect in 15 wafers = 0.99¹⁵. | F1 s49–50 |
| **Total probability: P(B) = Σ P(B∣Eᵢ) P(Eᵢ)** | E₁, …, Eₖ are mutually exclusive and cover everything (suppliers, machines, urns). **\[Fav\]** mid Q5, Q6, Q37 | F1 s42–46 |
| **Bayes: P(Eⱼ∣B) = P(B∣Eⱼ) P(Eⱼ) / Σ P(B∣Eᵢ) P(Eᵢ)** | Reversing the condition: "given the item is defective, which supplier?" The numerator is always one term of the denominator. P(Eⱼ) are priors, P(Eⱼ∣B) posteriors. **\[Fav\]** mid Q5–7, Q18; T1 Q8, Q19 | F1 s51–54 |

Mutually exclusive and independent are different. Two exclusive events with positive probabilities are never independent, because P(A ∩ B) = 0 ≠ P(A)P(B).

## Lecture 2. Random variables

For any random variable, find the constant first, then the mean, then E(X²), then the variance. The same steps work for discrete (sums) and continuous (integrals).

| Formula | When to use / what the symbols mean | Source |
| --- | --- | --- |
| **pmf conditions: f(x) ≥ 0, Σ f(x) = 1, f(x) = P(X = x)** | Check a table is valid, or solve for an unknown k. **\[Fav\]** stat Q1, Q27; end-sem Q6, Q9 | F2 s7 |
| **CDF F(x) = P(X ≤ x) = sum of f(xᵢ) for xᵢ ≤ x** | Discrete CDF is a step function; P(X = x) = jump at x; P(a < X ≤ b) = F(b) − F(a). | F2 s10–11 |
| **Mean μ = E(X) = Σ x f(x)** | Average value of X. **\[Fav\]** every paper (crisis hotline table: μ = 32.16) | F2 s12–13; A33 |
| **E\[h(X)\] = Σ h(x) f(x); E(X²) = Σ x² f(x)** | Expected payment, expected power, E(X²). | F2 s14–15; A33 |
| **Var(X) = E(X²) − μ² = Σ x² f(x) − μ²; σ = √Var(X)** | Computational form; easier than Σ(x − μ)² f(x). **\[Fav\]** mid Q20; stat Q31; end-sem Q8 | F2 s12 |
| **E(aX + b) = aE(X) + b; Var(aX + b) = a² Var(X)** | Linear change, e.g. Y = 2X + 3 or Var(3 − 4X) = 16 Var(X). The constant b vanishes from the variance. **\[Fav\]** stat Q4; T2 Q2 | \[Supp\] |
| **E(X²) = Var(X) + \[E(X)\]²** | Given mean and variance, find E(X²). **\[Fav\]** end-sem Q26 | \[Supp\] rearranged F2 s12 |
| **Mode = value of x where f(x) is largest** | Discrete: highest probability. Continuous: solve f′(x) = 0. **\[Fav\]** stat Q12 | A31 |
| **Median m = smallest x with F(x) ≥ 0.5; continuous: solve F(m) = 0.5** | Discrete: first value where the CDF reaches ½. | A32 |
| **100p-th percentile = smallest x with F(x) ≥ p** | Continuous: solve F(x) = p. | A32 |

## Lecture 3. Discrete distributions

Pick the model from the wording first: a fixed number of trials is binomial, "until" is geometric or negative binomial, "without replacement" is hypergeometric, and "per interval" is Poisson.

| Distribution | pmf f(x) | Range of x | Mean | Variance | Use when | Source |
| --- | --- | --- | --- | --- | --- | --- |
| **Discrete uniform** | 1/(b − a + 1) | a, a+1, …, b | (a + b)/2 | \[(b − a + 1)² − 1\]/12 | Every integer value equally likely. | F2 s16–18 |
| **Bernoulli** | pˣ(1 − p)¹⁻ˣ | 0, 1 | p | p(1 − p) | One trial. \[Supp\] | F2 s47 (term only) |
| **Binomial (n, p)** | ⁿCₓ pˣ (1 − p)ⁿ⁻ˣ | 0, 1, …, n | np | np(1 − p) | n independent trials, constant p, count successes. **\[Fav\]** stat Q52–53; end-sem Q27–28, Q32–33 | F2 s19–25 |
| **Geometric (p)** | p(1 − p)ˣ⁻¹ | 1, 2, 3, … | 1/p | (1 − p)/p² | Number of trials until the first success. Memoryless. **\[Fav\]** end-sem Q46 | F2 s26–31 |
| **Negative binomial (r, p)** | ˣ⁻¹Cᵣ₋₁ pʳ (1 − p)ˣ⁻ʳ | r, r+1, … | r/p | r(1 − p)/p² | Number of trials until the r-th success. **\[Fav\]** end-sem Q47 | F2 s32–34 |
| **Hypergeometric (N, K, n)** | (ᴷCₓ)(ᴺ⁻ᴷCₙ₋ₓ) / ᴺCₙ | max(0, n + K − N) to min(K, n) | np, with p = K/N | np(1 − p)(N − n)/(N − 1) | Sample n without replacement from N items, K of them "successes". **\[Fav\]** stat Q42–45; end-sem Q44–45 | F2 s35–41 |
| **Poisson (λ)** | e⁻λ λˣ / x! | 0, 1, 2, … | λ | λ | Count of events in an interval of time, length, area. **\[Fav\]** stat Q47, Q56; end-sem Q48 | F2 s42–46 |

**Key rules for this lecture**

- **At least one:** P(X ≥ 1) = 1 − P(X = 0). Binomial: 1 − (1 − p)ⁿ. Poisson: 1 − e⁻λ. (F2 s22, s38, s45)
- **Rescale λ to the interval asked:** λ\_new = rate × length. 2.3 flaws per mm becomes 11.5 in 5 mm. (F2 s44)
- **Geometric lack of memory:** P(X > s + t ∣ X > s) = P(X > t). Past failures do not change the future. (F2 s30–31)
- **Geometric tail \[Supp\]:** P(X > k) = (1 − p)ᵏ, so P(X ≤ k) = 1 − (1 − p)ᵏ. Saves summing terms (e.g. end-sem Q46, "fewer than 4 draws").
- **(N − n)/(N − 1)** is the finite population correction. When n/N is small (about 0.1 or less), use the binomial instead of the hypergeometric. (F2 s39–41)
- Poisson: mean = variance. If the data variance is much larger than the mean, Poisson is a poor model. (F2 s46)

## Lecture 4. Continuous distributions

For a continuous variable, probability is area under f(x), so P(X = a) = 0 and ≤ or < make no difference.

### General pdf and CDF tools

| Formula | When to use / what the symbols mean | Source |
| --- | --- | --- |
| **pdf conditions: f(x) ≥ 0 and ∫ f(x) dx = 1 over all x** | Find the unknown constant k or λ. **\[Fav\]** mid Q15 (λ = 0.375); end-sem Q21, Q29 | F3 s4 |
| **P(a ≤ X ≤ b) = ∫ from a to b of f(x) dx** | Any probability. **\[Fav\]** mid Q16, Q21; pre-mid Q27, Q29 | F3 s4–5 |
| **F(x) = P(X ≤ x) = ∫ from −∞ to x of f(u) du; P(a < X < b) = F(b) − F(a)** | Build the CDF piece by piece (0 before the range, 1 after it). **\[Fav\]** end-sem Q18, Q22 | F3 s6–7 |
| **f(x) = dF(x)/dx** | Given F(x), differentiate to get the pdf. | F3 s8–9 |
| **μ = E(X) = ∫ x f(x) dx** | Mean. **\[Fav\]** end-sem Q17, Q31 | F3 s10 |
| **E\[h(X)\] = ∫ h(x) f(x) dx; E(X²) = ∫ x² f(x) dx** | Expected power, cost, X². | F3 s12 |
| **Var(X) = ∫ x² f(x) dx − μ²** | Variance. **\[Fav\]** mid Q17 (Var = 1.2 − 1² = 0.2); stat Q32 | F3 s10 |
| **Median: solve F(m) = 0.5. Mode: x where f(x) is largest** |  | A31, A32 |

### Named continuous distributions

| Distribution | pdf f(x) | CDF / key probability | Mean | Variance | Source |
| --- | --- | --- | --- | --- | --- |
| **Uniform (a, b)** | 1/(b − a), a ≤ x ≤ b | F(x) = (x − a)/(b − a) | (a + b)/2 | (b − a)²/12 | F3 s13–16. **\[Fav\]** stat Q36, Q57–58; end-sem Q19 |
| **Normal N(μ, σ²)** | \[1/(√(2π) σ)\] e^(−(x − μ)²/(2σ²)) | Use Z table | μ | σ² | F3 s17. **\[Fav\]** stat Q59–63; end-sem Q50 |
| **Exponential (λ)** | λ e^(−λx), x ≥ 0 | F(x) = 1 − e^(−λx); P(X > x) = e^(−λx) | 1/λ | 1/λ² | F3 s30–34. **\[Fav\]** stat Q50–51, Q54–55; end-sem Q49 |
| **Gamma (λ, r)** | λʳ xʳ⁻¹ e^(−λx) / Γ(r), x > 0 | P(X > t) = P(Poisson count in t ≤ r − 1), mean λt | r/λ | r/λ² | F3 s38–42 |
| **Weibull (δ, β)** | (β/δ)(x/δ)^(β−1) e^(−(x/δ)^β), x > 0 | F(x) = 1 − e^(−(x/δ)^β) | δ Γ(1 + 1/β) | δ²Γ(1 + 2/β) − δ²\[Γ(1 + 1/β)\]² | F3 s43–44. **\[Fav\]** mid Q22 is Weibull-shaped |
| **Lognormal (θ, ω)** | X = e^W, W \~ N(θ, ω²) | P(X ≤ x) = Φ((ln x − θ)/ω) | e^(θ + ω²/2) | e^(2θ + ω²)(e^(ω²) − 1) | F3 s45–47 |
| **Beta (α, β)** | \[Γ(α + β) / (Γ(α)Γ(β))\] x^(α−1)(1 − x)^(β−1), 0 ≤ x ≤ 1 | Integrate; with β = 1, P(X > c) = 1 − c^α | α/(α + β) | αβ / \[(α + β)²(α + β + 1)\] | F3 s48–50. Mode = (α − 1)/(α + β − 2) if α, β > 1 (s51) |

**Gamma function:** Γ(r) = (r − 1)Γ(r − 1); Γ(r) = (r − 1)! for whole r; Γ(1) = 1; Γ(1/2) = √π. (F3 s37)

### Normal distribution tools

| Formula | When to use / what the symbols mean | Source |
| --- | --- | --- |
| **Z = (X − μ)/σ** | Convert any normal to standard normal, then read Φ(z) = P(Z ≤ z) from the table. In N(5, 4), the 4 is the variance, so σ = 2. **\[Fav\]** stat Q60, end-sem Q50 | F3 s21–22 |
| **P(Z > z) = 1 − Φ(z); Φ(−z) = 1 − Φ(z); P(a < Z < b) = Φ(b) − Φ(a); P(∣Z∣ < a) = 2Φ(a) − 1** | Table work. **\[Fav\]** stat Q59; STAT 353 Q2(e) | F3 s20–22; symmetry \[Supp\] |
| **Inverse: x = μ + zσ, where Φ(z) = required probability** | "Find the value exceeded by 5%", "find k", or find μ or σ from a given percentage. **\[Fav\]** stat Q63; T3 Q7, Q11 | F3 s23 |
| **Empirical rule: μ ± 1σ = 68.27%, ± 2σ = 95.45%, ± 3σ = 99.73%** | Quick estimates. **\[Fav\]** mid Q27; pre-mid Q13 | F3 s18 |
| **Common z values \[Supp\]: 1.645 (95% below), 1.96 (97.5% below), 2.33 (99% below), 2.055 (98% below)** | Saves table time in inverse problems. | F3 s23, s47 use 2.055 and 2.33 |

### Normal approximations (with continuity correction)

| Formula | When to use | Source |
| --- | --- | --- |
| **Binomial: Z = (X − np)/√(np(1 − p))** | np > 5 and n(1 − p) > 5 | F3 s24–26 |
| **Poisson: Z = (X − λ)/√λ** | λ ≥ 5 (large mean) | F3 s28–29 |
| **Continuity correction: P(X ≤ x) ≈ P(Z ≤ (x + 0.5 − μ)/σ); P(X < x) = P(X ≤ x − 1) ≈ P(Z ≤ (x − 0.5 − μ)/σ); P(X ≥ x) ≈ P(Z ≥ (x − 0.5 − μ)/σ)** | Always add or subtract 0.5 when a discrete count is approximated by the normal. | F3 s25; ≥ case \[Supp\] |

### Exponential and Poisson process

- **Link:** if events follow a Poisson process with rate λ, the time between events is exponential with the same λ, and the time to the r-th event is gamma (λ, r). (F3 s30, s40)
- **Mean given instead of rate:** λ = 1/mean. Mean 10 minutes means λ = 0.1 per minute. **\[Fav\]** stat Q50, Q55
- **Match units:** 25 per hour and "6 minutes" means x = 0.1 hour. (F3 s32)
- **Lack of memory:** P(X > t₁ + t₂ ∣ X > t₁) = P(X > t₂). (F3 s35–36)
- **Signatures:** Poisson has mean = variance; exponential has mean = SD. (F3 s31)

## Moment generating functions

MGFs are not on the Adjei slides, so every formula here is **\[Supp\]** (standard textbook material, in Walpole and Montgomery). They are tested in Tutorial Set 2 (Q9, 10, 13, 14, 18, 22) and all of Tutorial Set 4.

| Formula | When to use / what the symbols mean | Practice |
| --- | --- | --- |
| **Mₓ(t) = E(e^(tX)) = Σ e^(tx) f(x) (discrete) or ∫ e^(tx) f(x) dx (continuous)** | Find the MGF from a pmf or pdf. | T4 Q1, Q3–6; T2 Q10 |
| **E(X) = M′(0); E(X²) = M″(0); E(Xᵏ) = k-th derivative at t = 0** | Moments from the MGF. Then Var(X) = M″(0) − \[M′(0)\]². | T4 Q1–6; T2 Q9, Q13 |
| **Easier route: R(t) = ln M(t), then E(X) = R′(0), Var(X) = R″(0)** | Saves work with exponential-type MGFs such as e^(λ(e^t − 1)). | T2 Q13, T4 Q2 |
| **Independent X, Y: Mₓ₊ᵧ(t) = Mₓ(t) Mᵧ(t)** | Sum of independent variables. Two Poissons with λ = 3 and 2 give e^(5(e^t − 1)), so X + Y is Poisson with mean 5. | T2 Q14; T4 Q7 |
| **Uniqueness: the MGF identifies the distribution** | Match the MGF to the table below, then use that distribution's pmf. | T2 Q18, Q22 |

**MGFs to recognise on sight**

| Distribution | Mₓ(t) |
| --- | --- |
| **Binomial (n, p)** | (1 − p + pe^t)ⁿ, e.g. (2 + 3e^t)⁶ / 5⁶ is binomial with n = 6, p = 3/5 (T2 Q22) |
| **Poisson (λ)** | e^(λ(e^t − 1)), e.g. e^(2(e^t − 1)) has λ = 2 (T2 Q13) |
| **Geometric (p), trials** | pe^t / \[1 − (1 − p)e^t\] |
| **Negative binomial (r, p), trials** | \[pe^t / (1 − (1 − p)e^t)\]ʳ, e.g. (3e^t)⁵ / (4 − e^t)⁵ = \[(3/4)e^t / (1 − (1/4)e^t)\]⁵, so r = 5, p = 3/4 (T2 Q18) |
| **Exponential (λ)** | λ / (λ − t), t < λ (e^(−x) gives 1/(1 − t), T2 Q10) |
| **Gamma (λ, r)** | \[λ / (λ − t)\]ʳ (xe^(−x) gives 1/(1 − t)², T4 Q6) |
| **Normal (μ, σ²)** | e^(μt + σ²t²/2) |
| **Uniform (a, b)** | (e^(tb) − e^(ta)) / \[t(b − a)\] |

## Slide errata and common traps

Four slide examples contain errors, so trust the formula over the worked numbers when they disagree.

**Slide errata (checked by recalculation)**

| **Slide** | What it shows | Correct version |
| --- | --- | --- |
| **F1 s54, Ex 2-19 (printer failures)** | States P(H) = 0.3, P(O) = 0.1, then computes with them swapped: P(F) = 0.36, P(H∣F) = 0.25 | With the stated priors: P(F) = 0.9(0.3) + 0.2(0.6) + 0.5(0.1) = 0.44; P(H∣F) = 0.27/0.44 ≈ 0.614 |
| **F2 s26 (geometric)** | Says x is "the number of failures until the 1st success" | The pmf p(1 − p)ˣ⁻¹ with x = 1, 2, … counts trials, including the success |
| **F2 s15, Ex 3-12** | Writes 3² × 0.036 | Table value is 0.0036; the answer E(X²) = 0.52 is right |
| **F3 s24 vs s28** | Poisson approximation condition "λ = 5" | λ ≥ 5, as slide 28 says |

**Traps that cost marks**

- **Variance vs SD in N(μ, σ²).** N(5, 4) has σ = 2, not 4.
- **Var(aX + b) = a²Var(X).** The sign of a and the constant b both disappear: Var(3 − 4X) = 16Var(X).
- **Sample SD divides by n − 1;** population and grouped-table variance in your slides divide by n (Σf).
- **Rate vs mean.** Exponential λ is a rate; if you are given the mean, λ = 1/mean. Convert minutes and hours to match.
- **Rescale Poisson λ** to the interval in the question before using the pmf.
- **Mutually exclusive ≠ independent.** Exclusive means P(A ∩ B) = 0.
- **Continuous: P(X = a) = 0,** so P(X < a) = P(X ≤ a). For discrete counts, < and ≤ differ by P(X = a).
- **Continuity correction:** add or subtract 0.5 whenever you approximate a count with the normal.
- **Piecewise pdfs:** integrate each piece over its own range and add.
- **"None of the above" is sometimes the key** in past papers (pre-mid Q2, 7, 10, 30; mid Q24). Do the calculation instead of picking the closest option.
