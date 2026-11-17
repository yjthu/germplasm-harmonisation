# Supplementary Information

**Beyond the data silo trap: a transition-welfare analysis of germplasm harmonisation in fragmented seed systems**

Meng Zhou, Jiaqi Peng, Shan Pei, Jun Yan, Zhongwei He

This file contains nine appendices referenced in the main text. Table numbering is internal to the appendices (Tables A1–A2, B1–B2 and E1–E5); Tables 1–4 of the main text are not reproduced here.

---

## Appendix A. Model summary

**Table A1.** Objects and parameters of the model, as implemented.

| Object | Definition |
|---|---|
| Data quality | I_i ~ Beta by type; means 0.80 / 0.50 / 0.20 |
| Adoption cost | F_i ~ Uniform by type; [0.20,0.40] / [0.10,0.20] / [0.03,0.08] |
| Transferability | ω_φψ = exp(−θ D_φψ), θ = 2.0 |
| Pool quality | S_φ = Σ n_ψ ρ_ψ Ī_ψ ω_φψ / Σ n_ψ ρ_ψ ω_φψ, with Ī_ψ the mean I of type-ψ adopters |
| Centroid distance | d_φ = Σ n_ψ ρ_ψ D_φψ / Σ n_ψ ρ_ψ |
| Premium | V_φ = αI + (1−λ)β S_φ − γ(1−c) d_φ |
| Adoption rule | F_i < V_i |
| Equilibrium | ρ = ρ\*(ρ), best-response fixed point |
| Welfare | W(c) = λβ Σ n_φ S_φ + Σ n_φ E[(V_φ − F)⁺] |
| Baseline parameters | α = β = 0.5, γ = 0.45, θ = 2.0, λ = 0.30, k = 0.20 |
| Pairwise relief (§3.5) | γ_kj = γ(1 − r_kj), r_kj = max(c₁ m^A_kj, c₂ m^B_kj), m ∈ {0,1} |
| Federated model (§3.5) | K = 6 cells (2 regions × 3 types), region weights ½ each, cross-region D scaled by φ = 1.5 |
| Stage split (§3.5) | c₁ = min(1, p/s₁), c₂ = max(0, (p − s₁)/(1 − s₁)); s₁ ∈ {0.25, 0.40, 0.50, 0.60, 0.75} |
| Coverage (§3.6, Appendix E) | A_φ = S_φ C(p), C(p) = p/(p + K0), p = Σ n_ψ ρ_ψ; K0 ∈ {0, 0.01, 0.02, 0.03, 0.05, 0.10} |
| Bridge (§3.8) | B(T) = Σ_{t≤T} E[max(0, W(0) − W(t/T))] |

### A.1 Two features of the premium that make dilution general

Two features of Eq. (3) matter for what follows, both inherited from the companion paper. The penalty −γd_φ is borne by adopters only, since d_φ is defined relative to the adopter centroid; a firm that stays out pays no distance penalty. And S_φ enters with weight (1 − λ) in the premium and λ in the spillover, so the total weight of pool quality in welfare is one, independent of λ. Together they make dilution operate on everyone: the adopter loses (1 − λ)β of pool quality and the non-adopter λβ, and the two weights sum to one whatever λ is.

### A.2 Adopters or type means? How the pool is aggregated

The companion paper represented each type by its mean firm, so that I_ψ in Eq. (1) was E[I_i | φ_i = ψ]. This paper uses the adopters' conditional mean instead. The two differ whenever adoption is partial, because adoption is ordered by I_i within a type: at the status quo the low-R&D adopters average 0.46 against a type mean of 0.20.

The pool and the adoption decision are therefore solved jointly. Given a trial (S, d), the premium follows from Eq. (3) and the adoption set from F_i < V_i; the conditional means of that set rebuild (S, d); the map is iterated with damping 0.2 to a fixed point and then projected onto the adoption set it produces. Because the set is discrete, a firm on the margin can flip between adjacent states, which bounds achievable precision at about one firm in a thousand; this is the granularity reported as the 5 × 10⁻⁴ residual in Section 2.1.

Table A2 gives the two aggregations on the same calibration and the same 40 populations.

**Table A2.** The same model under the two pool aggregations. Chinese calibration (w_L = 0.906), 40 populations, 51-point grid.

| Quantity | Type means | Adopters (this paper) |
|---|---|---|
| Welfare at c = 0 (M RMB per firm) | 0.0732 | 0.0919 |
| Welfare at c = 1 | 0.1715 | 0.1716 |
| Trough depth (% of W(0)) | −14.5 | −8.4 |
| Trough location (c) | 0.36 | 0.34 |
| Return to W(0) (c) | 0.62 | 0.62 |
| Terminal ratio W(1)/W(0) | 2.34 | 1.87 |
| Adoption at c = 0 (%) | 9.4 | 13.8 |
| Break-even κ (M RMB per firm) | 0.0983 | 0.0797 |

Three things follow. The terminal state is common to both, as it must be — at c = 1 every firm adopts and the conditional mean equals the type mean, so W(1) agrees to 0.1%. The status quo is not common: a pool built from actual adopters is better than one built from type means, which raises W(0) by a quarter and raises adoption at c = 0 from 9.4% to 13.8%. And the trough is shallower in percentage terms even though the pool falls further in levels, from 0.55 to 0.24 against 0.43 to 0.24, because it starts from a better pool. The type-mean aggregation is retained as an alternative specification and reproduces the earlier values exactly.

## Appendix B. Regression harness

The regression harness included in the replication package recomputes 24 statistics and compares them against committed values with the tolerances shown in Table B1. A failure means that a number quoted in the text has moved. Trough depths in the harness are the averaged-path estimator; Sections 3.1 (Figure 1b), 3.3 and 3.6 report per-population means, which differ slightly by construction (see Section 3.1).

**Table B1.** The 24 committed statistics, with the value each must reproduce and the tolerance within which it must do so.

| # | Statistic | Committed value | Tolerance |
|---|---|---|---|
| 1 | Adoption rate at c = 0, published shares | 0.2182 | 2×10⁻³ |
| 2 | Trough depth, published shares | −0.00321 | 2×10⁻⁴ |
| 3 | Trough depth, China w_L = 0.906 | −0.00771 | 2×10⁻⁴ |
| 4 | Trough depth, China w_L = 0.943 | −0.01051 | 2×10⁻⁴ |
| 5 | Trough depth, India w_L = 0.85 | −0.00444 | 2×10⁻⁴ |
| 6 | Trough depth, India w_L = 0.90 | −0.00693 | 2×10⁻⁴ |
| 7 | Trough location, China w_L = 0.906 | 0.34 | 10⁻⁶ |
| 8–10 | Break-even κ, three calibrations | 0.0946 / 0.0799 / 0.0731 | 5×10⁻⁴ |
| 11–12 | Trough depth at λ = 0.15 / 0.50 | −0.00010 / −0.03702 | 10⁻⁴ / 5×10⁻⁴ |
| 13 | Trough depth, distance specification | −0.00863 | 5×10⁻⁴ |
| 14 | Analytic vs numerical dW/dc | 0.0 | 10⁻³ |
| 15 | Pool channel at c = 0.01 | −0.07223 | 10⁻³ |
| 16–18 | NPV ratio at T = 1 / 5 / 10, five-year horizon | 1.7739 / 1.0899 / 0.8947 | 5×10⁻³ |
| 19 | Largest ΔW between the two solvers (3-type single region) | 0.0 | 10⁻⁹ |
| 20–21 | Bridge cost B(T) at T = 5 / 10 (exact shares) | 0.014211 / 0.030344 | 5×10⁻⁵ |
| 22 | Coverage kernel nests in both solvers at K0 = 0 | 0.0 | 10⁻¹² |
| 23–24 | Quality floor value at K0 = 0 / 0.02 (six populations) | 0.01574 / 0.00270 | 5×10⁻⁴ |

Check 19 is the one that licenses the extensions in Section 3.5: the federated and ordered paths are computed with a second solver, and that solver reproduces the main one bit for bit when the coverage matrix is uniform and the region count is one. Check 22 is the one that licenses Appendix E: the coverage kernel must reduce to the published specification exactly when coverage stops binding, in both the single-region and the K-cell solver. Checks 20–21 use the exact census shares (144 / 677 / 7,900 of 8,721) rather than the three-decimal shares in Table 1, because B(T) is a difference of means and the rounding, immaterial at the trough, is 0.5% of the bridge. The remaining numbers in Sections 3.4, 3.5 and 4.2 come from the accompanying scripts, whose outputs are committed with the code. The harness runs on a six-population set, so checks 23–24 differ in the third decimal from the forty-population values of 0.0154 and 0.0026 quoted in Section 3.4; the extensions are outside the harness because each takes minutes to compute.

Two trough estimators appear in the main text. The *averaged-path* trough, plotted in Figure 1a, is the minimum of the curve averaged across populations: −0.0078 million RMB per firm at c = 0.34 for the preferred calibration. The *per-population* trough, the mean of each population's own minimum, is −0.0080 at c = 0.36 and is the right object for inference, since averaging before minimising biases the minimum toward zero. The two locations bracket the range 0.34–0.36 quoted in Section 3.1.

**Table B2.** Cost of holding the industry at its pre-programme level through a linear phase-in of length T, in million RMB per firm, against the investment κ = 0.0391 and the break-even value κ\* = 0.0797. Chinese calibration, exact census shares.

| T (years) | B(T) | B(T)/κ | B(T)/κ\* |
|---|---|---|---|
| 2 | 0.0053 | 0.14 | 0.07 |
| 3 | 0.0077 | 0.20 | 0.10 |
| 4 | 0.0121 | 0.31 | 0.15 |
| 5 | 0.0142 | 0.36 | 0.18 |
| 6 | 0.0182 | 0.47 | 0.23 |
| 7 | 0.0211 | 0.54 | 0.26 |
| 8 | 0.0240 | 0.61 | 0.30 |
| 9 | 0.0275 | 0.70 | 0.34 |
| 10 | 0.0303 | 0.78 | 0.38 |
| 11 | 0.0336 | 0.86 | 0.42 |

The transfer is undiscounted and enters no welfare number in the main text; the T = 5 and T = 10 rows are harness checks 20 and 21.

---

**The four accounting corrections to the companion paper.** The accuracy index is floored at zero, which shrinks that paper's gap between voluntary and forced adoption from 21% to 12.5% and changes no baseline number here. Welfare is measured against a common baseline. The trough is computed separately in each of 40 populations rather than on averaged curves, which would bias the minimum toward zero and which deepens it by about 3% — the difference between the two trough estimators described above. And the quality bonus is evaluated over the contributors' pool and as a change against baseline, where it does not pay for itself anywhere in its operative range and is the most costly of that paper's three transfers rather than the least.

## Appendix C. Sensitivity of the ordering and federation results

### C.1 The stage split and the evaluation horizon

Two features of the benchmark in Section 3.5 could be producing the result: the two stages are equal halves, and the NPV is measured over five years. We recomputed the three orderings with the first stage taking 25, 40, 50, 60 and 75 per cent of the total cost, and with a twenty-year horizon.

Elite-first is insensitive to both. Its trough stays between −5.4% and −5.5% and its five-year NPV between 1.08 and 1.10 for any split of cost between the stages, which leaves it within 1% of the simultaneous path on NPV while beating it on depth. Tail-first's trough is equally stable (−9.3% to −9.6%), but its NPV is not: it falls from 1.64 when the tail is finished in a quarter of the programme to 1.25 when the tail takes three quarters, because ordering and speed on the tail are the same instrument seen twice, and the 32% reported in the main text is the value of that instrument when the tail is done in half the calendar. Over twenty years the ranking does not reverse, but the tail-first advantage falls to about 12%. The ordering result survives the change of benchmark; only its size is a medium-run phenomenon.

### C.2 The distance gradient

The federation trough is not monotone in the cross-region distance multiplier φ. Recomputing the one-shot federation at φ = 1.0, 1.25, 1.5, 1.75 and 2.0 on the same 16 populations gives troughs of −8.0%, −11.9%, −14.6%, −15.1% and −13.4%. Depth rises with distance while the partner's data still enter the pool, then falls: past φ ≈ 1.5 a distant partner dilutes less because its transferability weight has decayed, but it also buys less relief. A federation of very distant pools is cheap in welfare terms for the same reason it is useless. Two consequences follow. The φ = 1.5 used in Table 4 is a worst case rather than a representative one, so the cost of federation reported there should be read as an upper bound. And the case for federating is not "the closer the better" but "close enough to be a partner and no closer": a partner whose material is already in the same heterotic pool contributes quality that the receiving firms can use, while one at twice the distance contributes neither quality nor dilution. The φ = 1.0 endpoint is the same object as the no-distance control of Table 4, computed there on a 31-point grid and reported as −8.3%; the 0.3-point gap between the two is the grid and not the model.

The 50/50 split reproduces Table 3 to numerical precision.


### C.3 The aggregation weight

Welfare in the main text is a per-firm mean, which weights the 90.6% low-R&D tail by headcount. Because the trough is a distributional object, the ordering results are re-examined under alternative aggregation weights: each type's welfare is weighted by its realised population share multiplied by a multiplier that counts one high-R&D firm as k low-R&D firms, k ∈ {1, 2, 5, 10, 20}; k = 1 reproduces Table 3 to numerical precision. The elite-first trough falls monotonically in k, from −5.4% to −0.9% at k = 20, because weighting the elite block up weights precisely the surplus that ordering protects; the tail-first trough is almost unchanged (−9.6% to −9.9%), and the simultaneous trough falls modestly (−8.3% to −6.6%). The five-year NPV ranking never reverses: the tail-first lead over elite-first narrows from 33% to 16% at k = 20, and elite-first's NPV rises from 1.08 to 1.11. Under the limiting case of equal weight per type, the elite-first path is monotone and its NPV (1.09) remains below the tail-first path (1.44). The mechanism is robust to aggregation; only its distributional reading changes with the weight. Computed on the same 32 populations and grid as Table 3.

### C.4 Why distance is a poor currency

The penalty and the pool respond to distance at different rates, and that asymmetry is why a partner's value depends on where it is. A pair at distance D contributes γD to the penalty and exp(−θD) to the transferability weight, so relieving a fraction of misalignment buys relief in proportion to D while raising the weight by exp(θΔD) − 1, which shrinks as D grows. Cross-region pairs are therefore poor trades: in our two-region calibration the mean cross-region distance is 0.78 against 0.57 within a region, so a partner's data carry 73% of a neighbour's weight while the relief they buy is 37% larger. The same arithmetic explains the non-monotonicity of Section 3.5: past φ ≈ 1.5 the weight has decayed enough that a distant partner neither dilutes nor contributes.


---

## Appendix D. The quality floor: numbers and caveats

The third margin priced in Section 3.4 acts on the composition of the pool rather than on the penalty: not whether firms join but what they bring. Suppose the pool were open to users while reserved for contributors whose data clear a standard, the data-club version of the minimum-data-standard proposal of Section 4.2. Pool quality then rises (S_L from 0.56 to 0.59, S_H from 0.57 to 0.60), every premium rises with it, adoption climbs from 84% to 96% among high-R&D firms, 63% to 87% among medium and 8.3% to 19% among low-R&D firms, and welfare at c = 0 rises by 0.0154 million RMB per firm against a trough of −0.0080, with a standard error of 0.0003 across those populations. The prize attached to *who contributes*, as distinct from *whether anyone contributes*, is twice the trough.

This is a bound rather than an estimate, for two reasons. The baseline model charges nothing for coverage (Section 3.6 relaxes this): a pool built from 500 firms' germplasm is as informative per marker as one built from 8,000, which is false in the field and flatters the gate, because a narrower pool loses no accuracy in the model and therefore looks cheap to create. And it lets non-contributors use the pool on the same terms as contributors, which a two-tier scheme would have to ration. The directional reading stands: the largest single lever in the model acts on the quality of what enters the pool, and the welfare at stake on that margin exceeds the trough itself.

---

## Appendix E. Coverage: breadth as well as quality

Section 3.6 replaces the pool's quality index with an accuracy index that has a breadth dimension,

  A_φ = S_φ · C(p),   C(p) = p / (p + K0),   p = Σ_ψ n_ψ ρ_ψ,

where p is the participation share of the industry (0 when nobody contributes, 1 when everybody does) and K0 is the participation at which accuracy reaches half of its maximum. K0 reads directly as the breadth a pool needs before further contributors add little. K0 ≤ 0 returns C ≡ 1 and reproduces every number in the main text exactly: the coverage kernel agrees with the single-region solver to 2×10⁻⁴ in pool quality (the granularity of a finite population) and with the K-cell solver to zero at that limit, which is regression check 22.

Two properties of C do the work. It is concave, so the first contributors add most, and it multiplies S, so breadth and quality are substitutes in the level of accuracy. Since the entrants of Section 3.2 are exactly the firms that dilute S, coverage is the channel through which admitting a weak firm can still raise what every firm gets.

**Table E1.** The trough as coverage becomes binding. Sixteen populations, Chinese calibration, 41 points on c. Coverage is evaluated at each population's no-coverage baseline participation (the K0 = 0 equilibrium at c = 0), then averaged.

| K0 | Coverage at baseline participation | Trough (% of W(0)) | Reached at c = | Terminal ratio |
|---|---|---|---|---|
| 0.00 | 1.00 | −8.3 | 0.33 | 1.87 |
| 0.01 | 0.93 | −5.5 | 0.33 | 1.96 |
| 0.02 | 0.88 | −2.0 | 0.25 | 2.08 |
| 0.03 | 0.82 | +0.0 | — | 2.23 |
| 0.05 | 0.74 | +0.0 | — | 2.74 |
| 0.10 | 0.58 | +0.0 | — | 6.92 |

**Table E2.** Ordering, by coverage. Each cell is trough depth (% of W(0)) / five-year NPV ratio.

| Ordering | K0 = 0.00 | K0 = 0.01 | K0 = 0.02 | K0 = 0.03 | K0 = 0.05 | K0 = 0.10 |
|---|---|---|---|---|---|---|
| Simultaneous | −8.3 / 1.09 | −5.5 / 1.13 | −2.0 / 1.19 | +0.0 / 1.26 | +0.0 / 1.51 | +0.0 / 3.52 |
| Elite first | −5.3 / 1.08 | −2.3 / 1.11 | +0.0 / 1.15 | +0.0 / 1.21 | +0.0 / 1.40 | +0.0 / 3.09 |
| Tail first | −9.5 / 1.43 | −6.9 / 1.50 | −3.4 / 1.59 | +0.0 / 1.70 | +0.0 / 2.07 | +0.0 / 5.14 |

**Table E3.** Federated paths, by coverage. Cells are trough depth (% of W(0)); a zero means the path is monotone in welfare. Twelve populations.

| Path | K0 = 0.00 | K0 = 0.01 | K0 = 0.02 | K0 = 0.03 | K0 = 0.05 | K0 = 0.10 |
|---|---|---|---|---|---|---|
| One region | −8.1 | −5.4 | −2.0 | +0.0 | +0.0 | +0.0 |
| Two regions, all at once | −14.3 | −8.3 | +0.0 | +0.0 | +0.0 | +0.0 |
| Two regions, geography first | −27.0 | −22.2 | −14.3 | +0.0 | +0.0 | +0.0 |
| Control: same composition, no extra distance | −8.0 | −5.3 | −2.0 | +0.0 | +0.0 | +0.0 |
| Control: same composition, distance 1.5× | −14.6 | −9.1 | −0.7 | +0.0 | +0.0 | +0.0 |

Three readings. First, the trough is a property of quality-driven pools: it survives while K0 ≤ 0.02, i.e. while the pool's accuracy is at least seven-eighths determined by composition rather than breadth, and vanishes above that. Second, the ordering result does not depend on the assumption at all. Elite-first's trough falls from −5.3% to −2.3% when K0 goes from 0 to 0.01 and disappears at 0.02, and from K0 = 0.02 onwards tail-first is the only ordering that creates a trough while still producing the highest terminal and NPV; at K0 = 0.03 the three orderings are 1.26, 1.21 and 1.70 in NPV. Third, coverage separates the two costs of federation. The cost of federating at all shrinks with coverage and vanishes (−14.3% at K0 = 0, −8.3% at 0.01, zero at 0.02), while the cost of federating in geographic order barely moves (−27.0%, −22.2%, −14.3%), which is why Section 3.5 draws its conclusion about sequence rather than about size.

The rows of Table E1 also bound K0 from above. The terminal ratio rises from 1.9 to 6.9 as K0 runs from 0 to 0.10, and no germplasm-harmonisation programme has returned seven times its industry's baseline welfare; a K0 large enough to close the trough is also one that makes the prize implausible. That is an argument from magnitude rather than a test, and it is why Section 3.6 reports the regime boundary instead of picking a value.

Tables E1–E3 apply the same coverage kernel to the single-region solver and to the K-cell solver that generates the ordered and federated paths.

**Breadth by headcount and by information.** Counting breadth as Σ n_ψ ρ_ψ treats a weak contributor as adding as much coverage as a strong one. The alternative weights each contributor by its own data quality, N = Σ n_ψ ρ_ψ I_ψ. Table E4 gives both, on ten populations; Table E5 uses forty, the convention of the main text.

**Table E4.** The two breadth measures, on ten populations. Coverage is evaluated at the baseline participation of these populations, which differs between the two measures because the information measure weights each contributor by its own data quality; that is why the two do not sit on a common scale.

| Measure | K0 | Coverage at c = 0 | Trough (% of W(0)) |
|---|---|---|---|
| headcount | 0.01 | 0.93 | −5.5 |
| headcount | 0.02 | 0.88 | −2.2 |
| headcount | 0.03 | 0.82 | — |
| headcount | 0.05 | 0.74 | — |
| headcount | 0.08 | 0.64 | — |
| information | 0.01 | 0.88 | −2.5 |
| information | 0.02 | 0.79 | — |
| information | 0.03 | 0.72 | — |
| information | 0.05 | 0.60 | — |
| information | 0.08 | 0.49 | — |

The qualitative answer is the same under both measures: the trough survives a weak coverage effect and disappears under a strong one. The boundary is not: by headcount the trough is still present at K0 = 0.02 (−2.2%) and gone at 0.03, and by information it is gone already at 0.02, so the two measures disagree on where between 0.01 and 0.03 the boundary lies. The coverage reported in Section 3.6 is therefore a range, and the honest reading is that the paper does not establish where the boundary is, only that the ordering conclusion holds on both sides of it.

**The quality floor with breadth priced.** Section 3.4 reports 0.0154 as a bound because the baseline model charges nothing for coverage. Table E5 recomputes it with coverage in.

**Table E5.** The quality floor with breadth priced: welfare at c = 0 with and without excluding the low-R&D type from the pool, at K0 = 0 and K0 = 0.02.

| K0 | Regime | W at c = 0 | ΔW vs no gate | Trough |
|---|---|---|---|---|
| 0.00 | no gate | 0.0924 | +0.0000 | −8.3% |
| 0.00 | floor (L excluded) | 0.1078 | +0.0154 | — |
| 0.02 | no gate | 0.0819 | +0.0000 | −2.2% |
| 0.02 | floor (L excluded) | 0.0845 | +0.0026 | — |

Two things follow. The floor is worth much less once excluding the tail costs breadth, 0.0026 against 0.0154, which confirms the direction of the bias the text claims and supplies the number. And in both specifications it removes the trough entirely, so the instrument that acts on who contributes dominates the one that acts on when.

**A side check: the free-riding share at the upper end.** Extending the sweep of Section 3.3 to λ = 0.70 on the sixteen-population grid of this appendix gives λ = 0.05: +0.0%; λ = 0.15: −0.1%; λ = 0.30: −8.3%; λ = 0.50: −23.1%; λ = 0.70: −35.1%; the trough is absent at λ = 0.05 and deepens monotonically above it, so no qualitative conclusion turns on where in the plausible range λ sits, only the magnitude. The levels sit within 0.3 points of the twenty-population sweep drawn in Figure 3a, as they should: the same kernel on a slightly smaller population set.

Which regime an industry occupies depends on how concentrated its breeding germplasm is. Where a few programmes hold most of the material, as in China, the pool represents the industry long before participation is wide, so coverage saturates and dilution dominates; where breeding capacity is dispersed, every entrant extends coverage and the trough weakens. In the Chinese calibration the pool covers 13.8% of the industry at c = 0, so K0 = 0.02 asks whether breadth is within a factor of five of saturating. Our data cannot answer it: 5.7% of firms hold their own varieties, but we do not observe how much of the industry's germplasm those varieties contain.

**Why the regime does not change the prescription.** Neither answer changes the advice, which is why we do not force a value. In the quality-driven regime the programme has a trough to be financed and sequenced around; in the coverage-driven one entry pays for itself and the only path that creates a trough is an ordering that relieves the wrong pairs first. The regime changes the diagnosis, not the prescription.

## Appendix F. The credit-registry analogy

The composition externality has been studied before, in a market where the shared object differs and the welfare verdict has the opposite sign. Sharing credit information lets lenders price applicants they could not assess, so default rates fall (Pagano and Jappelli, 1993), yet because it extends credit to previously rationed borrowers the *aggregate* rate can rise purely from the changed mix (Jappelli and Pagano, 2002), the breeding counterpart of dilution. The difference is in what is shared: a registry shares a signal and works through prices, whereas a breeding pool shares a productive input whose value is an average over contributors, so a worse contributor lowers that value for every existing user rather than re-pricing access. The instruments diverge accordingly, registries restricting what may be shared to protect repayment incentives (Padilla and Pagano, 1997) and the analogue here restricting who may contribute, which is the floor of Section 3.4. The analogy also marks its limit: a registry's externality is exhausted once the signal is revealed, while a reference population grows in value with every environment in which it is phenotyped, so a small high-quality pool and a large mediocre one are not two points on one scale.

## Appendix G. Financing the transition: the bridge cost B(T)

The trough is a welfare loss, not a cash flow anyone has to find, and conflating the two makes the politics of harmonisation look intractable. The resource cost is κ, paid once; the trough is a loss of surplus. A government that wants the industry whole through it must nevertheless convert the second into the first: pay firms roughly what they are losing, or the programme is terminated by the firms that carry the political weight.

Figure 6c of the main text prices that transfer. If a programme completes in T years, the shortfall in year t is W(0) − W(t/T), and a bridge that holds the industry at its pre-programme level costs

  B(T) = Σ_{t=1}^{T} E[max(0, W(0) − W(t/T))]   (7)

in million RMB per firm, undiscounted (Table B2 gives the annual table). B is small, and it rises with the phase-in without reaching the investment itself within eleven years: two years cost 0.005 per firm and six years 0.018, which is 14% to 47% of κ and 7% to 23% of κ\*. At industry scale the five-year bridge is RMB 124 million, or RMB 25 million a year, 0.3% of a year's R&D spending.

Two readings follow. The trough is not an argument against harmonisation but for financing it: holding the industry whole through a five-year programme costs a third of the programme and buys the one thing Section 3.8 shows to be worth 7.0 times the programme, namely not stopping. And the bridge is self-limiting, B(T) reaching 86% of κ at eleven years, so a slow programme is expensive twice, once in welfare and once in compensation.

Three caveats. The bridge is a transfer, entering no welfare number here, and it must be financed at a marginal cost of public funds of order 1.2 to 1.3, so the budgetary figure is B(T) times that. Paying each firm its own shortfall requires knowing its counterfactual, which no ministry does. Nor does it substitute for speed: held at baseline for twelve years it keeps the industry whole and produces no gain.

Rows 20–21 of the regression harness (Table B1) recompute B(5) and B(10) from the same curve.

## Appendix H. Federation: why the geographic ordering is the wrong one

**Table 4** of the main text gives the four federated paths and the two controls; this appendix supplies the mechanism behind them.

The asymmetry that produces this is set out in Appendix C.4. Sequencing by geography compounds it, each region first harmonising the pairs where relief is small and entry is large. That is the reverse of the ordering that works, and the geographic path carries both the deepest trough we computed, −27.2%, and the only reversal after a trough, rising again at p ≈ 0.75, above the starting level.

The distance gradient is not monotone, and our baseline sits near its peak: across φ = 1.0 to 2.0 the one-shot trough climbs to −15.1% at φ = 1.75 and falls back to −13.4% (Appendix C), because past that point a distant partner dilutes less as its weight decays but also buys less. The φ = 1.5 of Table 4 is therefore close to the worst case and its cost an upper bound.

The federation result is not an argument against pooling across regions but about what a partner is worth. A distant partner contributes little to accuracy and everything to dilution, so the gain comes from how close its material is, not from size; the policy form is a federation of neighbouring pools completed in order of genetic proximity. The verdict is conditional on the omission Section 3.6 repairs, a pool twice the size being assumed no more informative per marker, and putting coverage in changes it in a specific way. The penalty for federating at all shrinks and even changes sign: on twelve populations, and therefore a few tenths of a point shallower at K0 = 0 than the 32-population figures of Table 4, the all-at-once path falls from −14.3% at K0 = 0 to −8.3% at K0 = 0.01 and zero at 0.02, against −8.1%, −5.4% and −2.0% for a single region. The penalty for federating *by geography* does not: it remains −22.2% at K0 = 0.01 and −14.3% at 0.02, so the sequencing cost outlives the size cost. A geographically ordered federation is the one path that stays bad however the pool is valued.

**Reading the table.** The geography row is the only path in the paper that reverses after its trough. That is not solver noise: each region first relieves the pairs where relief is small and entry is large, so the two regions' dilution events arrive in sequence rather than together, and the second lands after the industry has already recovered. Covering both regions at once concentrates the dilution into a single trough; ordering the federation by genetic proximity relieves the elite block of both regions before either tail enters, and gives the shallowest of the three two-region paths.

**What the comparison does and does not establish.** The two regions' levels are illustrative rather than calibrated, so the ordering of paths is the result, not the levels. Both regions are solved with the same kernel and the same population draw, and the controls hold composition fixed, so the difference between the second and the fifth row of Table 4 is distance alone.


## Appendix I. The properties of Section 2.4: statements, derivations and what is not proved

Three claims are made in Section 2.4 and tested in Sections 3.1 and 3.3. They are collected here with their derivations, and with an explicit statement of what each one does and does not establish. The algebra is exact; the generality of two of the three is not.

**Result 1 is an existence claim.** If W is continuous on [0,1], W'(0) < 0 and W(1) > W(0), then W has an interior local minimum. Nothing in this argument establishes that the minimum is unique, that the path has one trough rather than several, or that the trough is caused by dilution rather than by some other term with the same sign. The evidence for uniqueness is numerical and is reported as such in Section 3.1: seven initial conditions, spread in terminal adoption at most 0.001.

**Property A (the marginal entrant).** Write the pool as a ratio of a quality total to an effective mass, S = Q/M, and let I_entry be the quality the marginal entrant brings. If no incumbent leaves and incumbent quality is unchanged, Q'(c) = I_entry(c) M'(c), so

  S'(c) = [M'(c)/M(c)] · [I_entry(c) − S(c)].   (I.1)

Dilution therefore requires three things at once: participation must be rising, the entrant must be below the current pool average, and nothing must be leaving. The first two hold throughout the calibrated path, where the pool average is 0.55 at c = 0 and the marginal low-R&D entrant averages 0.46, falling as entry proceeds; the third holds by construction, since there is no exit in the model. This is the mechanism, stated as a condition rather than as a theorem, and it is testable: a platform whose membership grew quality-ascending would violate it, which is the prediction of Section 3.2.

**Property B (excludability).** At λ = 0 the pool channel Π(c) = λβΣ n_φ S_φ vanishes identically, so there is no level of pool quality for the industry to lose; the pool term in the derivative does not vanish, however, since it carries weight βρ_φ. The elimination of the trough is therefore a numerical property of this calibration and not a theorem: on all 35 cells of the policy map with λ = 0, and on the λ = 0 end of the sweep in Section 3.3, the welfare path is monotone increasing. The reason is that with no spillover the pool's only effect on welfare is through the adoption surplus, and an entrant who joins for the penalty relief raises that surplus by more than the dilution costs.

**Property C (fragmentation).** The trough deepens in w_L over the whole range we compute, from 0.5 × 10⁻³ million RMB per firm at w_L = 0.70 (0.5% of baseline welfare) to 12.8 × 10⁻³ at w_L = 1.00 (16%). This is not stated as a theorem, and the reason is instructive. In the type-mean aggregation of the companion paper the dilution term is proportional to (I_ψ − S_φ) across types, so it vanishes when only one type remains and the trough must close at w_L = 1. In the aggregation used here the dilution has a second margin — the selection of firms within a type, since the early adopters of any type are its best firms — and that margin survives when only one type is left. The trough therefore has no interior maximum: the most fragmented industry is the most exposed, not the least. This is the one place where the aggregation choice changes a qualitative statement rather than a number, and Section 3.3 reports it as such.

**The signs of the three terms.** Eq. (6) splits dW/dc into P, G and D. Neither P nor D has a fixed sign in general: P is negative when the entrant is below the pool average and positive when it is above, and D is negative when admitting a firm raises the distance to the centroid and positive when it lowers it. Only G, the direct relief of the penalty, is signed, and it is non-negative for non-negative parameters. What makes the trough is not the sign of any one term but the timing: G is proportional to adoption depth and is therefore small early, while P is proportional to the entry that early harmonisation triggers. In the calibrated path G rises from 0.032 at c = 0.01 to 0.344 at c = 0.91 while P stays between −0.072 and −0.140, so the sum crosses zero once, at c = 0.34 (Appendix B, Figure 2b). A trough requires P + D < −G at c = 0, which is the condition stated in Result 1.
