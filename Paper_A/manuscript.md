# Beyond the data silo trap: a transition-welfare analysis of germplasm harmonisation in fragmented seed systems

**Meng Zhou** ^a^, **Jiaqi Peng** ^a^, **Shan Pei** ^b,\*^, **Jun Yan** ^c,\*^, **Zhongwei He** ^a,\*^

^a^ Beijing Research Center for Rural Revitalization / College of Economics and Management, Beijing University of Agriculture, Beijing 102206, China

^b^ College of Science, China Agricultural University, Beijing 100193, China

^c^ College of Agronomy and Biotechnology, China Agricultural University, Beijing 100193, China

\* Corresponding authors: Shan Pei (peishan113@163.com); Jun Yan (yanjun@cau.edu.cn); Zhongwei He (hzw28@126.com)

## Highlights

- Harmonising germplasm lifts a misalignment penalty but dilutes the shared data pool
- Welfare dips before it recovers; the trough sits in the first third of the path
- Trough depth rises with fragmentation, and the loss is regressive
- Ordered by partner rather than by year, the trough falls by a third at no cost
- Break-even cost per firm exceeds every plausible platform cost by 2 to 230 times

## Abstract

**CONTEXT**

Fragmented seed systems are being urged to pool breeding data. Full germplasm harmonisation would raise welfare 1.9-fold here, at a break-even cost 2 to 230 times any plausible platform cost, yet such pilots rarely survive early evaluation.

**METHODS**

We build a calibrated simulation model of a fragmented seed industry in which adoption and pool composition co-evolve; compatibility is a costly investment removing part of a misalignment penalty. Relief of the incumbents' penalty and dilution by worse-data entrants pull in opposite directions, and because adoption is ordered by data quality, dilution arrives first. The model is calibrated to China's 2023 seed-industry census (8,721 enterprises; 5.7% hold varieties) and published costs.

**RESULTS**

Welfare falls 8.7% over the first 34% of the harmonisation path before rising to 1.9 times its initial level. The depth scales with the free-riding share (0.5% at λ = 0.15, 23% at 0.50) and with fragmentation, and it requires the pool's accuracy to rest on quality rather than breadth. Completing the high-quality block before the long tail cuts the trough by a third at no cost; harmonising geographic neighbours first deepens a two-region federation trough by four-fifths. Compensating firms through the trough costs a third of a five-year programme.

**CONCLUSIONS**

The trough arrives before the gain, so a pilot judged on its own results will terminate a worthwhile programme. Speed and the order of relief, not scale, are the binding variables: over one political cycle a one-year programme returns 1.8 times inaction, and a phase-in beyond six years returns less.

**Keywords:** germplasm harmonisation; genomic selection; data sharing; coordination failure; transition costs; simulation model

**JEL:** Q16, O33, D62, C73

## 1. Introduction

The seed supply system is organised in levels: breeding programmes generate genetic gain, seed enterprises multiply and deliver it, farms choose among varieties across environments that differ. What passes between these levels is increasingly information rather than seed, and its worth is biological: the accuracy of a genomic prediction is set by the size of the training population and by its genetic distance from the material it is applied to (Scutari et al., 2016; Grattapaglia, 2022). Genomic selection therefore makes productivity depend on an input no single level produces, and the constraint binds hardest where the industry is fragmented: each firm holds data on its own germplasm, and none of it is informative about a neighbour's. The pool a firm can draw on is then a property of the system rather than of the firm, since it is whatever forms when firms decide whether to contribute. Composition is strategic: firms with good data decline to join a pool that would dilute them, firms with poor data want to join one they cannot access, and the equilibrium leaves most of the industry outside (Zhou et al., 2026a). The binding constraint is the germplasm misalignment itself.

This paper asks what happens when policy attacks the misalignment, which means investing in compatibility: common reference populations, harmonised phenotyping protocols, shared marker panels. Such investment is a public good with private return roughly one over the number of firms, so it will not be supplied voluntarily, yet on the cost evidence below it is highly profitable in the long run. Both statements hold at once, and their coexistence is the puzzle this paper resolves.

The resolution is that the welfare consequence of harmonisation is not monotone in its amount: two marginal effects run in opposite directions and arrive at different times. *Misalignment relief* lowers the penalty adopters pay for a pool built on other people's germplasm, and every infra-marginal adopter gains. *Pool dilution* admits previously excluded firms, and because adoption is ordered by data quality the entrants are systematically worse than the incumbents; since data-generated knowledge is partly non-excludable, every firm loses, adopters included. Dilution arrives first: early in the path there are almost no adopters for relief to work on, while the entrants are the worst-data firms in the industry.

The result is a trough. In our preferred calibration welfare falls 8.7% below its initial level over the first 34% of the path and only then rises, ending at 1.9 times the initial level. The depth rises with the free-riding share, from 0.5% at λ = 0.15 to 23% at 0.50 (8.6% at the central 0.30), and it requires the pool's accuracy to be driven by the quality of its contents rather than by their breadth, a condition we test in Section 3.6. It is not a multiple-equilibrium artefact: an analytical decomposition (a relief term proportional to adoption depth meeting a dilution term proportional to the entrants' quality gap) puts the crossing at the trough, verified numerically to within 3×10⁻⁴. The policy implication inverts the usual question. Because the trough precedes the gain, the decision that matters is not *how much* to harmonise, since the break-even cost is 2 to 230 times any plausible platform cost, but *how fast* and *in what order*. One-year and ten-year programmes have the same cost and terminal state, yet over a five-year horizon the first returns 1.8 times the status quo and the second less than doing nothing: the loss scales with the time spent in the trough.

The trough is also deepest where harmonisation is most needed. Moving from the companion paper's assumed type shares to China's official 2023 structure more than doubles the loss, significantly so across 40 paired draws. The relationship does not turn over: depth rises monotonically to the extreme of a single type, where dilution proceeds from inside the type rather than across types, and China sits at two thirds of that limit. It is absent when data are fully excludable (λ = 0), and in the (γ, λ) plane three regimes appear: invest now, invest but only all at once, and do not invest; the last covers two fifths of the plausible parameter space.

The paper makes four contributions. First, it identifies a transition-cost mechanism in data-intensive technological change distinct from the standard adoption externality: the entrants who make a data commons valuable arrive first, and their arrival is what makes it temporarily worthless. Second, it decomposes the welfare effect of compatibility investment into relief and dilution terms in closed form, with an interpretable crossing condition. Third, it replaces two assumed parameters, the type shares and the cost of compatibility, with sourced values, and shows that the qualitative results survive while the quantitative ones strengthen. Fourth, it shows that the transition cost depends on the order of harmonisation: completing the high-quality block before the long tail cuts the trough by a third, while harmonising within each region before across regions adds four-fifths to a two-region federation trough.

## 2. Materials and methods

### 2.1 The coordination game

The model has three levels — firm, pool, industry — and every result below is a fixed point of best-response adjustment across them, solved numerically on 40 independent populations. The structure follows Zhou et al. (2026a) so that the two papers are directly comparable. N firms are partitioned into three data-quality types φ ∈ {H, M, L} with shares n_φ. Data quality I_i ∈ [0,1] is drawn from a type-specific Beta with means 0.80, 0.50 and 0.20, adoption cost F_i from a type-specific uniform, [0.20, 0.40] million RMB for H down to [0.03, 0.08] for L, and genetic distance D_φψ runs from 0.20 for H–H to 0.80 for L–L. All distributional choices are inherited from the companion paper and listed in Appendix A of the SI.

If a share ρ_ψ of type ψ adopts, the quality of the shared pool as accessible to type φ is the distance-weighted average of what its adopters actually bring:

  S_φ = Σ_ψ n_ψ ρ_ψ Ī_ψ ω_φψ / Σ_ψ n_ψ ρ_ψ ω_φψ,  Ī_ψ = E[I_i | a_i = 1, φ_i = ψ],  ω_φψ = exp(−θ D_φψ),   (1)

in which ω is the decay of prediction accuracy with genetic distance (Scutari et al., 2016). The average genetic distance from type φ to the adopter centroid is

  d_φ = Σ_ψ n_ψ ρ_ψ D_φψ / Σ_ψ n_ψ ρ_ψ.   (2)

Ī_ψ is the mean quality of the *adopters* of type ψ, not of the type. Because the premium rises in I_i, adoption is ordered by data quality within a type, so the two differ whenever adoption is partial: at the status quo the low-R&D adopters average 0.46 against a type mean of 0.20. Since Ī_ψ depends on who adopts, (1) and the adoption rule are solved jointly (Appendix A.2). Aggregating over type means instead leaves the terminal state unchanged but deepens the averaged-path trough from 8.4% to 14.5%, because a pool built from mean firms is better at the status quo and has further to fall; this paper reports the smaller of the two figures.

The technical premium from adoption is

  V_φ = α I + (1 − λ) β S_φ − γ d_φ,   (3)

with α = β = 0.5, γ = 0.45 and θ = 2.0. The parameter λ ∈ [0,1] is the fraction of the pool's benefit that accrues to non-adopters: data-generated knowledge is partly non-excludable, so a firm that does not adopt nonetheless captures λβS of it. A firm adopts if and only if F_i < V_i, taking the composition of the pool as given: at N = 1,000 no single firm moves S_φ by more than 0.1%, and the trough depth is unchanged between N = 500 and N = 2,000 (Section 3.6). Equilibrium adoption solves the fixed point ρ = ρ\*(ρ), the empirical share of type-φ firms with F_i < V_i. Seven widely separated initial conditions converge to the same allocation up to a single firm, the spread in terminal adoption never exceeding 0.001, and the fixed point is located to 5 × 10⁻⁴ in pool quality, the granularity a finite population allows.

Two features of Eq. (3) matter, both inherited from the companion paper: the penalty −γd_φ falls on adopters only, and S_φ enters with weight (1 − λ) in the premium and λ in the spillover, so the total weight of pool quality in welfare is one whatever λ is. Together they make dilution operate on everyone (Appendix A).

### 2.2 Compatibility investment

We introduce a scalar c ∈ [0,1] measuring the share of the germplasm misalignment removed: the fraction of the distance between any two firms' germplasm closed by a common reference population, harmonised phenotyping and a shared marker panel. It acts on the penalty:

  γ(c) = γ (1 − c).   (4)

Two things usually bundled into "data sharing" are not the same object here. Aligning marker panels is a precondition for pooling files but does not make one firm's training set informative about another's germplasm: accuracy across genetically distant material is governed by the relationship between training and target populations (Scutari et al., 2016). What reduces the penalty in (4) is a *common reference population*: lines drawn from both gene pools, genotyped on one platform and phenotyped in a common set of environments, as data-driven pooling of diverse material is in field settings (de Sousa et al., 2021). Panel alignment is necessary, cheap and insufficient; the reference population is the binding object, and it is what c measures and κ prices.

An alternative lets c compress the effective distance, D(c) = D exp(−ηc), altering the pool weights ω and introducing a free parameter η; Section 3.6 reports it, and it leaves every conclusion intact. We prefer (4) because it has no free parameter and c then reads directly as the share of misalignment bought off.

Investment costs κ per firm for full harmonisation, incurred once and borne by every firm in the industry. c is a public technical state, not a firm-level choice: the model has no second strategy c_i under which some firms buy compatibility and others do not. Because compatibility is non-rival, κ is best read as each firm's compulsory share of a public platform plus its own compliance cost, and we calibrate it that way in Section 2.6. A voluntary regime, in which only paying firms face γ(1 − c), is a different game with a different equilibrium, and it is not the one analysed here.

### 2.3 Welfare

Social welfare is the sum of two components: the spillover that every firm receives, and the surplus that adopters earn net of their adoption cost,

  W(c) = λβ Σ_φ n_φ S_φ(c) + Σ_φ n_φ E_φ[(V_φ(c) − F)⁺],   (5)

where the second term uses the envelope property of the adoption decision. Write Π(c) for the first term, the *pool channel*, and A(c) for the second, the *adoption channel*. Both are measured in million RMB per firm per year, the same units as F and V.

One point about units carries through. Π converts an accuracy index into money through β, so W measures the value of usable breeding information plus the adoption surplus, not accounting profit: an 8.7% fall in W is a fall in that imputed value, not in what a firm earns. At baseline W is 0.092 million RMB per firm against industry R&D spending of 0.872, so it is worth 10.5% of one year's research budget; the trough costs 0.9% of it and the terminal gain 9.1%. And Π(c) depends on c only through the composition of adopters, since in specification (4) the distances do not move, which is what makes the decomposition interpretable: any change in Π is a pure composition effect.

### 2.4 The two-channel decomposition

Differentiating Eq. (5) with respect to c and applying the envelope theorem to the adoption integral gives three terms,

  dW/dc = P(c) + G(c) + D(c),   (6)

  P(c) = β Σ_φ n_φ [λ + (1 − λ) ρ_φ] ∂S_φ/∂c,  G(c) = γ Σ_φ n_φ ρ_φ d_φ,  D(c) = −γ (1 − c) Σ_φ n_φ ρ_φ ∂d_φ/∂c.

P is the composition feedback of pool quality, signed by whether the marginal entrant brings more or less than the pool holds. G is direct relief of the penalty, non-negative for non-negative parameters. D is the composition feedback of genetic distance, unsigned because admitting distant firms can raise the distance to the centroid as easily as lower it. What matters is the asymmetry: G is collected by adopters and grows as they arrive, while P is charged to everyone from the first entrant. A trough needs P + D < −G.

**Result 1 (transition trough).** *Let c ↦ (ρ(c), S(c), d(c)) be an equilibrium path selected as in Section 2.1. If λ > 0 and the L type is rationed at c = 0 (ρ_L(0) < 1), then dW/dc|₀ < 0 whenever P(0) + D(0) < −G(0). Since W(1) − W(0) > 0 for γ above a threshold, W has an interior local minimum.*

The result is an existence statement: it does not establish that the minimum is unique, nor that the path has a single trough. It is a condition on the relative magnitude of the three terms rather than a closed-form threshold, since the threshold depends on the full distribution of F and I. It delivers a diagnostic: the trough exists when the marginal entrant falls below the pool average and adoption is shallow. The two properties it implies, that the trough vanishes under full excludability and that it deepens with fragmentation, are derived and tested numerically in Appendix I and Section 3.3.

### 2.5 Type shares from official statistics

The companion paper calibrated two objects by assumption: the type shares (n_H, n_M, n_L) = (0.03, 0.15, 0.82) and, implicitly, the absence of any compatibility cost. Both are now replaceable with sourced values; this subsection and the next two do so and report the consequences.

China's 2023 seed-industry census counts 8,721 crop seed enterprises with seed revenue of RMB 125.7 billion and R&D spending of RMB 7.6 billion (China Seed Business Network, 2024, reporting Ministry of Agriculture and Rural Affairs data). About 500 (5.7%) hold their own bred varieties, 144 (1.7%) are integrated across breeding, propagation and marketing, and 69 form the national "seed team"; the remaining 7,900 (90.6%) are production-and-marketing firms without a breeding programme. An official commentary puts the share with any breeding capacity at "less than 10%" (China Agricultural Information Network, 2025), which implies 821 firms with a breeding programme; 677 of them breed without an integrated pipeline.

Mapping these categories onto data-quality types takes one judgement: H goes to the 144 integrated firms, whose genotyped, multi-environment pipelines generate the I ≈ 0.8 data defining the type; M to the 677 breeding firms without an integrated pipeline, which breed but do not genotype systematically; L to the 7,900 production-and-marketing firms, which generate no structured genotype–phenotype data. A stricter variant assigns M only to the 356 firms that hold varieties of their own besides the integrated 144, moving the other 321 into the tail and raising w_L to 0.943. Table 1 reports both variants.

**Table 1.** Type shares under four calibrations.

| Calibration | n_H | n_M | n_L |
|---|---|---|---|
| Companion paper (assumed) | 0.030 | 0.150 | 0.820 |
| China 2023, all 821 breeding firms split H/M | 0.017 | 0.078 | 0.906 |
| China 2023, own-variety holders only (500) | 0.017 | 0.041 | 0.943 |
| India, 10–15% of ~550 firms do R&D | 0.020 | 0.130 | 0.850 |

The India row uses the finding that 10–15% of roughly 550 private seed companies do research and development, about 80% depending on public varieties (Sathguru/SeedNL, 2023; see also Spielman et al., 2014), as an out-of-sample check rather than an independent case.

The companion paper's assumption is therefore *conservative*: the sourced Chinese structure is more fragmented, w_L between 0.906 and 0.943 against an assumed 0.820, so every result below is a lower bound on what the published calibration delivers.

One caveat: the I-distributions attached to each type are inherited unchanged. Our claim is not that Chinese firms have exactly these distributions, but that the type shares driving the composition dynamics can be read off official statistics, and that results vary smoothly in them until the high-quality core disappears.

### 2.6 The cost of compatibility: two independent anchors

κ is the per-firm cost of full harmonisation, constructed bottom-up and top-down; the two agree to within two orders of magnitude, and both sit far below the break-even value of Section 3.7.

*Bottom-up.* For the reason in Section 2.2, the anchor prices a common reference population rather than the reuse of existing genotypes. A panel of 2,000 lines, consistent with public genomic-selection pilots (Grattapaglia, 2022), costs US$12 per sample to genotype on a mid-density targeted panel against more than US$20 for sequencing or arrays (Dreisigacker et al., 2026), with phenotyping in two environments, assumed at US$100–200 per plot, dominating the total: US$0.42–0.86 million, or RMB 3.1–6.2 million, hence κ = 0.00035–0.00071 million RMB per firm over 8,721 firms.

*Top-down.* A national shared breeding-services platform is a larger object: genotyping, phenotyping, bioinformatics, data management and coordination. The closest analogue is the CGIAR Excellence in Breeding Platform, budgeted at US$68 million over six years, with genotyping, phenotyping and bioinformatics at US$37.9 million, or US$6.3 million a year (CGIAR, 2021). Scaled to one national industry over five years at one half to one and a half times, this gives US$16–47 million, or RMB 114–341 million, hence κ = 0.0130–0.0391 million RMB per firm.

**Table 2.** Two independent anchors for the per-firm cost of full harmonisation, against the break-even value κ\*.

| Anchor | Total cost (RMB m) | κ (RMB m per firm) | κ\*/κ |
|---|---|---|---|
| Reference panel, technical (low) | 3.1 | 0.00035 | 228 |
| Reference panel, technical (high) | 6.2 | 0.00071 | 112 |
| National platform, 5 years (low) | 114 | 0.0130 | 6.1 |
| National platform, 5 years (high) | 341 | 0.0391 | 2.0 |

We carry the platform-high anchor of κ = 0.0391 as the conservative case throughout; it is roughly half of the break-even value, so the qualitative conclusion is not sensitive to the choice among these four anchors, though the reported benefit–cost ratio is.

### 2.7 Accounting conventions

Welfare is a per-firm mean in million RMB at 2023 prices against a common baseline; the accuracy index is floored at zero; the trough is computed within each population rather than on averaged curves; and the companion paper's quality bonus is evaluated over the contributors' pool, where it does not pay for itself anywhere in its operative range. Appendix B sets out these four corrections to Zhou et al. (2026a) and what each changes.

Unless stated otherwise, results use N = 1,000 firms per population, 40 populations and a grid of 51 points on c ∈ [0,1]; the extension tables of Sections 3.5–3.6 use smaller population sets and a 41-point grid, noted where they appear. Every number quoted in the text is either recomputed by a regression harness or committed as a table alongside the code (Appendix B of the SI).

## 3. Results

### 3.1 The trough

Figure 1a traces welfare along the harmonisation path for four calibrations. Under the companion paper's assumed shares (w_L = 0.82) the averaged path falls 3.2% before recovering; under the sourced Chinese structure it falls 8.4% (w_L = 0.906) to 11.7% (0.943), and under India's 4.6% to 7.7%. The trough sits at c = 0.34, and the industry is not better off than at c = 0 until c = 0.62: six tenths of the path lies below the starting point. The terminal gain is large, welfare at c = 1 being 1.87 times its initial level, but it accrues entirely after the trough.

Figure 1b reports the trough depth with 95% confidence intervals from 40 paired populations. The intervals are narrow because the trough is systematic, not sampling noise: the per-population standard deviation is 0.0011 against a mean depth of 0.0080, so the depth is 8.7% of baseline welfare with a standard error 2.1% of itself. The paired difference between the sourced and assumed calibrations is −0.0044, bootstrap interval [−0.0048, −0.0041], so the deepening from the official shares is unambiguous.

Two trough estimators are in use (Appendix B defines both). Figure 1a and the harness use the averaged path, whose depth is −0.0078 million RMB per firm at c = 0.34; every percentage here, including the 8.7% of the abstract, is a per-population mean, −0.0080 at c = 0.36, which runs 3% deeper because averaging before minimising biases the minimum toward zero.

<!--FIG 1-->

The depth survives three checks. It is not a multiple-equilibrium phenomenon: at six investment levels solved from seven initial conditions the spread in terminal adoption is at most 0.001. It is not a numerical artefact: the decomposition of Section 3.2 reproduces the numerical derivative to within 3 × 10⁻⁴. Nor does it depend on how the investment enters (Section 3.6).

### 3.2 Why: the two channels

Figure 2a decomposes the level of welfare into Π(c) and A(c). Between c = 0 and the trough the pool component falls 25%, from 0.0838 to 0.0630 million RMB per firm, while the adoption surplus rises from 0.0082 to 0.0209: the loss is 1.6 times the gain. Beyond the trough the surplus accelerates and welfare turns up. Figure 2b shows the marginal version: the pool channel is negative throughout, deepening from −0.072 at c = 0.01 to −0.140 at c = 0.71 and then easing to −0.050 at c = 0.91 as entry decelerates, while the misalignment channel is positive throughout, rising from +0.032 to +0.344 as adoption deepens. They cross at c = 0.34, within three grid points of the minimum in Figure 2a, which is flat to 0.4% across that stretch. The mechanism in one sentence: *harmonisation pays incumbents only once there are enough adopters to relieve, and it charges everyone from the first entrant onwards.*

At c = 0.01 the two channels net to −0.040 million RMB per firm per unit of c, so a single percentage point of harmonisation costs about 400 RMB per firm per year on an investment whose average return over the full path is positive and large. Any evaluation in the first year of a programme observes precisely this.

Figures 2c and 2d show who the entrants are. At c = 0, 8.3% of low-R&D firms adopt, against 84% of high-R&D and 63% of medium-R&D firms; since low-R&D firms are 90.6% of the industry, they already hold 54% of the pool's weight. Their adoption rate then runs to 100% against 98% and 99%; their share of pool weight rises from 0.54 to 0.90 and the pool's mean data quality falls from 0.54 to 0.23. The dilution is not the incumbents getting worse, since their own data are unchanged; it is the composition of the pool changing around them, in two steps. Across types the entrants are those whose data are weakest; within a type they are the ones whose own I is highest, and they arrive first. The marginal low-R&D firm becomes viable at V_L = 0, which the path reaches at c ≈ 0.23, after which entry is driven by the pool premium rather than by penalty relief; the entrant is still below the pool average, which is why pool quality keeps falling to c = 0.71 after the penalty has done most of its work.

<!--FIG 2-->

Two orderings carry this mechanism and point in opposite directions. *Within* a type, the firms that adopt first are those with the best data — the profitability ordering of the diffusion literature (Griliches, 1957), which in breeding appears as a capacity gradient, genomic selection being routine in multinational programmes and rare in small public ones (Lorenz and Wartha, 2021; Coe et al., 2020). *Across* types, the firms that enter as the penalty falls are those with the worst data, the reverse of the classical case. The two are driven by different terms: Griliches' by the private return αI, ours by the pool premium (1 − λ)βS, worth most to firms whose own data are worth least, and by the penalty γd that keeps them out. A subsidy to the fixed cost attracts the strong first; relief of the misalignment penalty attracts the weak first, and relief is what harmonisation does.

That the entrants are weaker is a premise with an observable consequence: as compatibility improves, participation should rise fastest among the weakest-data firms, and pool quality should fall as the number of contributors rises. A platform whose membership instead grew quality-ascending would lose both the dilution channel and the trough. A membership roster read this way is a direct test, and we know of none: it needs, for one platform, the date each member joined and a measure of its data quality then.

### 3.3 Comparative statics

*Free-riding.* Full excludability eliminates the trough, and it does: at λ = 0 the welfare curve is monotone increasing, while at the Chinese shares the depth runs from essentially nothing at λ = 0.05 to 23% at 0.50, and near the calibrated point a doubling of the non-excludable share multiplies the loss sixteenfold (−0.5% at 0.15, −8.6% at 0.30; Figure 3a). The trough is a public-good phenomenon, and because λ belongs to the access rules rather than the technology, it is the one scope condition policy can move. Our central 0.30 is an institutional reading: records held by public programmes leak readily in a fragmented industry, which pushes λ up, while fitted prediction equations stay inside the firm; weak protection for phenotypic data argues for the upper half of the range.

*Fragmentation.* The trough deepens with w_L, and it does: −0.0036 at w_L = 0.82, −0.0080 at 0.906, −0.0108 at 0.943. A fragmented industry has a long tail whose data would dilute the pool, and harmonisation is precisely the policy that admits them, so the countries with the most to gain face the most damaging naive sequence.

Figure 1b continues the sweep to the limit. The per-population depth rises monotonically to −0.0128 at w_L = 1.00, and there is no interior maximum: the most fragmented industry is the most exposed. That is a difference from the companion paper's aggregation, and it is informative about where dilution comes from. When each type is represented by its mean firm, a pool with one type left cannot be diluted from the outside, and the trough must vanish at w_L = 1; when the pool is built from the adopters themselves, the remaining type is diluted from the inside, because its early adopters are the best of it. The Chinese structure, at 0.906, sits at two thirds of the boundary value. Fragmentation also depresses the status quo, the equilibrium adoption rate at c = 0 being 13.8% under Chinese shares against 21.8% under the assumed ones. Figure 3b reports the same depth under seven alternative specifications, taken up in Section 3.6.

<!--FIG 3-->

*Misalignment.* Raising γ deepens the trough and shrinks the terminal gain. At λ = 0.30 the path is monotone up to γ ≈ 0.29; the trough is −0.0069 at γ = 0.43 and −0.0227 at 0.675, and the terminal gain falls from 0.086 at 0.255 to 0.064 at 0.675. A high γ rations adoption tightly at c = 0, leaving a valuable pool for harmonisation to destroy; combined with a high free-riding share it makes the programme not worth doing at all, which is the red region of Figure 4a.

### 3.4 A policy map

Figure 4a maps the (γ, λ) plane into three regimes at the conservative κ = 0.0391, counting a cell as having a trough if the welfare loss exceeds 0.002 million RMB per firm — 2.2% of baseline welfare, well above numerical noise. Of 315 cells, 114 are "invest now" (monotone, worth it), 77 are "invest all-at-once" (a trough exists but the terminal gain covers the cost) and 124 are "not worth it". The trough is absent in every cell with λ = 0, confirming the excludability property across the whole space.

Figure 4b sweeps κ across the four anchors of Table 2. The green set barely moves, from 114 cells at the calibrated anchor to 115 at the technical one: cheaper genotyping buys almost none of it. What it buys is the red set, falling from 124 cells to 77 (κ = 0.00071), and those cells become amber rather than green, because a cheaper kit removes the cost objection but not the trough; the amber set widens from 77 to 123 cells, 24% of the grid to 39%. Technical progress converts "not worth it" into "do it at once" and leaves "phase it" where it was. What moves the green boundary is not a cheaper kit but a different access rule, which is why Section 4.2 acts on access rather than on price.

<!--FIG 4-->

Moderate misalignment and limited free-riding make harmonisation an ordinary investment that can be phased; severe misalignment makes the status quo a small, high-quality pool worth more than a large, mediocre one. The middle band, where most plausible values sit, must be done discontinuously.

A third margin acts on the composition of the pool rather than the penalty: not whether firms join but what they bring. A pool reserved for contributors whose data clear a standard raises welfare at c = 0 by 0.0154 million RMB per firm against a trough of −0.0080, twice the trough and with a standard error of 0.0003. With breadth priced it falls to 0.0026, still above the 0.0018 trough of that specification (Appendix D).

### 3.5 Which pairs first

Replacing the scalar γ(c) = γ(1 − c) with penalties γ_kj(c) = γ(1 − c·m_kj), where m_kj ∈ {0,1} records whether the pair (k,j) is covered, leaves every equation intact and adds one degree of freedom: the order in which pairs are covered. With two equal stages, the first covering m^A and the second m^B, and with total cost and terminal state held fixed, the order alone moves the trough. Table 3 and Figure 5a report the three orderings definable on three types, on the same 32 populations and grid.

**Table 3.** The same investment, the same endpoint and the same cost, under three orderings of relief. Thirty-two populations, Chinese calibration.

| Ordering (two equal stages) | Trough (% of W(0)) | Reached at c = | Time below W(0) | 5-year NPV ratio |
|---|---|---|---|---|
| Simultaneous (all pairs together) | −8.3 | 0.35 | 59% | 1.090 |
| Elite block first, then the tail | −5.4 | 0.70 | 22% | 1.082 |
| Tail first, then the elite block | −9.6 | 0.18 | 29% | 1.436 |

First, ordering is free and moves the trough by a third. Completing the H–M block before the pairs that involve the L tail cuts it from −8.3% to −5.4% and the time below the starting point from 59% of the programme to 22%, with the same cost and endpoint; advancing both masks together along a common c reproduces the simultaneous path to numerical precision, so the effect is ordering, not the masks.

Second, the mechanism is Eq. (6): relief is multiplied by adoption depth and dilution by the entry it triggers, so the pair worth relieving first is the one whose adopters are already in and whose entrants are nearly exhausted. High-R&D firms are five-sixths adopted at c = 0 and the L tail 8%, so relieving the elite banks relief before paying for dilution and relieving the tail does the reverse.

Third, and this is why the paper does not end with "elite first", the ordering that minimises the visible trough is not the one that maximises welfare. The tail-first path has the deepest trough (−9.6%) but the shortest: it reaches its terminal level by c ≈ 0.5, and its five-year NPV of 1.44 is 32% above the simultaneous path, half the improvement that compressing the same programme to one year delivers (1.77). Both work through the same channel, shortening the calendar over which the industry sits below its starting point. A planner judged on measured welfare prefers the tail, one judged on whether the programme survives prefers the elite, and at least one of the two orderings beats the simultaneous path on each measure.

Equal stage halves and a five-year horizon could be producing the result; neither changes the ranking. Elite-first's trough holds between −5.4% and −5.5% for any split of cost between stages, and tail-first's within −9.3% to −9.6%, but its NPV falls from 1.64 to 1.25 as the tail lengthens, because ordering and speed on the tail are one instrument seen twice (Appendix C).

One caveat governs all three rows. Welfare is a per-firm mean, so a policy that helps the 90% by a little dominates one that helps the 3% by a lot — a normative choice, not a technical one. Reweighting so that one high-R&D firm counts as k low-R&D firms strengthens elite-first without reversing the ranking (Appendix C): at k = 20 its trough falls to −0.9% against a tail-first −9.9%, and the tail-first lead over it falls from a third to 16%. What survives is the mechanism: relieve first the pair whose relief is largest relative to the entry it triggers.

Geography is a fourth ordering, and the pathological one. Two regions, A calibrated to the Chinese structure and B to a more fragmented one, sit at cross-region mean distances 1.5 times the intra-region average, as between distinct heterotic pools. Federating costs a panel representing both pools, twice κ per firm, and done at once yields a markedly deeper trough than a single region: −14.6% against −8.3%, with a terminal gain 8% lower. Two controls put the cause in distance rather than size (Table 4, Figure 5b): holding composition and distance fixed leaves the trough unchanged (−8.3%), and adding the distance reproduces the whole effect (−14.8%). The levels are illustrative; what the comparison delivers is the order of paths.

**Table 4.** Federated paths and the controls that locate their cost. The first four rows are computed on 32 populations, the two control rows on 16.

| Path (two regions unless stated) | Cost | Trough (% of W(0)) | Reversals after the troughᵃ | Terminal gain |
|---|---|---|---|---|
| One region (China) | κ | −8.3 | 0 | 0.0800 |
| Two regions, all at once | 2κ | −14.6 | 0 | 0.0740 |
| Two regions, geography first | 2κ | −27.2 | 1 | 0.0740 |
| Two regions, elite block first | 2κ | −11.7 | 0 | 0.0740 |
| Control: two regions, same composition, no extra distance | 2κ | −8.3 | 0 | 0.0800 |
| Control: two regions, same composition, distance 1.5× | 2κ | −14.8 | 0 | 0.0733 |

ᵃ Local minima lying above the starting level. Only the geographically ordered path has one, at p ≈ 0.75.

Appendix H gives the mechanism and the distance gradient (the one-shot trough is not monotone in φ, so Table 4's φ = 1.5 is a worst case), and shows that coverage weakens the penalty for federating at all but not for federating by geography. The lesson is not that pooling across regions is wrong but that a partner's worth is set by how close its material is: a distant partner adds little accuracy and everything to dilution, so the form that works is a federation of neighbouring pools, completed in order of genetic proximity.

<!--FIG 5-->

### 3.6 Robustness

Figure 3b collects the trough depth across seven specifications, all computed as per-population means with 95% confidence intervals. The trough survives: replacing penalty removal by distance compression gives −0.0089 against −0.0080 for the main specification; varying the decay parameter from 1 to 4 leaves the depth essentially unchanged (−0.0090 and −0.0088), which is reassuring because η is the one free parameter in that specification; imposing the accuracy floor gives −0.0080. The only substantial movement is along λ, as expected.

Two further checks are cheap to state. The depth is insensitive to the number of firms — at N = 500 and 2,000 it is within 2% of its N = 1,000 value — and to the speed of the best-response dynamics, because we compute the fixed point rather than the path to it.

**Coverage.** The model prices a pool by its quality and says nothing about its breadth: S is an average, so 500 firms' germplasm is as informative per marker as 8,000. This is the assumption most worth attacking, because the marginal entrant of Section 3.2 is precisely the firm that makes the pool broader. Replacing S_φ with A_φ = S_φ C(p), where C(p) = p/(p + K0), p is the participation share and K0 the participation at which accuracy reaches half its maximum, returns the specification above exactly as K0 → 0 (Appendix E gives the numbers).

The trough is not robust to coverage, and the threshold is sharp. On 16 populations, and therefore slightly shallower at K0 = 0 than the 40-population figure of Section 3.1, the simultaneous path's depth is −8.3% at K0 = 0, −5.5% at 0.01, −2.0% at 0.02 and zero from 0.03. Quality and breadth substitute where the margin binds early: the entrant dilutes the average but extends the pool, and once about a sixth of the pool's value comes from breadth, the second effect wins. The ordering result, by contrast, strengthens. At K0 = 0.01 elite-first's trough falls from −5.3% to −2.3%, and at K0 = 0.02 tail-first is the only ordering with a trough at all (−3.4%) while still earning the highest NPV (1.59 against 1.19 and 1.15). Coverage relocates the trough from harmonisation to mis-sequencing.

Which regime an industry occupies depends on how concentrated its germplasm is, and our data cannot settle it: 5.7% of firms hold their own varieties, but we do not observe how much of the industry's germplasm those varieties contain. Neither answer changes the advice, so we do not force a value; Appendix E reports the two breadth measures and the quality floor with breadth priced (0.0026 rather than 0.0154).

### 3.7 The break-even cost

Because the terminal gain is large, whether to harmonise has an easy answer; the question that binds is how fast it is done, which is where this section ends. Setting W(1) − W(0) equal to κ gives a break-even cost per firm of κ\* = 0.080 million RMB for the preferred calibration, 0.073 to 0.095 across the calibrations of Section 2.5. Every anchor in Table 2 sits below κ\* (Figure 6a), by a factor of 2.0 for the most conservative platform estimate and 228 for the technical reference-panel estimate.

The comparison is narrowest: one year's terminal gain against a one-off cost. If the gain persists the bound rises by the annuity factor, twelvefold over twenty years at 5%, so every anchor clears it by a wider margin.

At industry scale the annual gain is RMB 695 million, 9.1% of R&D spending, against a cost of 0.04% to 4.5% of one year's R&D: a static benefit–cost ratio of 2.0 to 228.

No plausible cost makes harmonisation marginal; the interesting question is why it does not happen.

### 3.8 Speed and the political horizon

A planner who must complete the programme over T years, spending κ/T in each, delivers welfare W(min(1, t/T)) in year t. Figure 6b plots the NPV of that programme relative to doing nothing at a 5% discount rate for horizons of 5, 10 and 20 years. Over twenty years the NPV falls monotonically, from 1.84 times inaction at T = 1 to 1.60 at five years, 1.37 at ten and 1.04 at twenty.

The sharper result concerns the horizon over which the programme is actually evaluated. Over five years, one political cycle, completing in one year returns 1.77 times the value of inaction, three years returns 1.40, five years returns 1.09, and six years or more returns *less than doing nothing*. Over a ten-year horizon the critical phase-in length moves out to about twelve years. A programme that cannot complete within the evaluation window does not merely deliver a fraction of the gain; it delivers a loss.

This asymmetry is the paper's central policy claim. Programmes completed in one year and in twenty have the same undiscounted cost and the same terminal state; they differ only in how long the industry spends under the trough, and that difference is worth more than the programme itself: compressing a five-year phase-in to one year adds NPV equal to 7.0 times the programme's total cost.

Three qualifications apply. A one-year programme is not feasible, genotyping and phenotyping taking at least two breeding cycles; the relevant comparison is between two to three years, which returns 1.57 to 1.40 over five years, and the administratively convenient five to ten, which returns 1.09 to 0.89. The monotonicity holds for T ≤ 10, beyond which the five-year NPV flattens near 0.89. And the planner is assumed able to borrow at the social discount rate; funded instead from an annual budget line, the phase-in is set by the budget and the trough becomes unavoidable, in our reading the proximate cause of the pattern.

The trough is a loss of surplus rather than a cash flow, but a government that wants the industry whole through it must convert the one into the other. Holding firms at their pre-programme welfare costs a third of the investment at T = 5, or RMB 124 million at industry scale, and it buys what the paragraph above prices at 7.0 times the programme, namely not stopping. Figure 6c plots the bridge; Appendix G gives B(T) at every phase-in length, its industry-scale equivalents and the three caveats that attach to it.

<!--FIG 6-->

## 4. Discussion

### 4.1 Relation to the companion paper

Zhou et al. (2026a) showed that adoption subsidies are monotonically weak, that mandatory sharing with a quality bonus produces a phase transition at b\* = 0.25 but no welfare gain, and that the binding constraint is the misalignment penalty γ rather than the transferability decay θ; Zhou et al. (2026b) frames the same system as a genetically constrained data commons. This paper accepts that diagnosis and asks what happens when policy acts on γ, revising the companions in three ways. Conventional instruments act on F or on S, and neither addresses the object whose relief is worth 0.080 million RMB per firm, which compatibility investment dominates by an order of magnitude. In a comparison of equilibria harmonisation is unambiguously good, but policy operates in the transition, and there it is not. And the addressee changes, from breeders and funders to ministries of finance, with advice more specific than "build them all at once": do not spread a pool's completion over time, but stage the *membership*, high-quality block first. Appendix F places the composition externality alongside the credit-registry literature (Pagano and Jappelli, 1993; Jappelli and Pagano, 2002; Padilla and Pagano, 1997), where the verdict runs the other way.

### 4.2 Why pilots fail, and what to do instead

The trough predicts a specific and observable failure mode. A government launches a pilot, funds it at 10–20% of eventual scale, evaluates after two to three years, finds that measured industry profitability has fallen, and terminates the programme. On our numbers this is not a governance failure but the correct response to the evidence the pilot generates: at c = 0.2 the industry is 6–7% worse off than at c = 0.

The pilot format is therefore unsuited to this class of investment, and "scale up what works" inverts the causality. Who bears the loss is what a pilot cannot see. At c = 0.2 high-R&D firms lose 0.0064 million RMB each and low-R&D firms 0.0065, comparable in levels but 3.6% against 7.5% of their own baseline; weighted by population, 99% of the early loss and 90% of the terminal gain fall on the long tail. Loss and gain accrue to the same dispersed constituency, which is why such programmes are not opposed but left unsupported: a year-two evaluation measures almost exactly the welfare of the firms that would gain in year eight.

*Evaluate the counterfactual, not the level.* A pilot's welfare effect is negative by construction, so the correct comparison is with the path without it, and both lie below the pre-programme level.

*Order the relief by partner, not by calendar.* Completing the high-quality block before the tail cuts the trough by a third and the time below the starting point from 59% of the programme to 22%. It costs nothing and requires only a decision about which pairs the first reference population covers, which is why it is easily overlooked: it appears nowhere in a budget.

*Raise the floor before widening the door.* Minimum data standards, staged admission by data quality or public genotyping of applicants' germplasm all reduce dilution per unit of harmonisation; Section 3.4 prices that margin at 0.0154 million RMB per firm, twice the trough. Every item acts on material and measurement, not on file formats: an interoperability standard changes no quality gap and buys no relief in (4).

*Commit to the full path, and finance the trough.* A credible ex-ante commitment converts the trough from a decision point into a financing detail, priced in Appendix G at a third of the cost of a five-year programme; multi-year appropriations, statutory mandates with a fixed completion date and, where fiscal rules permit, borrowing against future gains serve the same purpose.

### 4.3 Limitations

Eight limitations bound the claims. The calibration is structural rather than estimated: distributions, distances and γ are inherited from the companion paper, so the results stay conditional on that structure. The free-riding parameter λ drives the magnitude but not the existence of the trough, our range of −0.0001 to −0.037 spanning more than two orders of magnitude; λ is not directly observable, so the existence claim is robust and the magnitude claim is not. The investment buys penalty relief, not a durable public asset, which biases the model against our own conclusion. The pool has quality but, in the baseline, no coverage, which is why 0.0154 is a bound; Section 3.6 puts coverage in and finds the trough survives only while accuracy is quality-driven, leaving which regime China occupies open. Welfare is a per-firm mean, the right weighting for an adoption question but not for a food-security one; Appendix C quantifies its effect on the ordering results. The model is static in the genetic dimension: harmonisation plausibly makes future harmonisation cheaper, which would flatten the trough, and this is the one channel that could overturn the policy conclusion. And there is no alignment tax: pooling existing genotypes would drop accuracy to the intersection of marker panels before anyone enters the pool, so the trough here is a lower bound.

An eighth is more serious. The model is partial equilibrium: no entry or exit, no seed price, no endogenous breeding investment. A worse pool should lower variety quality, hence seed prices, hence farm margins. That would lower welfare along every path; whether it would reorder them we cannot say, and it is the most important missing channel.

## 5. Conclusion

Data sharing in plant breeding is usually analysed as a problem of incentives: firms do not share because they cannot appropriate the returns. The framing is correct but incomplete. Where the pool has a quality dimension, the firms that would make it valuable are not the ones that join first: the first joiners have the worst data, their arrival dilutes the pool at once, and relief arrives only as adoption deepens.

The result is a welfare trough over the first third of the harmonisation path, costing 8.7% of baseline welfare in the industry we study and deeper where fragmentation is greater — that is, in exactly the industries for which harmonisation matters most.

The implication is not that harmonisation should be avoided, the break-even cost being 2 to 230 times any plausible platform cost and the terminal gain 1.9 times baseline welfare, but that sequencing is worth more than scale. Over one political cycle a programme completed in a year returns 1.8 times what inaction returns, a five-year phase-in barely more than inaction, and anything longer than six years less.

There are therefore two sequencing decisions. The first is *when*: the industry sits below its starting point for as long as the path is incomplete. The second is *in what order*: the pairs to harmonise first are those whose relief arrives before their dilution, which here means the high-quality block before the long tail. Getting it right cuts the trough by a third at no cost; the tail-first form maximises measured welfare and buys half of what compressing the whole programme into a single year buys, at the price of a deeper dip. Getting it wrong, by harmonising geographical neighbours first, makes the trough four-fifths deeper than covering both regions at once and more than three times as deep as a single region's. The binding constraint is neither money nor evidence but the arithmetic of who enters the pool before it is worth entering.

## Acknowledgements

[To be completed.]

## Funding

[To be completed.]

## Declaration of competing interest

The authors declare no competing interests.

## Data availability

The model code, the parameter file and all simulated data behind the results are openly available in the GitHub repository for this paper (https://github.com/yjthu/germplasm-harmonisation).

## Supplementary information

Nine appendices are provided as Supplementary Information: A (model summary, the aggregation of the pool, and the two premium features), B (regression harness, committed values, accounting corrections), C (sensitivity of the ordering and federation results), D (the quality floor), E (the coverage extension), F (the credit-registry analogy), G (the bridge cost B(T)), H (federation) and I (the properties of Section 2.4).

## References

CGIAR, 2021. Evaluation of the CGIAR Excellence in Breeding Platform: Inception Report. CGIAR Advisory Services, Rome.

China Agricultural Information Network, 2025. Seed industry revitalisation should strengthen the "backbone of the backbone". Ministry of Agriculture and Rural Affairs, Beijing, 18 August 2025.

China Seed Business Network, 2024. New trends in the seed market: how seed enterprises can position themselves in the innovation wave. Beijing.

Coe, M.T., Evans, K.M., Gašić, K., Main, D., 2020. Plant breeding capacity in U.S. public institutions. Crop Science 60(5), 2373–2385. https://doi.org/10.1002/csc2.20227

Dreisigacker, S., Vitale, P., Judon, P., Crespo Herrera, L.A., Kilian, A., Ng, E.H., Crossa, J., 2026. A public mid-density genotyping platform for genomic selection in wheat. Crop Breeding, Genetics and Genomics. https://doi.org/10.20900/cbgg20260005

Grattapaglia, D., 2022. Twelve years into genomic selection in forest trees: climbing the slope of enlightenment of marker assisted tree breeding. Forests 13(10), 1554. https://doi.org/10.3390/f13101554

Griliches, Z., 1957. Hybrid corn: an exploration in the economics of technological change. Econometrica 25(4), 501–522.

Jappelli, T., Pagano, M., 2002. Information sharing, lending and defaults: cross-country evidence. Journal of Banking & Finance 26(10), 2017–2045.

Lorenz, A.J., Wartha, C.A., 2021. Implementation of genomic selection in public-sector plant breeding programs: current status and opportunities. Crop Breeding and Applied Biotechnology 21(S), e394621S15. https://doi.org/10.1590/1984-70332021v21Sa28

Padilla, A.J., Pagano, M., 1997. Endogenous communication among lenders and entrepreneurial incentives. Review of Financial Studies 10(1), 205–236.

Pagano, M., Jappelli, T., 1993. Information sharing in credit markets. Journal of Finance 48(5), 1693–1718.

Sathguru Management Consultants and SeedNL, 2023. Mapping the landscape, challenges and opportunities for international seed trade in India: a fact-finding study. Hyderabad and The Hague.

Scutari, M., Mackay, I., Balding, D., 2016. Using genetic distance to infer the accuracy of genomic prediction. PLoS Genetics 12(9), e1006288.

de Sousa, K., van Etten, J., Poland, J., Fadda, C., Jannink, J.-L., Kidane, Y.G., Lakew, B.F., Mengistu, D.K., Pè, M.E., Solberg, S.Ø., Dell'Acqua, M., 2021. Data-driven decentralized breeding increases prediction accuracy in a challenging environment. Communications Biology 4, 944.

Spielman, D.J., Kolady, D.E., Cavalieri, A., Rao, N.C., 2014. The seed and agricultural biotechnology industries in India: an analysis of industry structure, competition, and policy options. Food Policy 45, 88–100.

Zhou, M., Yan, J., Peng, J., Zhang, Y., Pei, S., He, Z., 2026a. The data silo trap: a coordination game analysis of AI-driven breeding adoption in fragmented seed markets. Farming System, 100282. https://doi.org/10.1016/j.farsys.2026.100282

Zhou, M., Peng, J., Zhang, Y., Yan, J., 2026b. Biological limits to AI scaling in plant breeding: the governance challenge of genetically constrained data commons. Agricultural Systems 239, 104934. https://doi.org/10.1016/j.agsy.2026.104934

## Figure captions

**Fig. 1.** The welfare trough. (a) Change in welfare along the compatibility-investment path, ΔW(c) = W(c) − W(0), in million RMB per firm per year, for four calibrations of the type shares. The inset magnifies the trough. (b) Depth of the trough, in 10⁻³ million RMB per firm, with 95% bootstrap confidence intervals from 40 paired populations.

**Fig. 2.** Decomposition and composition. (a) Welfare split into the pool channel Π(c) and the adoption surplus A(c). (b) Marginal effect of investment, decomposed into the pool-dilution term (plotted as a loss) and the misalignment-relief term; the dashed line is the analytic net derivative of Eq. (6) and the grey dots are the numerical derivative of the aggregate welfare curve. (c) Adoption rate within each type, ρ_t; the dotted vertical line marks the point at which the low-R&D premium V_L turns positive. (d) Composition of the shared pool, as the share of pool weight held by each type. Panels (a) and (b) are computed on 24 populations and (c) and (d) on forty; the level minimum of (a) sits at c = 0.37 and the analytic crossing of the two channels in (b) at c = 0.34, the two differing by less than the width of the flat bottom of the trough. Chinese calibration (w_L = 0.906).

**Fig. 3.** Robustness. (a) Depth of the trough, in 10⁻³ million RMB per firm, as the free-riding share λ varies from 0 to 0.50, for the assumed and the Chinese type shares; the dotted vertical line marks the calibrated λ = 0.30 and the two annotated points are λ = 0.30 and 0.50. The percentages quoted in the text divide each depth by that λ's own baseline welfare, which rises with λ. (b) Depth of the trough under seven alternative specifications, in the same units, with 95% confidence intervals from independent populations.

**Fig. 4.** Policy regimes, and what a cheaper kit does to them. (a) The (γ, λ) plane at the conservative cost anchor κ = 0.039. Green: harmonisation is worthwhile and the welfare path is monotone, so it can be completed continuously. Amber: harmonisation is worthwhile but the path has a trough, so it must be completed discontinuously. Red: harmonisation destroys more value than it creates. Thick white lines are the regime boundaries — the trough-existence threshold (dashed) and the break-even cost (solid); the thin dotted lines are iso-depths of the trough, labelled in per cent of baseline welfare. The star marks the calibrated Chinese economy. (b) The size of the three sets as κ falls, in per cent of the 315 cells of the same grid. Vertical rules mark the technical anchor (κ = 0.00071) and the calibrated anchor (0.039), the dotted rule the break-even cost κ\*. The green set holds 115 cells below κ = 0.03 and loses one at the calibrated anchor; the amber set absorbs every cell that a lower price makes worth doing.

**Fig. 5.** Sequencing and federation. (a) Welfare along the same investment, as a percentage of W(0), under three orderings of relief: all pairs together, the high-quality block first, and the long tail first. Dots mark the minima, labelled as percentages of W(0); the two-stage paths complete each stage fully, so cost and endpoint are identical across the three. (b) Welfare relative to each path's own starting point for four federated paths, in 10⁻³ million RMB per firm. The three two-region paths end at the same level, so the panel compares routes to one destination; dots mark each path's deepest point. The geographic path both dips deepest and is the only one that rises and falls again after its trough.

**Fig. 6.** Cost, speed and the bridge. (a) Per-firm cost of harmonisation under four anchors (log scale) against the break-even value κ\*, with each anchor's ratio to κ\* labelled. (b) Net present value of a linear phase-in over T years relative to doing nothing, at a 5% discount rate, as a function of the phase-in length T and the evaluation horizon h; the solid black line is NPV = 1, the heavy white curves are iso-NPV contours labelled with their values, and the labelled horizontals mark the three evaluation horizons discussed in the text. (c) Cost of holding the industry at its pre-programme welfare level, B(T) = Σ E[max(0, W(0) − W(t/T))], as a function of the phase-in length, against the investment κ and the terminal gain κ\*.
