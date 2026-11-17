# Code and data repository

**Paper:** *Beyond the data silo trap: a transition-welfare analysis of germplasm harmonisation in fragmented seed systems*

This repository reproduces every number, table and figure in the manuscript and its Supplementary Information. It is self-contained: the only external dependency is the Python scientific stack, and the companion model package (`model/`) is vendored here.

---

## 1. Quick start — verify the paper

```bash
pip install -r requirements.txt
python run_A.py --verify-only
```

Expected output: **`24/24 passed`** in about two minutes, and a fresh `A_verify.csv`. The committed reference output is in `expected/verify_24_checks.txt`. A failure means a number quoted in the text has moved.

The 24 checks cover: adoption at the status quo; trough depth under four calibrations and trough location; three break-even costs; trough depth at λ = 0.15 and 0.50; the distance-mode specification; analytic vs numerical marginal welfare; the pool channel at c = 0.01; NPV ratios at T = 1, 5, 10; agreement of the two solvers (3-type vs K-cell kernels); the bridge cost B(T) at T = 5 and 10; nesting of the coverage kernel at K0 = 0 in both solvers; and the value of the quality floor at K0 = 0 and K0 = 0.02.

`run_A.py` recomputes everything from the model and compares against committed values with the tolerances printed beside each row. It reads no result CSV, so it is a genuine end-to-end test of the kernels.

**The two pool aggregations.** `amodel.solve` takes `pool_mode`, and the results in the paper use `'conditional'` (the default): the pool is built from each type's *adopters*, Ī_ψ = E[I_i | a_i = 1], which requires solving the pool and the adoption set jointly (`amodel.solve_flexible`). Passing `pool_mode='type-mean'` restores the earlier specification, in which each type is represented by its mean firm; that branch is byte-compatible with the pre-revision code and is what Appendix A.2 of the SI compares against. The same switch exists in the coverage kernel (`covmod.solve_cov`) and in the K-cell kernel (`amodel2.solveK`), and check 22 confirms that all three coincide at K0 = 0.

**Clean-room status.** The whole package was copied into an empty directory and every script was re-run from scratch: **41 of 41 committed CSVs regenerated with identical shape and zero numerical deviation**, and 24/24 checks passed (`expected/cleanroom_41_csv.txt` records the per-file comparison). Wall clock about 8 minutes with eight jobs in parallel, and the largest relative deviation across all 41 files is zero at 1e-9.

**What "reproduce" means here.** Every number, table and figure is regenerated from the model and the committed inputs; no result is hand-entered. Two things are *not* byte-identical across runs, by construction, and neither affects any value:

- the `.docx` files carry the zip entry timestamps that `python-docx` writes, and the `.pdf` figures carry a `CreationDate` field (7 bytes in a 31 kB file) — re-running rewrites those bytes and nothing else;
- the number of printed decimals in a CSV follows the installed pandas version (`0.07287139834399017` vs `0.0728713983439902`). Values agree to machine precision; the comparison in `expected/cleanroom_41_csv.txt` is therefore numerical, at 1e-9 relative, not a byte diff.

Floating-point *bit* patterns can also differ across numpy/BLAS builds. This is why `run_A.py` checks every statistic against a committed value with an explicit tolerance rather than demanding equality.

## 2. Rebuild the figures

```bash
python make_figs_v2.py     # Fig. 1-4 and 6 (PNG 300 dpi + PDF), ~40 s
python make_fig6.py        # Fig. 5, ~10 s
```

Both scripts read only the committed CSVs in this directory and write the same file names. Figure conventions: bold lowercase panel letters, no parentheses, top-left of each panel; single-panel figures carry no letter; titles centred.

## 3. Rebuild the manuscript

```bash
python Paper_A/build_docx.py                                  # -> Paper_A/Manuscript_A.docx
python Paper_A/build_docx.py Paper_A/Supplementary_Information_A.md Paper_A/Supplementary_Information_A.docx
```

`build_docx.py` converts Markdown to .docx, renders `X_ab` / `X^{ab}` as true Word sub/superscripts, sets code names in monospace, and embeds the six figures with their captions (the figure files are expected one level above `Paper_A/`, i.e. in this directory). `python Paper_A/build_highlights.py` writes the separate `Highlights.docx` the journal asks for, and `python make_ga.py` redraws the graphical abstract (`Graphical_abstract.png/.pdf`) from `A4_curve_China_2023_w_L0.906.csv`.

## 4. Full reproduction from scratch

Run in this order; each script writes its CSV into the directory that holds the scripts (all output paths are anchored to `os.path.dirname(__file__)`, so the package works from any working directory). Runtimes are for one desktop CPU core and are approximate.

| # | Script | Produces | Feeds | Time |
|---|---|---|---|---|
| 1 | `A4_calibration.py` | `A4_shares.csv`, `A4_curve_*.csv`, `A4_kappa_anchors.csv`, `A4_recalibrated.csv` | Table 1, Table 2, Fig. 1a, Fig. 6a | 2–3 min |
| 2 | `A5_significance.py` | `A5_significance.csv` | Fig. 3b | 2–4 min |
| 3 | `A6_decomp.py` | `A6_decomp.csv`, `A6_phase.csv`, `A6_agg_curve.csv` | Fig. 2a–b, §3.2 | 1–2 min |
| 4 | `A6_phase_fine.py` | `A6_phase_fine.csv` | Fig. 4, §3.4 counts (112/120/83) | 3–5 min |
| 5 | `A7_financing.py` | `A7_financing.csv`, `A7_curve.csv` | §3.8, Fig. 6b | 1–2 min |
| 6 | `A8_enrich.py` | `A8_composition.csv`, `A8_lambda_sweep.csv` | Fig. 2c–d, Fig. 3a | 3–5 min |
| 7 | `A8_wL_full.py` | `A8_wL_full.csv` | Fig. 1b, §3.3 | 3–5 min |
| 8 | `A8b_lambda_ext.py` | `A8_lambda_ext.csv` | Fig. 3a extension to λ = 0.50 | 2–3 min |
| 9 | `A9_instruments.py` | `A9_instruments.csv`, `A9_curve.csv`, `A9_bridge.csv` | §3.4 instruments, Appendix G B(T), Fig. 6c | 4–6 min |
| 10 | `A9b_floor.py` | `A9b_floor.csv` | Appendix D numbers | <1 min |
| 11 | `A10_federation.py` | `A10_summary.csv`, `A10_paths.csv` | Table 4, Fig. 5b | 3–5 min |
| 12 | `A10b_control.py` | `A10b_control.csv` | Table 4 control rows | 2–3 min |
| 13 | `A10c_ordering.py` | `A10c_ordering.csv`, `A10c_paths.csv` | Table 3, Fig. 5a | 3–5 min |
| 14 | `A11_incidence.py` | `A11_incidence.csv` | §4.2 incidence (95% / 89%) | 1–2 min |
| 15 | `A12_stage_robust.py` | `A12_stages.csv`, `A12_phi.csv`, `A12_paths.csv` | Appendix C.1–C.2 | ~9 min |
| 16 | `A13_weighted_ordering.py` | `A13_weighted.csv` | §3.5 caveat, Appendix C.3 | 2–3 min |
| 17 | `A14_coverage.py` | `A14_trough.csv`, `A14_ordering.csv`, `A14_federation.csv` | §3.6, Tables E1–E3 | 15–20 min |
| 18 | `A15_robust_extra.py` | `A15_coverage_measure.csv`, `A15_gate_coverage.csv`, `A15_lambda_max.csv` | Tables E4–E5, λ extension to 0.70 | 5–8 min |
| 19 | `A16_size.py` | `A16_size.csv` | §3.6 firm-count sensitivity (N = 500/1,000/2,000) | 3–5 min |
| 20 | `make_figs_v2.py`, `make_fig6.py` | `Fig1…Fig6` (PNG + PDF) | all figures | <1 min |
| 21 | `run_A.py --verify-only` | `A_verify.csv` | the 24 checks | ~9 min |

Scripts 2–19 are independent of each other and can be run in any order after step 1, with one exception: `A8b_lambda_ext.py` reads `A8_lambda_sweep.csv`, which `A8_enrich.py` writes, so A8_enrich must finish first. All of them import `amodel.py`.

## 5. Files

**Kernels.**
- `amodel.py` — 3-type kernel: pool quality with explicit type shares, premium, welfare, equilibrium fixed point, best-response dynamics.
- `covmod.py` — single-region coverage kernel: accuracy A_φ = S_φ · N/(N + K0), returning to the baseline bit for bit at K0 = 0 (check 22).
- `amodel2.py` — general K-cell kernel: K = regions × types, pairwise coverage masks, region weights. Reduces to `amodel.py` bit for bit when K = 3 and the mask is uniform (this is check 19 of the harness; `check2_kernels.py` prints the deviation, 4.2 × 10⁻¹⁷).
- `model/` — the companion paper's firm generator, distance matrix, accuracy index and config, vendored so the repository runs standalone. `amodel.py` prefers a local `model/` and falls back to `../data-silo-trap/model` if absent.

**Result tables** (CSV, one row per configuration): `A4_*`, `A5_*`, `A6_*`, `A7_*`, `A8_*`, `A9_*`, `A10*`, `A11_*`, `A12_*`, `A13_*`.

**Paper sources.** `Paper_A/manuscript.md` (main text), `Paper_A/Supplementary_Information_A.md`, `Paper_A/build_docx.py`.

**Reference output.** `expected/verify_24_checks.txt`, `expected/A_verify.csv`.

## 6. Calibration and seeds

| Symbol | Value | Source |
|---|---|---|
| N | 1,000 firms per population (8,721 in industry aggregates) | census, see manuscript §2.5 |
| Type shares (n_H, n_M, n_L) | (0.017, 0.078, 0.906); variants 0.943, 0.85, 0.90, 0.82 | China 2023 census; India fact-finding study; companion paper |
| α, β | 0.5, 0.5 | companion paper |
| γ | 0.45 | companion paper |
| θ | 2.0 | companion paper |
| λ | 0.30 (range 0–0.50) | access rules; swept, not estimated |
| η | 2.5 (distance-mode specification; 1–4 in robustness) | free parameter, swept |
| κ | 0.0391 (conservative anchor); 0.0130, 0.00071, 0.00035 | platform and panel anchors, manuscript §2.6 |
| Discount rate | 5% | §3.8 |
| κ\* break-even | 0.0983 | computed |
| Seeds | `RANDOM_SEED = 42`, populations 42…81 | fixed; every script uses the same sequence |

Populations are Monte Carlo draws of firm-level data quality and adoption cost; the same 32 or 40 seeds are used across configurations so that comparisons are paired.

## 7. Notes for referees

- The trough is computed per population and then averaged, not by averaging the curves first; both estimators are reported and their difference (c = 0.35 vs 0.38) is deliberate.
- The ordering results use the pairwise relief matrix `γ_kj = γ(1 − max(c₁m^A_kj, c₂m^B_kj))`; advancing both masks together reproduces the simultaneous path exactly, which is the built-in test that the result is ordering rather than parameterisation.
- Federation scales cross-region distances by φ = 1.5; Appendix C.2 reports the φ sweep (1.0–2.0) showing that this is a worst case, not a representative one.
- Welfare is a per-firm mean; the aggregation-weight sweep (k = 1…20, plus equal weight per type) is in `A13_weighted_ordering.py`.

## 8. Environment

Tested on Python 3.13 and 3.14 with numpy 2.4, pandas 2.3, matplotlib 3.10 and python-docx 1.2 (Windows). No random seed outside the scripts is used, so results are platform-independent up to floating-point associativity; the two-kernel check is exact to 1e-9 by construction.

## 9. Data availability statement

Suggested wording for the manuscript:

> The model code, all result tables and complete reproduction instructions are available at [repository DOI]. `run_A.py --verify-only` reproduces the 24 statistics quoted in the text.
