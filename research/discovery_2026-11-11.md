# A testable research lead: plasma-hidden intestinal exposure

**Model-conditional finding; biological and methodological novelty not established.**

The reproducible script `scripts/research_discovery.py` screens 64 pre-specified
combinations of region, target level, permeability and lymph flow. The selection
rule maximises absolute tissue AUC change while requiring absolute plasma AUC
change and peak-normalised plasma curve RMSE each to remain at or below 5%.
Those limits are screening choices, not clinically established equivalence margins.

The selected small-intestine scenario has permeability ×4, lymph ×0.25 and no
target sites. Over 28 days after a single hypothetical 40 mg SC administration:

| Output | Change versus the matching reference |
|---|---:|
| Free interstitial tissue AUC | +228.06% (3.28-fold) |
| Venous plasma AUC | −3.89% |
| Plasma curve RMSE / reference peak | 3.68% |
| Maximum numerical mass residual | 2.57 × 10⁻¹⁰ nmol |

Nine background combinations of absorption rate (0.005, 0.01, 0.02 h⁻¹) and
uptake (0.0005, 0.001, 0.002 h⁻¹) retain tissue changes of +221.1% to +231.9%
and plasma AUC changes of −3.93% to −3.79%. This is a small deterministic
robustness grid, not probabilistic uncertainty or evidence of plausible human ranges.
All 64 results, including weaker candidates, are retained; the maximum was selected
and must not be interpreted as an unbiased biological effect estimate.

The mechanistic implication within this fixture is that plasma agreement alone
cannot distinguish very different regional exposure scenarios. This mechanism is
already anticipated by prior tissue-distribution literature. A defensible next step
toward novelty is an **assay-aware, held-out test of transport versus target-binding
explanations**, using externally constrained physiology and separate free/complex
tissue assays. Protein-normalised biopsy extract and free interstitial concentration
must pass through an explicit observation operator before comparison.

The 2022 free/complex study, the 2024 adjacent-biopsy UC study, and the 2026 SC/IV
infliximab study supply concrete acquisition targets; see
[the source review](literature_update_2026-11-11.md). Their existence narrows the
prior-art claim. The current whole-body model is uncalibrated, the regional
perturbations are hypothetical, and no new independent human tissue validation
rows were obtained. Drug-specific IV infusion and SC infliximab remain unsupported.

Reproduce from the project directory:

```powershell
.\.venv\Scripts\python.exe scripts/research_discovery.py
```

Outputs are in `results/discovery/`: complete grid, nine background checks,
selected reference/candidate curves, scenario JSON and source hashes. The ADME
dashboard exposes the finding, its restrictions and downloadable grid.
