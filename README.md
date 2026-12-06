# Reading the Sun, Feeding the Island

Research reproducibility materials accompanying Pavel Golubev's unpublished article, *Reading the Sun, Feeding the Island: Astronomical observation, seasonal husbandry and the organisation of communal ritual in prehistoric Malta*.

## Scope

This desk-based study compares plausible mechanisms linking seasonal husbandry, animal selection, ceremonial deposition, astronomical references and recurrent gathering demand. The repository contains provisional published-data transcriptions, deterministic numerical experiments, generated outputs and analytical figures. It does **not** contain archaeological season-of-death measurements, a fitted reconstruction of prehistoric herds, or evidence establishing an equinox festival. No manuscript, restricted source scans, or third-party contextual photographs are distributed here.

## Run

Python 3.11+ (validated in the environment recorded below). From the repository root:

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python seasonal_profiles.py
python experiments.py
python verify_results.py
```

The scripts overwrite the generated CSVs and analytical PNGs in this directory. Fixed pseudorandom seeds are specified in the code. Minor floating-point or rendering differences may occur on other platforms. `verify_results.py` checks the reported headline results and structural invariants.

## Contents

| File | Role |
| --- | --- |
| `age_profile.csv` | Provisional transcription of 27 Taċ-Ċawla caprine ageing observations, with published table locator |
| `site_inventory.csv` | Provisional six-site faunal inventory; source discrepancies and phase limitations retained |
| `seasonal_profiles.py` | M0/M1 Monte Carlo comparison, birth and adult-age sensitivity, age-weight uncertainty, seasonal distribution figure |
| `experiments.py` | Solar sightline geometry, M2 age-stratified scheduling and Bayesian synthetic recovery, M3 annual provisioning and associated figures |
| `seasonal_profiles.csv` | 18 birth/profile scenarios, 500,000 draws each |
| `adult_sensitivity.csv`, `age_weight_sensitivity.csv` | Adult-range and conditional Dirichlet age-weight sensitivity |
| `astronomy.csv`, `scheduling.csv` | Geometric declinations and conditional scheduling predictions |
| `synthetic_recovery.csv` | Synthetic Bayes-factor recovery results; 200 replicates per generating setting |
| `provisioning.csv` | 243 annual provisioning scenarios |
| `*.png` | Generated analytical figures corresponding to manuscript figures 3–6 |
| `SOURCES.md` | Evidence provenance and limits |
| `verify_results.py` | Verification of structural invariants and reported numerical results |

## Interpretation

- M0: published settlement age frequencies; M1: hypothetical young-selective consumption, not a measured ceremonial profile.
- M2: conditional daily distributions reweighted within age strata; this preserves age composition and does not model a mechanistic herd culling hazard. Independent death timing is needed to identify scheduling.
- M3: annual accounting under illustrative meat portions, yields, gathering sizes and available surplus; no inference of actual attendance or temple ownership.
- The solar calculations use three rounded published sightlines and explicitly assumed sensitivity bounds, not ray tracing or a multi-temple reanalysis.

The age and inventory transcriptions remain provisional pending visual collation of the original FRAGSUS appendix. The annual birth phases, timing error, economic parameters and measurement sensitivities are scenarios, not measurements of ancient Malta.

## Rights and citation

Cite Pavel Golubev, *Reading the Sun, Feeding the Island*, unpublished research article, and the original archaeological publications for source observations. The author has not designated an open-source licence for this repository. No permission to redistribute third-party images or full publications is implied.

## Validated environment

Python 3.13.5; package versions pinned in `requirements.txt`. Both simulation scripts executed successfully, all nine CSV tables match the manuscript research package within floating-point tolerance, and the verification script passed. Figure 3 is regenerated from the scenario draws; its styling may differ from the manuscript rendering.
