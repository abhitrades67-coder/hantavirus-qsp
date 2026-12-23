# Hantavirus QSP Model - Ribavirin & Favipiravir

A mechanistic **Quantitative Systems Pharmacology (QSP)** model of Hantavirus infection,
innate immune response, endothelial dysfunction, organ-specific injury, and antiviral
treatment with **Ribavirin** and **Favipiravir**.

## Model Architecture

```
VIRAL DYNAMICS
  dT/dt = k_T_reg * (T + eps) * (1 - T/T_0) - beta * V * T
  dI/dt = beta * V * T - delta_nat * I - delta_NK * NK * I * (RBV boost)
                       - CD8_clearance(CD8_E, I)
  dV/dt = p * I * IFN_antiviral * (1 - E_RBV) * (1 - E_FAV)
                * (1 - psi * E_RBV * E_FAV)
          - c * V - k_neut_IgM * IgM * V - k_neut_IgG * IgG * V

INNATE IMMUNE (5 states)          ADAPTIVE IMMUNE (5 states)
  NSs   -> IFN antagonist           CD8_N -> primed pool
  F_I   -> type I IFN (antiviral)   CD8_E -> effector pool (kills I)
  NK    -> NK cells                 CD4   -> helper T cells
  F_II  -> type II IFN              IgM   -> early antibody
  C_pro -> pro-inflammatory         IgG   -> neutralising antibody
  C_anti-> IL-10-like resolution

ENDOTHELIUM & PLATELETS           ORGAN INJURY
  dP/dt   = k_PV * (V/V_ref)        dK/dt = k_KP * P * (1 - E_RBV_endo)
          + k_PC * (C_pro/C_ref)          + k_KC * (C_pro/C_ref)
          + k_P_CD8 * CD8_E               + k_KH * thrombocytopenia
          - d_P * P                       - d_K_recovered * K
  dPLT/dt = k_PLT_prod                dL/dt = k_LP * P * (1 - E_RBV_endo)
          - k_PLT_loss * PLT              + k_LC * (C_pro/C_ref)
          - k_PLT_cons * P * PLT          + k_Lfluid * fluid_leak
                                          - d_L_recovered * L

PK/PD
  Ribavirin   1-compartment IV, sigmoidal Emax on viral production,
              plus immunomodulatory and endothelial-protective terms
  Favipiravir gut -> plasma -> intracellular RTP, sigmoidal Emax on RTP
```

The full equation set, with every term and all parameter definitions, is in the
supplementary material. The block above is a summary, not a substitute.

### State Variables (23 compartments)

| Symbol | Description | Units |
|--------|-------------|-------|
| T | Susceptible target cells | cells |
| I | Infected cells | cells |
| V | Viral RNA (proxy for viremia) | copies/mL |
| NSs | Hantavirus NSs protein (IFN antagonist) | AU |
| F_I | Type I IFN (IFN-α/β, antiviral) | AU |
| NK | NK cell activation | AU |
| F_II | Type II IFN (IFN-γ, pro-inflammatory) | AU |
| C_pro | Pro-inflammatory cytokine burden | AU |
| C_anti | Anti-inflammatory cytokine burden (IL-10-like) | AU |
| P | Vascular permeability index | AU (~291 at the placebo peak) |
| PLT | Platelet count | /μL |
| K | Renal injury index | AU (~53 at the placebo peak) |
| L | Lung injury index | AU (~183 at the placebo peak) |
| CD8_N | CD8+ naive/primed T cells | AU |
| CD8_E | CD8+ effector T cells | AU |
| CD4 | CD4+ helper T cells | AU |
| IgM | IgM antibodies | AU |
| IgG | Neutralizing IgG antibodies | AU |
| C_RBV | Ribavirin exposure (model-internal scale, NOT plasma - see below) | μg/mL |
| C_FAV_gut | Favipiravir gut compartment | mg |
| C_FAV | Favipiravir plasma concentration | μg/mL |
| C_FAVI_RTP | Favipiravir active metabolite (RTP) | μg/mL |
| Hgb_drop | Hemoglobin drop (ribavirin toxicity) | g/dL |

### Immune Module (v2 - expanded)

The immune module was upgraded from a 2-variable to a 6-variable model:

- **NSs protein**: Hantavirus IFN antagonist that suppresses Type I IFN production
- **Type I IFN (F_I)**: Antiviral - feeds back to reduce viral production via E_max model
- **NK cells**: Activated by infected cells and IFN-I; kill infected cells; produce IFN-γ
- **Type II IFN (F_II)**: Pro-inflammatory - amplifies cytokine production
- **C_pro**: Pro-inflammatory cytokines with Hill-2 auto-amplification (cytokine storm) and IL-10 suppression
- **C_anti**: Anti-inflammatory cytokines (IL-10-like) - delayed resolution

Key features:
- Non-cytopathic infected cell clearance (δ_natural = 0.03/day, t½ ~23 days)
- NK-mediated immune clearance of infected cells
- Cytokine storm via positive feedback (Hill-2 auto-amplification)
- Anti-inflammatory counter-regulation via IL-10
- Unit-normalized production terms using reference values

> **These terms are present in the equations but several carry no numerical
> weight at the calibrated parameter values.** Read "What the delivered model
> actually does" below before interpreting any of them as a mechanism.

### Antiviral PD

- **Ribavirin**: Emax model with Emax = 0.70, EC50 = 8 μg/mL, γ = 1.5
- **Favipiravir**: Emax model on RTP metabolite, EC50 = 0.5 μg/mL, γ = 1.2
- **Combination**: Bliss independence + synergy term (ψ = 0.1)

### Clinical Endpoints

- **Dialysis probability**: sigmoidal function of renal injury K
- **ECMO probability**: sigmoidal function of lung injury L
- **Mortality probability**: syndrome-weighted composite of peak renal, lung and
  cytokine risk blended 70/30 with the corresponding area-under-curve terms.
  It does **not** reuse the dialysis or ECMO risks: those have used separate,
  decoupled half-saturation constants since the 2026-06-03 recalibration.

## What the delivered model actually does

The equations span eight modules, but at the calibrated parameter values only a
few of them carry the output. Integrating each term over the representative
HFRS placebo trajectory (every row below is pinned by
`tests/testthat/test-manuscript-claims.R`, which is the quickest way to
reproduce them):

| Quantity | Breakdown |
|---|---|
| Mortality probability | renal injury **85.3%**, pulmonary **14.7%**, pro-inflammatory cytokines **0.090%** |
| Infected-cell clearance | CD8+ killing **67.1%**, natural turnover **32.9%**, NK **0.0019%** |
| Viral clearance | non-specific *c* **99.86%**, IgG **0.087%**, IgM **0.055%** |
| Type I IFN | suppresses viral production by at most **0.0008%** |
| Cytokine auto-amplification | runs at **0.00035%** of its capacity |
| Ribavirin immunomodulatory term | changes day-1 mortality by **0.007 percentage points** (2.418% → 2.425%) |
| Ribavirin endothelial term | changes day-1 mortality by **3.56 percentage points** (2.418% → 5.975%) |

So: **this is a virus → permeability → renal injury model.** The cytokine,
interferon, NK and antibody modules are implemented and integrate correctly,
but they do not move the endpoints at these parameter values, and ribavirin's
predicted organ protection rests entirely on the single endothelial-protective
term. Do not cite this model as evidence about cytokine-driven pathology,
interferon antagonism, antibody-mediated protection or immunomodulation.
Peak viraemia is target-cell-limited (`p·I_peak/c`), not IFN-limited.

Two further caveats that matter when reading the code:

- **Ribavirin concentrations are a model-internal exposure scale, not plasma
  concentrations.** The dose conversion uses `Vd_RBV` = 45 L, giving a peak near
  382 µg/mL, while the apparent volume of distribution for ribavirin is
  800–5000 L (3–22 µg/mL). `EC50_RBV` was calibrated on the same internal scale,
  so efficacy endpoints are unaffected, but the concentration axis of the PK
  figure is not comparable with measured plasma levels.
- **`P`, `K` and `L` are unbounded indices, not 0–1 fractions.** In the
  representative placebo patient they peak at 291, 53 and 183.

### Parameter identifiability

`p → p/f`, `beta → beta*f`, `V_ref → V_ref/f` leaves every calibration target
invariant (placebo mortality 9.584% → 9.640%, K_peak 53.04 → 53.65, platelet
nadir 40,236 → 39,712 over `f` = 1 → 100) while peak viral load moves
3.42e7 → 3.44e5 and the day-1 combination risk reduction moves 90.0% → 36.9%.
Reproduce with `Rscript R/identifiability_and_humoral.R`
(`outputs/identifiability_ridge.csv`).
The calibration does not identify `f`. Treat the *ordering* and *shape* of the
treatment-window results as robust and the *magnitude* as unidentified.

## Project Structure

```
Hantavirus_QSP/
├── model/
│   ├── hantavirus_qsp.R     # Full 23-compartment ODE model
│   └── parameters.R          # All parameters with sources & confidence
├── R/
│   ├── pk_models.R           # Ribavirin & Favipiravir PK/dosing
│   ├── pd_models.R           # PD, combination, clinical-endpoint functions
│   ├── virtual_population.R  # Virtual patient generation (N=1000)
│   ├── simulate_trial.R      # Virtual trial simulation engine
│   ├── analysis.R            # Plotting & summary functions
│   ├── run_pipeline.R        # Core pipeline: trial + main figures/tables
│   ├── sensitivity_analysis.R / uncertainty_quantification.R / gsa_prcc.R
│   ├── ablation_analysis.R / preexposure_analysis.R / optimal_duration.R / vpc_analysis.R
│   ├── duration_start_interaction.R  # start day x course duration (42-day horizon)
│   ├── identifiability_profile.R     # what the calibration datum identifies (Fig. 2, table 2)
│   ├── identifiability_and_humoral.R # humoral scan (table S7) + invariance ridge (table S8)
│   ├── plot_*.R              # Organ/adaptive heatmaps & decluttered trajectories
│   ├── regen_all_aux.R / regen_cached_figs.R   # Re-run auxiliaries / cached figures
│   └── make_s7.R             # Supplementary Fig. S6 (external-corroboration overlay)
├── tests/testthat/           # Parameter/model invariants, calibrated-endpoint
│                             # regressions, and the manuscript-claim guards
├── outputs/                  # Generated figures and tables
├── DESCRIPTION
└── README.md
```

## Installation

### Required R packages

```r
install.packages(c("deSolve", "ggplot2", "dplyr", "tidyr", "gridExtra",
                   "scales", "foreach", "doParallel"))
```

### R version

Requires R >= 4.2.0. Tested on R 4.3+.

## Usage

### Run the full pipeline

```bash
cd /path/to/Hantavirus_QSP
Rscript R/run_pipeline.R
```

Or from within R:

```r
setwd("path/to/Hantavirus_QSP")   # set to your local checkout
source("R/run_pipeline.R")
main()
```

`run_pipeline.R` runs the core virtual trial and produces the main figures and
tables. The additional analyses (local sensitivity, uncertainty quantification,
mechanism ablation, post-exposure prophylaxis, optimal-duration and VPC) live in
separate scripts. Global sensitivity and the two scan analyses are separate
again, because neither is driven by `regen_all_aux.R`. Regenerate everything
downstream of the pipeline with, in order:

```bash
Rscript R/gsa_prcc.R                        # global sensitivity (LHS + PRCC): table S4, Fig. S5
Rscript R/identifiability_profile.R         # what the datum identifies: Figure 2, table 2
Rscript R/duration_start_interaction.R      # start day x duration: Figure 6, table S6
Rscript R/identifiability_and_humoral.R     # table S7 (humoral scan) + table S8 (invariance ridge)
Rscript R/burnin_sensitivity.R              # incubation-period scan: Figure 5, table S9
Rscript R/regen_all_aux.R                   # re-runs the nine auxiliary analyses
Rscript R/make_s7.R                         # Fig. S6 (external corroboration)
Rscript R/regen_cached_figs.R               # only if you want the cached-data figures alone
```

`gsa_prcc.R` runs 4000 simulations and takes roughly 25 minutes on 23 cores;
the others are minutes. `regen_all_aux.R` deletes the per-patient caches before
it runs, so it re-simulates rather than re-emitting them; `regen_cached_figs.R`
is the same cache-clearing step for the figure scripts alone and is redundant
after `regen_all_aux.R`. `duration_start_interaction.R` caches to
`outputs/duration_start_data.csv` and reloads it if present - delete that file
to force re-simulation.

> Note: `R/sensitivity_analysis.R` and `R/uncertainty_quantification.R` must be
> run as standalone `Rscript` invocations (they fail if sourced inside another
> script's environment). `regen_all_aux.R` already invokes them as subprocesses.

### Regenerate the submission figures

All six main-text figures and all six supplementary figures are
produced entirely by code. The canonical assembly step is `_src/build.py`,
which converts the Markdown sources to .docx and copies every figure into the
submission folder under its submission name:

```bash
Rscript R/run_pipeline.R                    # Figure 1 (viral kinetics) + Figure 3 (viral exposure)
Rscript R/identifiability_profile.R         # Figure 2 (what the calibration datum identifies)
Rscript R/plot_organ_heatmap.R              # Figure 4 (organ injury heatmap)
Rscript R/burnin_sensitivity.R              # Figure 5 (incubation-period scan)
Rscript R/duration_start_interaction.R      # Figure 6 (start day x course duration)
Rscript R/plot_adaptive_heatmap.R           # Figure S2 (adaptive immunity heatmap)
python "manuscript/Biomedicine & Pharmacotherapy/_src/build_tables.py"  # render the tables from outputs/
python "manuscript/Biomedicine & Pharmacotherapy/_src/build.py"         # .docx + Figures/Figure_1..6, S1..S6
```

`R/assemble_figures.R` copies the six main figures alone into
`manuscript/Biomedicine & Pharmacotherapy/Figures/`, for refreshing them without Python; it
does not handle the supplementary figures. Keep its `fig_map` in step with
`FIGURES` in `_src/build.py`.

Figures carry no in-figure title (the caption is supplied in the manuscript).
Figures 1 and 3 are seeded (`virtual_population` seed 42, `simulate_trial` seed 123),
and the heatmap scripts read git-tracked per-patient caches
(`outputs/{organ,adaptive}_peak_data.csv`), so re-running reproduces the
submitted figures exactly. Delete those caches (or run `R/regen_cached_figs.R`)
to re-simulate the heatmap inputs from scratch.

### Individual components

```r
# Load parameters
source("model/parameters.R")
pars <- get_parameters()

# Generate virtual population
source("R/virtual_population.R")
pop <- generate_virtual_population(N = 1000)

# Run single simulation
source("model/hantavirus_qsp.R")
source("R/simulate_trial.R")
sim <- simulate_patient(pars, arm = "ribavirin", t_start = 3, t_end = 21)

# Plot results
source("R/analysis.R")
plot_viral_kinetics(sim, outfile = "outputs/viral_kinetics.png")
```

## Virtual Trial Design

### Treatment Arms

1. **Placebo** - Supportive care only
2. **Ribavirin** - IV HFRS regimen (Huggins et al.):
   - Loading: 33 mg/kg IV
   - Days 1–4: 16 mg/kg q6h
   - Days 5–10: 8 mg/kg q8h
3. **Favipiravir** - Oral standard regimen:
   - Day 1: 1600 mg BID
   - Days 2–15: 600 mg BID
4. **Combination** - Both drugs at above doses

### Simulation Scenarios

- **Early treatment**: Days 1–3 from symptom onset
- **Mid treatment**: Days 4–5
- **Late treatment**: Days 6–7

### Virtual Population (N = 1000)

| Covariate | Distribution | Range |
|-----------|-------------|-------|
| Age | Normal(45, 15) | [18, 80] |
| Body weight | Normal(75, 12) kg | [40, 120] |
| eGFR | Normal(90, 25) mL/min | [15, 150] |
| Time to treatment | Uniform(1, 7) days | - |
| Initial viral load | LogNormal(log(100), 1) | [10, 10000] |
| Immune strength | LogNormal(0, 0.3) | [0.1, 5] |
| Endothelial sensitivity | LogNormal(0, 0.3) | [0.1, 5] |
| Baseline platelets | Normal(250k, 50k) | [100k, 400k] |
| Syndrome | 60% HFRS / 40% HCPS | - |

## Output Files

| File | Description |
|------|-------------|
| `outputs/viral_kinetics.png` | Viral load trajectories by arm |
| `outputs/biomarker_trajectories.png` | Platelets, cytokines, permeability |
| `outputs/organ_injury.png` | Renal (K) and Lung (L) injury |
| `outputs/pk_profiles.png` | Drug concentration profiles |
| `outputs/treatment_window.png` | Benefit by treatment start day |
| `outputs/clinical_endpoints.csv` | Summary endpoints by arm |
| `outputs/virtual_population.csv` | Virtual patient characteristics |
| `outputs/simulation_summary.txt` | Text summary of findings |
| `outputs/parameter_table.csv` | All parameters with sources |

## Parameter Sources

See `outputs/parameter_table.csv` for the complete parameter table with:
- Parameter name and value
- Units
- Description
- Literature source
- Confidence rating (high / medium / low)

Key references:
- Huggins et al. - Ribavirin in HFRS (J. Infect. Dis., 1991)
- Furuta et al. - Favipiravir (T-705), broad-spectrum viral RdRp inhibitor (Proc. Jpn. Acad. Ser. B, 2017)
- Safronetz et al. - Favipiravir against hantaviruses (Antimicrob. Agents Chemother., 2013)
- Williams et al. - Zoonotic spillover & rodent-borne RNA viruses (Viruses, 2021)
- KDIGO - AKI staging criteria

## Model Limitations

1. **Parameter uncertainty**: Many parameters (especially organ injury rates and immune
   module rates) are assumed due to limited quantitative clinical data in Hantavirus.
2. **Composite cytokines**: C_pro is a composite variable, not individual cytokines
   (IL-6, TNF-α, etc.).
3. **Reduced immune representation**: Adaptive immunity (CD4⁺/CD8⁺ T cells, IgM, IgG) is
   included but simplified - CD8⁺ cytotoxicity uses a two-pool maturation chain rather than
   full clonal/repertoire dynamics, antibodies are lumped into IgM and IgG, and NK cells
   are a single activation variable.
4. **Single-strain model**: Does not distinguish between Hantaan, Dobrava,
   Puumala, Sin Nombre, Andes, etc.
5. **Deterministic ODEs**: Stochastic effects at low viral loads are not captured.
6. **Peak viral load magnitude**: Simulated peak viremia (~10⁷ copies/mL) runs higher than
   typical clinical reports (~10⁴–10⁶), reflecting NSs-mediated near-complete Type I IFN
   suppression. Clinical endpoints derive from downstream injury and cytokine states rather
   than absolute viral titre, so the absolute value of V should not be over-interpreted.

## Version History

- **v2.1** (2026-06): Adaptive immunity, calibration, and public release (software v1.0.0):
  - Added CD4⁺/CD8⁺ T cells (two-pool maturation chain) and IgM/IgG humoral response,
    bringing the model to its current 23 compartments
  - 60-day viral clearance with logistic target-cell regeneration
  - Platelet-baseline recalibration; dialysis/ECMO thresholds decoupled from mortality
  - Calibrated to Huggins JID 1991 (~9.6% placebo mortality); archived at Zenodo
    (DOI 10.5281/zenodo.20558774)
- **v2.0** (2026-05-11): Expanded 6-variable innate immune module:
  - Added NSs protein (IFN antagonist), Type I/II IFN split, NK cells
  - Cytokine auto-amplification (Hill-2) and IL-10 anti-inflammatory resolution
  - IFN feedback on viral production; non-cytopathic infected cell clearance
  - Unit-normalized production terms; sigmoidal cytokine mortality
- **v1.0** (2026-05-08): Initial model (14 compartments):
  - Viral dynamics, 2-variable innate immune (IFN + composite cytokine),
    endothelial permeability, organ injury, Ribavirin/Favipiravir PK/PD

## License

MIT License
