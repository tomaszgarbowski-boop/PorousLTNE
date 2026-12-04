# Verification campaign for 0.2.1-rc1

Execution completed in licensed MATLAB R2024a Update 8 on 4 December 2026.
All 18 regression groups passed. The full log and numerical summaries are
included; complete MAT/CSV evidence and figures are in the MATLAB_evidence asset.
See MATLAB_VERIFIED_2026-12-04.md for measured results and limitations.
The descriptions below define the test criteria; they are not physical-error
bounds. Code Analyzer advisories were inspected and retained in the report.

## Regression groups

The full suite contains the following 18 groups. The short suite omits group 13.
Criteria are test thresholds, not measured numerical values.

| No. | Group | Criterion |
|---|---|---|
| 1 | Saturation pressure | psat(0)=611.21 Pa; absolute difference <1e-10 Pa. |
| 2 | Quantile convention | q=0.05 for [1,…,10] equals 1.45; difference <1e-14. |
| 3 | Zero diffusion | Zero coefficient produces zero flux at every face. |
| 4 | Heterogeneous states | Three deterministic admissible five-field states give finite RHS values. |
| 5 | Energy and water identities | Independent central differences of total stored energy/water agree with summed RHS diagnostics; absolute difference <2e-7 in MJ/s and kg/s. |
| 6 | Uniform equilibrium | No reaction/phase source, equilibrium inlet/ambient; maximum field rate <1e-10 in native units. |
| 7 | Invalid inputs/trial states | Reject invalid grid, porosity, schedule and RH, and deliberately negative vapour, liquid or oxygen trial storage. |
| 8 | Local callbacks | Zero-uptake callback and prescribed hvol=7, Sp=0 return the contracted values. |
| 9 | Stage restart | One stage versus two identical stages: final temperature-field discrepancy <2e-3 K. This is a restart-consistency test, not a proof for arbitrary control jumps. |
| 10 | Unreached event | No spurious event time for an unreached threshold. |
| 11 | Initially reached event | Immediate stopping returns eventTime=0 and one output state. |
| 12 | Callback export | Exported callback identity is text; stored trajectories remain identical. |
| 13 | Four-grid tolerance check | N=10,20,40,60; default vs tighter integration: event difference <0.01 h, sampled matrix difference <0.02 K, and normalized energy/water residuals <0.02%. |
| 14 | Zero transport coefficients | Zero species diffusivity/conduction gives finite RHS and zero built-in mass transfer when Dv=0. |
| 15 | User constants | Finite numeric constants accepted; NaN rejected. |
| 16 | Material presets | All three demonstration presets pass parameter validation. |
| 17 | Oxygen identity | Summed oxygen storage rate equals boundary net input minus integrated uptake; absolute discrepancy <1e-12 kg m⁻² s⁻¹. |
| 18 | Coloured Jacobian | Every field column, including diagnostic rows, matches individual finite differences; maximum componentwise scaled difference <2e-6. |

## Exact limits

`run_benchmarks` runs the production core for closed matrix conduction, passive
upwind advection and local first-order oxygen decay. Expected spatial orders are
two for conduction and one in L1 for smooth upwind advection. Assertions require
conduction orders between 1.95 and 2.05, finest advection order between 0.8 and
1.2, and normalized reaction error below 1e-7 at relative tolerance 1e-9. These
are verification criteria; all three benchmark families passed in the documented run.

## Coupled reference

`run_coupled_reference` uses a closed homogeneous four-cell state with different
phase temperatures, active sensible exchange, signed phase transfer and reactive
heat. It compares production temperature equations with independently coded
enthalpy-state equations solved using ode113. Five field maxima and two reference
refinements are saved. Field scales are [1 K, 1 K, 0.01 kg/m3, 1 kg/kg, 0.1 kg/m3].
The declared scaled-reference refinement limit is 1e-7; the production limit at
relative tolerance 1e-9 is 1e-4. Additionally inspect that reference refinement
is smaller than the production discrepancy. All five fields must evolve.
This complements rather than replaces spatial transport verification.

## Local thermal equilibrium

`run_lte_limit` uses the nonreactive heating case on 40 cells, multiplies hvol by
1, 10, 100 and 1000 and compares with an independently constrained common-T rate
from the summed energy equations. Report both maximum phase gap and discrepancy
from that reference at 121 times. Inspect the convergence trend; the code saves
it for assessment rather than silently certifying monotonic convergence.

## Production diagnostics and timing

Energy and water residuals use the seven integrated production diagnostic states.
Absolute and normalized values are both retained. The oxygen residual is evaluated
by post-processing trapezoidal quadrature and contains quadrature error. Report
its sampling dependence if using it quantitatively. All carrier/uptake maxima are
sampled maxima at saved times, not continuous-time upper bounds.

Carrier accumulation and omitted-product indicators assess physical approximations,
not numerical balance error. Large values cannot be cured by tighter tolerances.
Stoichiometric scales are illustrative bookkeeping, not multicomponent predictions.

The mesh study compares 10, 20, 40 and 80 cells with a restricted 160-cell numerical
reference under tighter integration. Differences are mesh sensitivities, not errors
against an exact coupled PDE solution. The three sequential timing repetitions
include validation, integration and diagnostics and exclude export/plotting.
The actual MATLAB release, OS, CPU, RAM and date are recorded. Threading and background load were not recorded. The release commit is recorded upon GitHub publication.

The supplied-Jacobian comparison samples 241 common times with maximum step 30 s
and tests every field against MATLAB's internal differentiation (structural pattern
retained). The maximum componentwise difference, normalized by scales
[1,1,0.01,1,0.1], must be below 5e-3. Interpolation contributes to this comparison;
local solver tolerances are not global error bounds. Report measured discrepancies,
not just the assertion outcome.

## Scope of evidence

Exact limits test numerical operators; the enthalpy reference tests local nonlinear
coupling and chain-rule conversion; production balances test bookkeeping; the LTE
study tests a defining limit in one regime. None establishes application-specific
physical validity. Trial-state guards abort invalid evaluations; they do not
project, cap phase transfer or guarantee positivity. See docs/model.md.
