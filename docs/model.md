# Model and conventions

The bed has length L, cross-sectional area A, total porosity eps and dry-matrix
bulk density rho_bd. The gas-filled volume fraction is
`eg = eps - rho_bd*X/rho_l`. The cell state is
`[Tg, Ts, qv, X, qo]`, with `qv=eg*rv` and `qo=eg*rd*Y`.
Here Y is kg oxygen per kg dry carrier gas, not humid-air mass fraction.
Cell temperatures are Celsius; ideal-gas expressions use T+273.15 kelvin.

## Transport and boundaries

Dry-carrier flux is prescribed from inlet conditions: `gda=rd_in*u_in`.
Local superficial speed is `u=gda/rd`. The pressure drop is the bed integral
of `mu*u/K + rg*CF*u^2/sqrt(K)`; it does not determine the imposed flow.
The initial permeability K0 is corrected for local gas-filled porosity using
a normalized Kozeny–Carman relation. Hydrostatic pressure is excluded.

Each finite-volume balance uses `-(F_right-F_left)/dz`. Advection uses the
upstream value; nonnegative flow is required. Diffusion uses harmonic face
coefficients. Inlet gas temperature, vapor density and oxygen ratio are
Dirichlet data with a half-cell diffusive distance. Their outlet diffusive
flux is zero. Matrix conduction and liquid-water diffusion have zero
flux at both ends. Piecewise constant controls restart integration without
resetting states or cumulative quantities.

Water balances are `dqv/dt = -div(Fv)-Sp` and
`rho_bd*dX/dt = -div(Jw)+Sp`, with
`Fv = gda*(rv/rd)_upwind - eg*Dv*eg^nD*grad(rv)` and
`Jw=-rho_bd*Dw*grad(X)`. Oxygen transport uses
`Foxygen = gda*Y_upwind - eg*rd*Do*eg^nO*grad(Y)` with sink R.
The `oxygen=false` diagnostic mode fixes oxygen storage and evaluates
reaction using Yin; it is not a conservative oxygen model in that mode.

## Enthalpy convention

Dry gas, dry matrix and liquid water have zero sensible enthalpy at 0 Celsius;
water vapor additionally stores Lv0. Per bed volume:

`Eg = (eg*rd*cda + qv*cv)*Tg + qv*Lv0`

`Es = rho_bd*(cd + cl*X)*Ts`

Gas energy includes dry-air and vapor advective enthalpy, vapor diffusive
enthalpy, and conduction. Matrix energy includes conduction and the
enthalpy transported by liquid redistribution. Interphase sensible transfer
is `hvol*(Tg-Ts)`. Phase mass transfer carries `Sp*(Lv0+cv*Ts)` from gas to
matrix, with opposite signs in the two balances. Chain-rule terms from
changing vapor storage, gas porosity and liquid content are retained when
the enthalpy equations are converted to temperature rates. The phase-transfer
terms cancel exactly in the total balance. The latent contribution reported
separately is `max(Sp,0)*(Lv0+(cv-cl)*Ts)`.

Gas density follows the ideal-gas mixture at fixed total pressure.
Dry-carrier flow is quasi-steady: its accumulation, oxygen-driven changes
in carrier mass and the effects of CO2 evolution are omitted. Energy and
water conservation in this reduced formulation therefore do not establish
the validity of an unrestricted multicomponent reacting-gas model.

The default reaction combines temperature and moisture Gaussian factors with
`Y/(Ko+Y)` oxygen limitation. Reaction heat is `Ho*R`. Exchange coefficients
adapt packed-bed Nusselt/Sherwood forms with effective morphology
corrections. The implemented Reynolds number uses interstitial speed u/eg;
this must not be confused with the original correlations' velocity conventions. Water activity is one. The saturation pressure is the 1996 Buck
form reproduced by NCAR, DOI 10.26023/S2SX-K278. Default coefficients are
documented reference assumptions, not fitted material properties.

## Events and balance diagnostics

The activation criterion uses sorted cell-center Ts values with explicit
linear quantile interpolation: position `1+(N-1)*0.05`. The first rising
crossing of 23 Celsius is found by the ODE event routine. This is an interpolated
order statistic of equally weighted cell-centre temperatures, not a geometric
volume measurement or proof that 95% of the volume exceeds the threshold.
Alternative thresholds and quantiles are independent simulation options.

Seven extra states integrate external fluxes and sources using the same
time solver. The total energy residual is final minus initial stored enthalpy
minus net inlet/outlet, reaction and wall contributions. It is normalized by
the sum of the absolute integrated contributions (floor 1e-8 MJ).
The water residual is final minus initial water inventory minus net vapor
input; its normalization uses absolute net input (floor 1e-8 kg). Absolute
residuals are also returned, since percentage residuals are uninformative
near zero net exchange. These are global checks and do not replace spatial
or temporal convergence studies.

## Input contract

Reaction and exchange callbacks must be local and deterministic and return
finite N-by-1 vectors. Negative uptake or heat-transfer coefficients are
rejected. Negative airflow is rejected. The code monitors gas porosity,
water and species storage, density, and the 0–60 Celsius property range.
Crossing an invalid state stops the run with an error rather than presenting
an extrapolated trajectory as a result. Internal nonlinear trial states are
not regularized: extreme inputs may cause the stiff solver to fail before
the event is located. Such a failure requires revising the model or inputs.

## Sparse differentiation (version 0.2.1-rc1)

The production solver supplies `plt.jacobian` to `ode15s`. Five field colors
combined with three spatial colors separate the nearest-neighbour stencil.
One base and at most 15 perturbed RHS evaluations recover all field columns.
The seven diagnostic integrals are decomposed into cell-local contributions;
this recovers their global Jacobian rows without assigning one color per
cell. Diagnostic columns vanish because accumulated integrals do not feed
back into transport. The method is standard structural finite differencing,
not an analytical Jacobian or a new coloring algorithm. An independent
column-by-column finite-difference test checks the implementation.

`o.useJacobian=false` delegates differentiation to MATLAB while providing the
structural sparsity pattern. The default is true. Numerical zero derivatives
remain zero; the structural pattern is available separately from `plt.sparsity`.
Callbacks must remain strictly cell-local.

## Admissibility is detection, not positivity preservation

Every `stateProperties` call, including calls from nonlinear iterations and
numerical differentiation, checks real finite states, positive dry-gas density,
gas porosity between 0.02 and 0.99, and storages no smaller than -1e-12 in their
native units. The internal temperature guard permits -0.1 to 60.1 Celsius;
accepted stage endpoints must satisfy 0 to 60 Celsius. The guard aborts a run;
it does not clip, project, reject and retry an individual solver trial, or prove
nonnegativity. The default evaporation law has no liquid-availability limiter.
At Y=0 the built-in oxygen sink vanishes, but ode15s is not claimed to preserve
positivity during its internal iterations. A full drying model requires an
availability or activity closure and appropriate numerical treatment.

## Approximation diagnostics

`tests/review_diagnostics.m` computes the neglected dry-carrier storage derivative
Ddot and the sampled ratio integral(abs(Ddot),z)/gda. This is a conservative scale
for the spatial flux correction needed by a dry-carrier continuity equation,
not a prediction-error bound. The same routine returns oxygen uptake divided by
dry-carrier throughput, spatial oxygen histories, heat generation and stored
matrix enthalpy rates. At zero flow these relative indicators are undefined;
closed verification tests are assessed with their absolute balances instead.
For the demonstrations all prescribed flows are positive. Oxygen/product
bookkeeping scales use CH2O + O2 -> CO2 + H2O only as a stated illustrative
stoichiometry, not as an implemented multicomponent reaction model.
