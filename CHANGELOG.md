# Changes in 0.2.1-rc1 (revision candidate)

- Add a MATLAB-only revision campaign and MATLAB figure generation.
- Add an independent conserved-enthalpy coupled reference and an LTE limit test.
- Add carrier-accumulation, oxygen-uptake and stoichiometric-scale diagnostics.
- Replace legacy external fixtures with MATLAB conservation and tolerance checks.
- Add guards before constitutive evaluation for invalid nonlinear trial states.
- Remove tiny artificial entries at mathematically zero Jacobian derivatives.
- Keep physical fluxes, phase-change energy convention and default kinetics.
- Document the absence of positivity preservation and full-drying support.
- Separate mesh sensitivity, exact-limit verification and physical validation.

Execution completed in MATLAB R2024a Update 8 on 2026-12-04: 18 groups passed.
The exact, coupled, Jacobian and LTE checks completed and were inspected.
Documentation and packaging were updated after the run; all distributed .m
files remain byte-identical to the tested candidate. The user-local hardware
wrapper run.m is not distributed because it is not part of the package and
would shadow MATLAB's built-in run function.
