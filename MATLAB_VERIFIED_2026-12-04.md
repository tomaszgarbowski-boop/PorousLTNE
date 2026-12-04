# MATLAB verification record — 4 December 2026

Version 0.2.1-rc1. MATLAB 24.1.0.3050227 (R2024a) Update 8, PCWIN64.
Windows 11 Home; Intel Core Ultra 9 185H; 32 GB installed RAM.
18 regression groups passed; exact limiting and coupled-reference criteria passed.
All four LTE multipliers completed, with both temperature discrepancies decreasing.
The unmodified execution log, full reports, trajectories and figures are retained.
Threading and background load were not recorded.

## Key numerical results
- Diffusion adjacent-grid orders: 2.000744, 2.000174, 1.999978, 1.999732.
- Finest-pair advection order: 0.929463; reaction error at RelTol=1e-9: 2.461e-9.
- Coupled five-field discrepancies at RelTol=1e-9:
  [8.82560e-8 K, 6.80341e-10 K, 1.85954e-11 kg/m3, 1.56986e-13 kg/kg, 3.18155e-11 kg/m3].
- Coupled reference scaled refinement: 1.71978e-9; production maximum: 8.82560e-8.
- Maximum scaled Jacobian/no-Jacobian trajectory difference: 8.21842e-6 (criterion 5e-3).
- At h multiplier 1000, maximum phase gap: 0.0183726 K; matrix difference to LTE: 0.0148163 K.
- 80-cell medians over three repetitions: heating 0.2299585 s, phase cycle
  0.4289113 s, low-flow reaction 0.2580778 s.
- Maximum absolute production energy residual: 0.204739 J;
  maximum normalized energy residual: 4.33454e-6 percent.
- Maximum absolute production water residual reported by MATLAB: 7.54952e-15 kg.

## Physical scope revealed by diagnostics
Peak sampled carrier-accumulation ratios are 0.110750 (heating), 0.148636
(phase cycle), 0.0221851 (low-flow reaction), and 0.00472871 (higher-flow reaction).
For the nonreactive cases, omitting the first 10 s after each inlet change reduces
sampled maxima to 7.78221e-5 and 2.49902e-4. Initial jumps are therefore not uniformly
quasi-steady. Small integrated balances do not remove this approximation.

Reactive peak uptake/dry-feed ratios are 0.214331 and 0.0580059; cumulative ratios
are 0.108513 and 0.0318857. Strong depletion and omitted composition/products
prevent a claim of quantitative multicomponent validation. Dirichlet inlet diffusion
adds oxygen: over 12 h the low-flow diffusive contribution is 0.130966 kg, in addition
to 0.397009 kg advective inlet oxygen and 0.0402324 kg initially stored oxygen.
The uptake/feed ratio is not an oxygen extraction fraction.

## Source integrity and cautions
All 48 entries in the original candidate SHA256SUMS matched the uploaded run package.
Every distributed .m file remains unchanged. Updated documentation and evidence
packaging have their own current manifest; the original manifest is retained as
SHA256SUMS_TESTED_INPUT.txt. Appendix A reproduces the same three .m files.

Ten static Code Analyzer advisories concern logical indexing, allocation,
indentation, scalar checks, an extra comma and older date/time functions. They
were not suppressed or described as a clean zero-warning static analysis.
No runtime error appears in the completed execution log. This is numerical
verification of the stated equations, not experimental validation.
