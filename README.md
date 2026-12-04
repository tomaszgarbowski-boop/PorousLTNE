# PorousLTNE 0.2.1-rc1

A MATLAB package for one-dimensional heat, moisture and oxygen transport in wet
porous beds with separate gas and matrix temperatures. MIT License.
Authors: Tomasz Garbowski and Dawid Karasiewicz.

## Verified execution

The complete author-run MATLAB campaign finished on 4 December 2026 in MATLAB
24.1.0.3050227 (R2024a) Update 8, PCWIN64, Microsoft Windows 11 Home,
Intel Core Ultra 9 185H, 32 GB installed RAM. All 18 regression groups passed.
The exact limiting benchmarks, coupled five-field reference, Jacobian comparison
and LTE-limit study completed; their results were inspected. The production
MATLAB source is unchanged from the tested 0.2.1-rc1 candidate. Documentation
and evidence packaging were updated after execution. This local package does
not itself establish that a public GitHub release has been created.

Diffusion order is approximately 2; the finest-pair advection order is 0.92946.
The coupled gas-temperature discrepancy at RelTol=1e-9 is 8.8256e-8 K.
At 80 cells, median wall times for heating, phase cycle and low-flow reaction
are 0.22996, 0.42891 and 0.25808 s (three repetitions). Threading and background
load were not recorded. These are platform-specific observations.
Ten Code Analyzer advisories were retained, concerning style, performance and
date/time functions. The completed execution log contains no runtime error.

## Requirements and quick start

Base MATLAB R2020b or later is the intended target; only R2024a Update 8 is
verified here. No additional toolbox or compilation is required.
Set MATLAB Current Folder to the directory containing startup_porousltne.m:

```matlab
startup_porousltne
[p,s,o] = demo_case('phase_cycle',40);
out = plt.simulate(p,s,o);
plt.plotResult(out);
plt.export(out,'results/my_case');
```

To reproduce the entire campaign, record the actual hardware of your own run:

```matlab
hardware = struct('os','YOUR OS','cpu','YOUR CPU','ramGB',32);
report = run_review_revision(hardware);
```

Keep the supplied evidence separately before rerunning, because the campaign
writes results/ and figures/. Never loosen acceptance limits just to pass.
Read docs/verification.md, docs/MATLAB_VERIFIED_2026-12-04.md and
INSTRUKCJA_MATLAB_PL.md. Complete reports, trajectories and editable MATLAB FIG
files are supplied in the separate MATLAB_evidence release asset. To reuse them
with the package, copy its results/ and figures/ folders into this directory.

## Scope

Fixed total porosity, prescribed nonnegative quasi-steady carrier flow,
0–60 Celsius built-in property range and unit default water activity. Reaction
products, substrate depletion, deformation, pressure-controlled flow and full
drying are outside the model. Strong oxygen depletion is a demonstration of the
reduced equations, not quantitative validation of a multicomponent reacting gas.
Initial/stage transients reach carrier-accumulation indicators of 0.111 and 0.149;
reactive uptake/composition indicators are also non-negligible. Small numerical
energy and water residuals do not validate these physical approximations.

The guards detect invalid nonlinear trial states and abort. They do not prove
positivity preservation or cap evaporation at liquid exhaustion.

## Extension, authorship and support

See docs/model.md, docs/extension_guide.md and examples/example_user_material.m.
Callbacks must be deterministic and cell-local. MAT exports serialize callback
identities as text; restore handles explicitly before rerunning.

Tomasz Garbowski: conceptualization, methodology, software architecture,
writing—original draft. Dawid Karasiewicz: software implementation, testing,
validation. Corresponding author: tomasz.garbowski@up.poznan.pl.
Repository maintenance has been confirmed by the corresponding author.

Repository: https://github.com/tomaszgarbowski-boop/PorousLTNE
Submitted release: https://github.com/tomaszgarbowski-boop/PorousLTNE/releases/tag/v0.2.0
Publish the tested candidate under a NEW tag v0.2.1-rc1; keep v0.2.0 unchanged.
See docs/release.md. No unpublished tag, commit or DOI is asserted as existing.
