# GaussianMPSBackend Agent Notes

## Scope

This package is the clean split-out backend for the core Gaussian-frame MPS
workflow. It is intended to become its own repository. The first supported
surfaces are spinless Twirl/disentangle primitives and adiabatic ground-state
preparation validation on a single-site, three-orbital `t2g + SOC` impurity
with Kanamori interactions.

Do not re-vendor `HybridGaussianMPS.jl` here. Keep this backend modular and
small enough to become a separate repository.

## Current Validation Standard

Do not claim large-scale state-preparation success from a gap scan alone. The
trust stack is ED/DMRG calibration where possible, then gap scans, variance,
energy error, conserved-sector checks, and local observables.

Gapless tests should demonstrate warning/failure behavior. They are not
expected to certify successful adiabatic preparation.

## Current Public API

- `TwirledDensity`
- `gaussian_evolution_unitary`
- `twirl_density_density`
- `apply_twirled_evolution!`
- `SpinlessMatchgateParams`
- `SpinlessDisentanglingCostConfig`
- `disentangling_ladder!`
- `GaussianUnitary`
- `apply_accumulated_gaussian_exact!`
- `T2GSOCImpurityConfig`
- `AdiabaticPrepConfig`
- `prepare_ground_state(model, prep_config)`
- `gap_scan(model, prep_config)`
- `validate_against_reference(result, reference)`
- `export_prep_result(result, path)`

The 5-orbital Hund model is future scope. Preserve the model-oriented API so it
can be added without changing callers.

## Run Commands

From the parent repo:

```julia
julia --project=backends/GaussianMPSBackend -e 'import Pkg; Pkg.test()'
```

For a lightweight load check:

```julia
julia --project=backends/GaussianMPSBackend -e 'using GaussianMPSBackend; println(sector_dimension(6, 2))'
```

## Caveats

- The current prep runner is dense ED in a fixed charge sector.
- The `gaussian_basis` in `PrepResult` is currently an identity placeholder for
  the local ED backend; MPS/Gaussian-frame preparation should be added as a
  separate backend implementation later.
- Twirl/disentangle support is spinless-first. Spinful disentangling should
  remain an explicit future scope until a real implementation is added.
- SOC conventions are documented in `docs/model_scope.md`; preserve the
  explicit `soc_sign` field.
