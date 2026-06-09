# GaussianMPSBackend

Detached Julia backend for the core Gaussian-frame MPS work in
`gaussian_MPS_ansatz`. The first standalone surface has two supported pillars:
spinless Twirl/disentangle primitives and adiabatic ground-state preparation
validation on a single-site, three-orbital `t2g + SOC` impurity with Kanamori
interactions.

This package is intentionally separate from the larger
`gaussian_MPS_ansatz` research code. It does not vendor the old monolithic
`HybridGaussianMPS.jl` implementation. Only focused MPS/Twirl/disentangle
helpers and the small ED adiabatic-prep backend live here, so this folder can
become a new repository without generated data, plotting scripts, or broad
study runners.

## API

```julia
using GaussianMPSBackend

model = default_t2g_mott_config(
    n_electrons=2,
    U=0.5,
    J=0.0,
    lambda_soc=0.2,
    crystal_fields=(0.0, 0.4, 0.9),
)

prep = AdiabaticPrepConfig(total_time=20.0, steps=120, gap_grid=9)
result = prepare_ground_state(model, prep)
report = validate_against_reference(result)
paths = export_prep_result(result, "artifact_dir")
```

Core exported entrypoints:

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
- `local_observables(model, state, sector)`
- `export_prep_result(result, path)` / `load_prep_result(path)`

## Validation Rule

Large-scale prep outputs should not be trusted from a gap scan alone. The
current standard is:

1. ED or DMRG calibration where possible.
2. Gap scan along the adiabatic path.
3. Energy error and variance.
4. Conserved-sector checks and local observables.

For now this package implements the ED/gap/observable portion. DMRG and
larger MPS preparation should be added behind the same public API later.

## Tests

From this repository:

```julia
julia --project=backends/GaussianMPSBackend -e 'import Pkg; Pkg.test()'
```

The smoke tests cover sector counting, Hermiticity, known atomic-limit energy,
a gapped preparation case, a gapless/open-shell warning case, artifact
export/reload, spinless matchgate inverse checks, disentangling, Twirl/frame
invariance, and exact Gaussian reconstruction.
