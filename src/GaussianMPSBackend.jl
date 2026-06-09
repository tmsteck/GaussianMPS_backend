__precompile__(false)

module GaussianMPSBackend

using ITensors
using LinearAlgebra
using Optim
using Random
using Serialization
using TOML

include("types.jl")
include("fermion_basis.jl")
include("t2g_soc_impurity.jl")
include("observables.jl")
include("adiabatic_prep.jl")
include("export.jl")
include("mps_utils.jl")
include("matchgates.jl")
include("twirl.jl")
include("gaussian_frame.jl")
include("disentangle.jl")

export AdiabaticPrepConfig,
       GaussianUnitary,
       GapScanResult,
       PrepResult,
       ReferenceState,
       SpinlessDisentanglingCostConfig,
       SpinlessMatchgateParams,
       T2GSOCImpurityConfig,
       TwirledDensity,
       ValidationReport,
       apply_accumulated_gaussian_exact!,
       apply_disentangling_dagger!,
       apply_matchgate!,
       apply_matchgate_dagger!,
       apply_twirled_evolution!,
       bond_entropy,
       build_hamiltonian,
       build_one_body_hamiltonian,
       column_givens_decomposition,
       create_sites,
       default_t2g_mott_config,
       dense_mps_fidelity,
       dense_state_fidelity,
       disentangling_ladder!,
       export_prep_result,
       gaussian_evolution_unitary,
       half_filling_state,
       gap_scan,
       load_prep_result,
       local_observables,
       mps_fidelity,
       mps_to_dense_vector,
       prepare_ground_state,
       reconstruct_gaussian_state,
       sector_dimension,
       sector_states,
       spinless_matchgate_matrix,
       total_entropy,
       twirl_density_density,
       twirled_coefficients,
       update_gaussian_unitary!,
       update_gaussian_unitary_from_matchgate!,
       validate_against_reference

end
