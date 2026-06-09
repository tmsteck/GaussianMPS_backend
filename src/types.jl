Base.@kwdef struct T2GSOCImpurityConfig
    n_electrons::Int = 2
    U::Float64 = 2.0
    J::Float64 = 0.0
    lambda_soc::Float64 = 0.3
    crystal_fields::NTuple{3, Float64} = (0.0, 0.35, 0.8)
    soc_sign::Float64 = -1.0
    include_spinflip::Bool = true
    include_pair_hopping::Bool = true
end

Base.@kwdef struct AdiabaticPrepConfig
    total_time::Float64 = 20.0
    steps::Int = 200
    schedule::Symbol = :cosine
    initial_interaction_scale::Float64 = 0.0
    final_interaction_scale::Float64 = 1.0
    gap_grid::Int = 41
    fidelity_success_threshold::Float64 = 0.99
    gap_warning_threshold::Float64 = 1e-8
end

struct ReferenceState
    energy::Float64
    state::Vector{ComplexF64}
    sector::Vector{Int}
end

struct GapScanResult
    rows::Vector{NamedTuple}
    minimum_gap::Float64
    minimum_gap_scale::Float64
    sector_dim::Int
end

struct PrepResult
    model::T2GSOCImpurityConfig
    prep_config::AdiabaticPrepConfig
    final_state::Vector{ComplexF64}
    reference::ReferenceState
    sector::Vector{Int}
    gaussian_basis::Matrix{ComplexF64}
    timeseries::Vector{NamedTuple}
    gap_scan::GapScanResult
    summary::NamedTuple
end

struct ValidationReport
    summary::NamedTuple
    observables::NamedTuple
end

function default_t2g_mott_config(; n_electrons::Int=2,
                                 U::Float64=2.0,
                                 J::Float64=0.0,
                                 lambda_soc::Float64=0.3,
                                 crystal_fields::NTuple{3, Float64}=(0.0, 0.35, 0.8))
    return T2GSOCImpurityConfig(
        n_electrons=n_electrons,
        U=U,
        J=J,
        lambda_soc=lambda_soc,
        crystal_fields=crystal_fields,
    )
end

function schedule_value(s::Float64, schedule::Symbol)
    x = clamp(s, 0.0, 1.0)
    if schedule == :linear
        return x
    elseif schedule == :cosine
        return 0.5 * (1 - cos(pi * x))
    else
        error("Unknown adiabatic schedule: $schedule")
    end
end
