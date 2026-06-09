struct SpinlessMatchgateParams
    θ::NTuple{4, Float64}
    site1::Int
    site2::Int
end

SpinlessMatchgateParams(θ::AbstractVector{<:Real}, site1::Int, site2::Int) =
    SpinlessMatchgateParams((Float64(θ[1]), Float64(θ[2]), Float64(θ[3]), Float64(θ[4])), site1, site2)

function spinless_matchgate_unitary(θ::NTuple{4, Float64})
    α, β, ϑ, ϕ = θ
    eα = cis(α)
    eβ = cis(β)
    emβ = cis(-β)
    eϕ = cis(ϕ)
    emϕ = cis(-ϕ)
    c = cos(ϑ)
    s = sin(ϑ)
    return ComplexF64[
        eα * eβ * c    eα * eϕ * s
       -eα * emϕ * s   eα * emβ * c
    ]
end

function matchgate_amplitude(u::AbstractMatrix,
                             n1_in::Int,
                             n2_in::Int,
                             n1_out::Int,
                             n2_out::Int)
    N_in = n1_in + n2_in
    N_out = n1_out + n2_out
    N_in == N_out || return zero(ComplexF64)
    if N_in == 0
        return n1_out == 0 && n2_out == 0 ? one(ComplexF64) : zero(ComplexF64)
    elseif N_in == 1
        if n1_in == 1 && n2_in == 0
            n1_out == 1 && n2_out == 0 && return u[1, 1]
            n1_out == 0 && n2_out == 1 && return u[2, 1]
        elseif n1_in == 0 && n2_in == 1
            n1_out == 1 && n2_out == 0 && return u[1, 2]
            n1_out == 0 && n2_out == 1 && return u[2, 2]
        end
    elseif N_in == 2
        return n1_out == 1 && n2_out == 1 ? det(u) : zero(ComplexF64)
    end
    return zero(ComplexF64)
end

function spinless_matchgate_matrix(u::AbstractMatrix)
    U = zeros(ComplexF64, 4, 4)
    for state_in in 0:3
        n1_in = (state_in >> 0) & 1
        n2_in = (state_in >> 1) & 1
        for state_out in 0:3
            n1_out = (state_out >> 0) & 1
            n2_out = (state_out >> 1) & 1
            U[state_out + 1, state_in + 1] =
                matchgate_amplitude(u, n1_in, n2_in, n1_out, n2_out)
        end
    end
    return U
end

spinless_matchgate_matrix_from_params(params::SpinlessMatchgateParams) =
    spinless_matchgate_matrix(spinless_matchgate_unitary(params.θ))

function apply_matchgate!(psi::MPS,
                          sites::Vector{<:Index},
                          params::SpinlessMatchgateParams;
                          cutoff::Float64=1e-10,
                          maxdim::Int=100)
    params.site2 == params.site1 + 1 || error("Only nearest-neighbor spinless matchgates are supported.")
    i = params.site1
    gate = ITensor(spinless_matchgate_matrix_from_params(params),
                   sites[i]', sites[i + 1]', dag(sites[i]), dag(sites[i + 1]))
    return apply([gate], psi; cutoff=cutoff, maxdim=maxdim)
end

function apply_matchgate_dagger!(psi::MPS,
                                 sites::Vector{<:Index},
                                 params::SpinlessMatchgateParams;
                                 cutoff::Float64=1e-10,
                                 maxdim::Int=100)
    params.site2 == params.site1 + 1 || error("Only nearest-neighbor spinless matchgates are supported.")
    i = params.site1
    u = spinless_matchgate_unitary(params.θ)
    gate = ITensor(spinless_matchgate_matrix(u'),
                   sites[i]', sites[i + 1]', dag(sites[i]), dag(sites[i + 1]))
    return apply([gate], psi; cutoff=cutoff, maxdim=maxdim)
end

function apply_matchgate_sequence!(psi::MPS,
                                   sites::Vector{<:Index},
                                   params_list::AbstractVector{SpinlessMatchgateParams};
                                   cutoff::Float64=1e-10,
                                   maxdim::Int=100)
    for params in params_list
        psi = apply_matchgate!(psi, sites, params; cutoff=cutoff, maxdim=maxdim)
    end
    return psi
end

function build_matchgate_sp_unitary(params::SpinlessMatchgateParams, N::Int; spinful::Bool=false)
    spinful && error("Spinful single-particle unitary construction is not implemented for SpinlessMatchgateParams.")
    i, j = params.site1, params.site2
    u = spinless_matchgate_unitary(params.θ)
    U_full = Matrix{ComplexF64}(I, N, N)
    U_full[i, i] = u[1, 1]
    U_full[i, j] = u[1, 2]
    U_full[j, i] = u[2, 1]
    U_full[j, j] = u[2, 2]
    return U_full
end
