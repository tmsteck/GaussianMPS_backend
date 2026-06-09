function gaussian_evolution_unitary(h::AbstractMatrix, dt::Float64)
    return exp(-im * Matrix(h) * dt)
end

struct TwirledDensity
    site_i::Int
    site_j::Int
    spinful::Bool
    U_strength::Float64
    coefficients::Union{Nothing, Array{ComplexF64, 4}}
    row_i::Union{Nothing, Vector{ComplexF64}}
    row_j::Union{Nothing, Vector{ComplexF64}}
end

TwirledDensity(site_i::Int,
               site_j::Int,
               spinful::Bool,
               U_strength::Float64,
               coefficients::Array{ComplexF64, 4}) =
    TwirledDensity(site_i, site_j, spinful, U_strength, coefficients, nothing, nothing)

TwirledDensity(site_i::Int,
               site_j::Int,
               U_strength::Float64,
               row_i::AbstractVector,
               row_j::AbstractVector) =
    TwirledDensity(site_i, site_j, false, U_strength, nothing,
                   collect(ComplexF64, row_i), collect(ComplexF64, row_j))

function twirled_coefficients(twirled::TwirledDensity)
    if twirled.coefficients !== nothing
        return twirled.coefficients
    end
    if twirled.spinful || twirled.row_i === nothing || twirled.row_j === nothing
        error("Twirled coefficients are unavailable for this representation.")
    end
    row_i = twirled.row_i
    row_j = twirled.row_j
    N_sites = length(row_i)
    A = Array{ComplexF64}(undef, N_sites, N_sites, N_sites, N_sites)
    for k in 1:N_sites, l in 1:N_sites, m in 1:N_sites, n in 1:N_sites
        A[k, l, m, n] = twirled.U_strength *
                        conj(row_i[k]) * row_i[l] *
                        conj(row_j[m]) * row_j[n]
    end
    return A
end

function twirl_density_density(site::Int,
                               U_strength::Float64,
                               U_sp::AbstractMatrix;
                               spinful::Bool=true,
                               site_j::Union{Nothing, Int}=nothing)
    N_sites = spinful ? size(U_sp, 1) ÷ 2 : size(U_sp, 1)
    N_sites >= 1 || error("Single-particle unitary must be nonempty.")
    i = site
    j = spinful ? site : (site_j === nothing ? (i < N_sites ? i + 1 : i - 1) : site_j)
    if !spinful
        1 <= i <= N_sites || error("site=$i outside 1:$N_sites.")
        1 <= j <= N_sites || error("site_j=$j outside 1:$N_sites.")
        i != j || error("Spinless density-density twirl requires two distinct sites.")
    end

    if iszero(U_strength)
        if spinful
            return TwirledDensity(i, j, spinful, U_strength, zeros(ComplexF64, 0, 0, 0, 0))
        end
        return TwirledDensity(i, j, U_strength, ComplexF64[], ComplexF64[])
    end

    if spinful
        A = zeros(ComplexF64, N_sites, N_sites, N_sites, N_sites)
        U_up = U_sp[1:N_sites, 1:N_sites]
        U_dn = U_sp[N_sites+1:2N_sites, N_sites+1:2N_sites]
        for k in 1:N_sites, l in 1:N_sites, m in 1:N_sites, n in 1:N_sites
            A[k, l, m, n] = U_strength *
                            conj(U_up[i, k]) * U_up[i, l] *
                            conj(U_dn[i, m]) * U_dn[i, n]
        end
        return TwirledDensity(i, j, spinful, U_strength, A)
    end

    return TwirledDensity(i, j, U_strength, @view(U_sp[i, :]), @view(U_sp[j, :]))
end

function build_spinless_twirled_number_mpo(sites::Vector{<:Index},
                                           row::AbstractVector{<:Complex};
                                           tol::Float64=1e-10)
    N = length(sites)
    length(row) == N || error("Twirl row length $(length(row)) does not match number of sites $N.")
    ampo = OpSum()
    for k in 1:N, l in 1:N
        c = conj(row[k]) * row[l]
        if abs(c) > tol
            ampo += c, "Cdag", k, "C", l
        end
    end
    return MPO(ampo, sites)
end

function apply_spinless_twirled_projector_evolution!(psi::MPS,
                                                     sites::Vector{<:Index},
                                                     twirled::TwirledDensity,
                                                     dt::Float64;
                                                     cutoff::Float64=1e-10,
                                                     maxdim::Int=100,
                                                     tol::Float64=1e-10)
    if twirled.row_i === nothing || twirled.row_j === nothing
        error("Spinless projector evolution requires compact twirl rows.")
    end
    coeff = exp(-im * twirled.U_strength * dt) - 1
    abs(coeff) < tol && return psi
    n_i_tilde = build_spinless_twirled_number_mpo(sites, twirled.row_i; tol=tol)
    n_j_tilde = build_spinless_twirled_number_mpo(sites, twirled.row_j; tol=tol)
    psi_projected = apply(n_j_tilde, psi; cutoff=cutoff, maxdim=maxdim)
    psi_projected = apply(n_i_tilde, psi_projected; cutoff=cutoff, maxdim=maxdim)
    psi = add(psi, coeff * psi_projected; cutoff=cutoff, maxdim=maxdim)
    normalize!(psi)
    return psi
end

function apply_twirled_evolution!(psi::MPS,
                                  sites::Vector{<:Index},
                                  twirled::TwirledDensity,
                                  dt::Float64;
                                  evolution_method::Symbol=:krylov,
                                  krylov_dim::Int=10,
                                  taylor_order::Int=2,
                                  cutoff::Float64=1e-10,
                                  maxdim::Int=100)
    evolution_method in (:krylov, :taylor) || error("Unknown evolution_method=$evolution_method.")
    krylov_dim > 0 || error("krylov_dim must be positive.")
    taylor_order > 0 || error("taylor_order must be positive.")
    iszero(twirled.U_strength) && return psi
    if !twirled.spinful && twirled.row_i !== nothing && twirled.row_j !== nothing
        return apply_spinless_twirled_projector_evolution!(psi, sites, twirled, dt;
                                                           cutoff=cutoff,
                                                           maxdim=maxdim)
    end
    error("Only compact spinless twirled projector evolution is currently supported.")
end
