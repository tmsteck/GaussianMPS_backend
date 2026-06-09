function create_sites(N::Int; conserve_qns::Bool=true, spinful::Bool=false)
    if spinful
        return siteinds("Electron", N; conserve_qns=conserve_qns)
    end
    return siteinds("Fermion", N; conserve_qns=conserve_qns)
end

function half_filling_state(sites::Vector{<:Index}, spinful::Bool=false)
    N = length(sites)
    state = Vector{String}(undef, N)
    for i in 1:N
        state[i] = if spinful
            isodd(i) ? "Up" : "Dn"
        else
            isodd(i) ? "1" : "0"
        end
    end
    return MPS(sites, state)
end

function schmidt_entropy(p::AbstractVector{<:Real}; kind::Symbol=:von_neumann)
    weights = collect(Float64, p)
    weights = weights[weights .> 1e-15]
    isempty(weights) && return 0.0
    weights ./= sum(weights)
    if kind == :von_neumann
        return -sum(weights .* log.(weights))
    elseif kind == :renyi2
        return -log(sum(weights .^ 2))
    else
        error("Unknown entropy kind: $kind")
    end
end

function bond_entropy(psi::MPS, bond::Int; kind::Symbol=:von_neumann)
    1 <= bond < length(psi) || error("Bond $bond is outside 1:$(length(psi) - 1).")
    orthogonalize!(psi, bond)
    left_inds = bond > 1 ? (only(linkinds(psi, bond - 1)),) : ()
    _, S, _ = svd(psi[bond], (left_inds..., siteind(psi, bond)))
    p = real.(diag(S) .^ 2)
    return schmidt_entropy(p; kind=kind)
end

function bond_probability_spectrum(psi::MPS, bond::Int)
    1 <= bond < length(psi) || error("Bond $bond is outside 1:$(length(psi) - 1).")
    orthogonalize!(psi, bond)
    left_inds = bond > 1 ? (only(linkinds(psi, bond - 1)),) : ()
    _, S, _ = svd(psi[bond], (left_inds..., siteind(psi, bond)))
    p = collect(Float64, real.(diag(S) .^ 2))
    p = p[p .> 1e-15]
    isempty(p) && return Float64[]
    p ./= sum(p)
    return p
end

function total_entropy(psi::MPS; kind::Symbol=:von_neumann)
    return sum(bond_entropy(psi, b; kind=kind) for b in 1:length(psi)-1)
end

function mps_to_dense_vector(psi::MPS)
    T = psi[1]
    for i in 2:length(psi)
        T *= psi[i]
    end
    T = noprime(T)
    arr = Array(T, siteinds(psi)...)
    return vec(arr)
end

function dense_state_fidelity(a::AbstractVector, b::AbstractVector)
    na = dot(a, a)
    nb = dot(b, b)
    (real(na) <= 0 || real(nb) <= 0) && return 0.0
    return real(abs(dot(a, b))^2 / (na * nb))
end

function dense_mps_fidelity(ψ_dense::AbstractVector, ψ_mps::MPS)
    return dense_state_fidelity(ψ_dense, mps_to_dense_vector(ψ_mps))
end

function mps_fidelity(psi_a::MPS, psi_b::MPS)
    psi_b_aligned = replace_siteinds(psi_b, siteinds(psi_a))
    overlap = inner(psi_a, psi_b_aligned)
    return real(abs(overlap)^2 / (inner(psi_a, psi_a) * inner(psi_b_aligned, psi_b_aligned)))
end
