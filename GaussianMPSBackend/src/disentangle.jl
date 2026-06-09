Base.@kwdef struct SpinlessDisentanglingCostConfig
    mode::Symbol = :local_bond
    entropy_kind::Symbol = :von_neumann
    reference_bond::Union{Nothing, Int} = nothing
end

function spinless_cost_objective(psi::MPS,
                                 bond::Int,
                                 cost_config::SpinlessDisentanglingCostConfig)
    if cost_config.mode == :local_bond
        return bond_entropy(psi, bond; kind=cost_config.entropy_kind)
    elseif cost_config.mode == :total_entropy
        return total_entropy(psi; kind=cost_config.entropy_kind)
    elseif cost_config.mode == :reference_bond
        ref = cost_config.reference_bond === nothing ? bond : cost_config.reference_bond
        return bond_entropy(psi, ref; kind=cost_config.entropy_kind)
    else
        error("Unknown spinless disentangling cost mode: $(cost_config.mode)")
    end
end

function spinless_cost_after_gate(psi::MPS,
                                  sites::Vector{<:Index},
                                  bond::Int,
                                  θ::AbstractVector{<:Real},
                                  cost_config::SpinlessDisentanglingCostConfig;
                                  cutoff::Float64=1e-10,
                                  maxdim::Int=100)
    params = SpinlessMatchgateParams(θ, bond, bond + 1)
    out = apply_matchgate!(copy(psi), sites, params; cutoff=cutoff, maxdim=maxdim)
    return spinless_cost_objective(out, bond, cost_config)
end

function optimize_matchgate(psi::MPS,
                            sites::Vector{<:Index},
                            bond::Int;
                            max_iter::Int=50,
                            cost_config::SpinlessDisentanglingCostConfig=SpinlessDisentanglingCostConfig(),
                            cutoff::Float64=1e-10,
                            maxdim::Int=100)
    dim(sites[bond]) == 2 || error("Spinful disentangling optimizer is not implemented.")
    starts = Vector{Vector{Float64}}()
    push!(starts, [0.0, 0.0, 0.0, 0.0])
    push!(starts, [0.0, 0.0, pi / 4, 0.0])
    push!(starts, [0.0, 0.0, -pi / 4, 0.0])
    rng = MersenneTwister(10_000 + bond)
    for _ in 1:2
        push!(starts, 0.25 .* randn(rng, 4))
    end

    best_θ = starts[1]
    best_f = Inf
    for θ0 in starts
        f = θ -> spinless_cost_after_gate(psi, sites, bond, θ, cost_config;
                                          cutoff=cutoff, maxdim=maxdim)
        result = optimize(f, θ0, NelderMead(),
                          Optim.Options(iterations=max_iter,
                                        f_tol=1e-7,
                                        x_tol=1e-7,
                                        store_trace=false,
                                        show_trace=false))
        θopt = Vector{Float64}(Optim.minimizer(result))
        fopt = Optim.minimum(result)
        if fopt < best_f
            best_f = fopt
            best_θ = θopt
        end
    end
    return SpinlessMatchgateParams(best_θ, bond, bond + 1)
end

function optimize_matchgate_candidate(psi::MPS,
                                      sites::Vector{<:Index},
                                      bond::Int,
                                      cost_config::SpinlessDisentanglingCostConfig;
                                      optimizer_max_iter::Int=50,
                                      cutoff::Float64=1e-10,
                                      maxdim::Int=100)
    S_before = spinless_cost_objective(psi, bond, cost_config)
    params = optimize_matchgate(psi, sites, bond;
                                max_iter=optimizer_max_iter,
                                cost_config=cost_config,
                                cutoff=cutoff,
                                maxdim=maxdim)
    psi_new = apply_matchgate!(copy(psi), sites, params; cutoff=cutoff, maxdim=maxdim)
    S_after = spinless_cost_objective(psi_new, bond, cost_config)
    return (bond=bond,
            S_before=S_before,
            S_after=S_after,
            delta=S_before - S_after,
            params=params,
            psi_new=psi_new)
end

function apply_candidate_if_improves(psi::MPS,
                                     candidate,
                                     all_params::Vector{SpinlessMatchgateParams};
                                     entropy_tol::Float64=1e-10)
    if candidate.delta > entropy_tol
        push!(all_params, candidate.params)
        return candidate.psi_new
    end
    return psi
end

function disentangling_ladder!(psi::MPS,
                               sites::Vector{<:Index},
                               K::Int;
                               cost_config::SpinlessDisentanglingCostConfig=SpinlessDisentanglingCostConfig(),
                               scheduler::Symbol=:sweep,
                               optimizer_max_iter::Int=50,
                               cutoff::Float64=1e-10,
                               maxdim::Int=100,
                               entropy_tol::Float64=1e-10)
    dim(sites[1]) == 2 || error("Spinful disentangling ladder is not implemented.")
    scheduler == :sweep || error("Only the :sweep disentangling scheduler is included in the detached backend.")
    K >= 0 || error("K must be nonnegative.")
    N = length(sites)
    all_params = SpinlessMatchgateParams[]
    for _ in 1:K
        for bond in 1:N-1
            cand = optimize_matchgate_candidate(psi, sites, bond, cost_config;
                                                optimizer_max_iter=optimizer_max_iter,
                                                cutoff=cutoff,
                                                maxdim=maxdim)
            psi = apply_candidate_if_improves(psi, cand, all_params; entropy_tol=entropy_tol)
        end
        for bond in N-2:-1:1
            cand = optimize_matchgate_candidate(psi, sites, bond, cost_config;
                                                optimizer_max_iter=optimizer_max_iter,
                                                cutoff=cutoff,
                                                maxdim=maxdim)
            psi = apply_candidate_if_improves(psi, cand, all_params; entropy_tol=entropy_tol)
        end
    end
    return psi, all_params
end
