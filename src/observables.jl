function sector_one_body_expectation(psi::AbstractVector, states::Vector{Int}, op::AbstractMatrix)
    O = one_body_sector_matrix(op, states)
    return real(dot(psi, O * psi))
end

function orbital_occupancies(psi::AbstractVector, states::Vector{Int})
    out = zeros(Float64, 3)
    weights = abs2.(psi)
    for (amp2, state) in zip(weights, states)
        for orbital in 1:3
            up = spin_orbital_index(orbital, SPIN_UP)
            dn = spin_orbital_index(orbital, SPIN_DN)
            out[orbital] += amp2 * (density_expectation(state, up) + density_expectation(state, dn))
        end
    end
    return Tuple(out)
end

function double_occupancies(psi::AbstractVector, states::Vector{Int})
    out = zeros(Float64, 3)
    weights = abs2.(psi)
    for (amp2, state) in zip(weights, states)
        for orbital in 1:3
            up = spin_orbital_index(orbital, SPIN_UP)
            dn = spin_orbital_index(orbital, SPIN_DN)
            out[orbital] += amp2 * density_expectation(state, up) * density_expectation(state, dn)
        end
    end
    return Tuple(out)
end

function total_sz(psi::AbstractVector, states::Vector{Int})
    val = 0.0
    weights = abs2.(psi)
    for (amp2, state) in zip(weights, states)
        for orbital in 1:3
            val += 0.5 * amp2 * density_expectation(state, spin_orbital_index(orbital, SPIN_UP))
            val -= 0.5 * amp2 * density_expectation(state, spin_orbital_index(orbital, SPIN_DN))
        end
    end
    return val
end

function soc_matrix(model::T2GSOCImpurityConfig)
    no_soc = T2GSOCImpurityConfig(
        n_electrons=model.n_electrons,
        U=model.U,
        J=model.J,
        lambda_soc=0.0,
        crystal_fields=(0.0, 0.0, 0.0),
        soc_sign=model.soc_sign,
        include_spinflip=model.include_spinflip,
        include_pair_hopping=model.include_pair_hopping,
    )
    with_unit_soc = T2GSOCImpurityConfig(
        n_electrons=model.n_electrons,
        U=model.U,
        J=model.J,
        lambda_soc=1.0,
        crystal_fields=(0.0, 0.0, 0.0),
        soc_sign=model.soc_sign,
        include_spinflip=model.include_spinflip,
        include_pair_hopping=model.include_pair_hopping,
    )
    return build_one_body_hamiltonian(with_unit_soc) - build_one_body_hamiltonian(no_soc)
end

function local_observables(model::T2GSOCImpurityConfig, psi::AbstractVector, states::Vector{Int})
    return (
        orbital_occupancies=orbital_occupancies(psi, states),
        double_occupancies=double_occupancies(psi, states),
        total_sz=total_sz(psi, states),
        soc_expectation=sector_one_body_expectation(psi, states, soc_matrix(model)),
    )
end
