function t2g_l_matrices()
    Lx = ComplexF64[0 0 0; 0 0 im; 0 -im 0]
    Ly = ComplexF64[0 0 -im; 0 0 0; im 0 0]
    Lz = ComplexF64[0 im 0; -im 0 0; 0 0 0]
    return Lx, Ly, Lz
end

function spin_matrices()
    Sx = ComplexF64[0 0.5; 0.5 0]
    Sy = ComplexF64[0 -0.5im; 0.5im 0]
    Sz = ComplexF64[0.5 0; 0 -0.5]
    return Sx, Sy, Sz
end

function build_one_body_hamiltonian(model::T2GSOCImpurityConfig)
    h = zeros(ComplexF64, N_SPIN_ORBITALS, N_SPIN_ORBITALS)
    for orbital in 1:3, spin in 1:2
        p = spin_orbital_index(orbital, spin)
        h[p, p] += model.crystal_fields[orbital]
    end

    Lx, Ly, Lz = t2g_l_matrices()
    Sx, Sy, Sz = spin_matrices()
    soc = model.soc_sign * model.lambda_soc .* (kron(Lx, Sx) + kron(Ly, Sy) + kron(Lz, Sz))
    h .+= soc
    return 0.5 .* (h .+ h')
end

function scaled_model(model::T2GSOCImpurityConfig, interaction_scale::Float64)
    return T2GSOCImpurityConfig(
        n_electrons=model.n_electrons,
        U=model.U * interaction_scale,
        J=model.J * interaction_scale,
        lambda_soc=model.lambda_soc,
        crystal_fields=model.crystal_fields,
        soc_sign=model.soc_sign,
        include_spinflip=model.include_spinflip,
        include_pair_hopping=model.include_pair_hopping,
    )
end

function build_hamiltonian(model::T2GSOCImpurityConfig)
    states = sector_states(N_SPIN_ORBITALS, model.n_electrons)
    state_to_row = Dict(state => row for (row, state) in enumerate(states))
    H = one_body_sector_matrix(build_one_body_hamiltonian(model), states)

    U = model.U
    J = model.J
    U_opposite = U - 2J
    U_same = U - 3J

    for m in 1:3
        up = spin_orbital_index(m, SPIN_UP)
        dn = spin_orbital_index(m, SPIN_DN)
        add_operator_product!(H, state_to_row, states, U, ((:cre, up), (:ann, up), (:cre, dn), (:ann, dn)))
    end

    for m in 1:2, n in (m + 1):3
        for spin_m in (SPIN_UP, SPIN_DN), spin_n in (SPIN_UP, SPIN_DN)
            p = spin_orbital_index(m, spin_m)
            q = spin_orbital_index(n, spin_n)
            coeff = spin_m == spin_n ? U_same : U_opposite
            add_operator_product!(H, state_to_row, states, coeff, ((:cre, p), (:ann, p), (:cre, q), (:ann, q)))
        end

        if model.include_spinflip && !iszero(J)
            m_up = spin_orbital_index(m, SPIN_UP)
            m_dn = spin_orbital_index(m, SPIN_DN)
            n_up = spin_orbital_index(n, SPIN_UP)
            n_dn = spin_orbital_index(n, SPIN_DN)
            add_operator_product!(H, state_to_row, states, -J, ((:cre, m_up), (:cre, n_dn), (:ann, m_dn), (:ann, n_up)))
            add_operator_product!(H, state_to_row, states, -J, ((:cre, n_up), (:cre, m_dn), (:ann, n_dn), (:ann, m_up)))
        end

        if model.include_pair_hopping && !iszero(J)
            m_up = spin_orbital_index(m, SPIN_UP)
            m_dn = spin_orbital_index(m, SPIN_DN)
            n_up = spin_orbital_index(n, SPIN_UP)
            n_dn = spin_orbital_index(n, SPIN_DN)
            add_operator_product!(H, state_to_row, states, J, ((:cre, m_up), (:cre, m_dn), (:ann, n_dn), (:ann, n_up)))
            add_operator_product!(H, state_to_row, states, J, ((:cre, n_up), (:cre, n_dn), (:ann, m_dn), (:ann, m_up)))
        end
    end

    return Hermitian(0.5 .* (H .+ H')), states
end

function ground_state(model::T2GSOCImpurityConfig)
    H, states = build_hamiltonian(model)
    eig = eigen(H)
    idx = argmin(real.(eig.values))
    psi = Vector{ComplexF64}(eig.vectors[:, idx])
    psi ./= norm(psi)
    return ReferenceState(real(eig.values[idx]), psi, states)
end
