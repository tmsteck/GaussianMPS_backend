mutable struct GaussianUnitary
    U::Matrix{ComplexF64}
end

function update_gaussian_unitary!(gu::GaussianUnitary, U_sp::AbstractMatrix)
    gu.U = Matrix{ComplexF64}(U_sp) * gu.U
    return gu
end

function update_gaussian_unitary_from_matchgate!(gu::GaussianUnitary,
                                                 params::SpinlessMatchgateParams,
                                                 N::Int;
                                                 spinful::Bool=false)
    U_full = build_matchgate_sp_unitary(params, N; spinful=spinful)
    return update_gaussian_unitary!(gu, U_full)
end

function column_givens_decomposition(U::AbstractMatrix)
    n = size(U, 1)
    size(U, 2) == n || error("Givens decomposition requires a square matrix.")
    V = copy(Matrix{ComplexF64}(U))
    rotations = Vector{Tuple{Int, Int, Matrix{ComplexF64}}}()
    for col in 1:n
        for row in n:-1:col+1
            abs(V[row, col]) < 1e-14 && continue
            a = V[row - 1, col]
            b = V[row, col]
            r = sqrt(abs(a)^2 + abs(b)^2)
            r < 1e-14 && continue
            c = conj(a) / r
            s = conj(b) / r
            G = ComplexF64[c s; -conj(s) conj(c)]
            push!(rotations, (row - 1, row, G))
            for k in 1:n
                v1 = V[row - 1, k]
                v2 = V[row, k]
                V[row - 1, k] = c * v1 + s * v2
                V[row, k] = -conj(s) * v1 + conj(c) * v2
            end
        end
    end
    phases = [V[i, i] for i in 1:n]
    return rotations, phases
end

function apply_exact_gaussian_to_mps_spinless!(psi::MPS,
                                               sites::Vector{<:Index},
                                               U_sp::AbstractMatrix;
                                               cutoff::Float64=1e-10,
                                               maxdim::Int=100)
    N = length(sites)
    size(U_sp) == (N, N) || error("Expected $N x $N single-particle unitary, got $(size(U_sp)).")
    rotations, phases = column_givens_decomposition(U_sp)
    for i in 1:N
        if abs(phases[i] - 1.0) > 1e-14
            phase_gate = ITensor(ComplexF64, sites[i]', dag(sites[i]))
            phase_gate[sites[i]' => 1, sites[i] => 1] = 1.0
            phase_gate[sites[i]' => 2, sites[i] => 2] = phases[i]
            orthogonalize!(psi, i)
            psi[i] = noprime(phase_gate * psi[i])
        end
    end
    for (i, j, G) in reverse(rotations)
        j == i + 1 || error("Non-adjacent Givens rotation ($i, $j) is not supported.")
        gate_matrix = spinless_matchgate_matrix(G')
        gate = ITensor(gate_matrix, sites[i]', sites[j]', dag(sites[i]), dag(sites[j]))
        psi = apply([gate], psi; cutoff=cutoff, maxdim=maxdim)
    end
    return psi
end

function apply_accumulated_gaussian_exact!(psi::MPS,
                                           sites::Vector{<:Index},
                                           gu::GaussianUnitary;
                                           cutoff::Float64=1e-10,
                                           maxdim::Int=100,
                                           spinful::Bool=false)
    spinful && error("Exact Gaussian reconstruction is currently spinless only.")
    return apply_exact_gaussian_to_mps_spinless!(psi, sites, gu.U; cutoff=cutoff, maxdim=maxdim)
end

function reconstruct_gaussian_state(psi::MPS,
                                    sites::Vector{<:Index},
                                    gu::GaussianUnitary;
                                    cutoff::Float64=0.0,
                                    maxdim::Int=typemax(Int))
    out = apply_accumulated_gaussian_exact!(copy(psi), sites, gu; cutoff=cutoff, maxdim=maxdim)
    normalize!(out)
    return out
end

function apply_disentangling_dagger!(gu::GaussianUnitary,
                                     params_list::AbstractVector{SpinlessMatchgateParams},
                                     N::Int;
                                     spinful::Bool=false)
    spinful && error("Spinful disentangling frame updates are not implemented.")
    for params in params_list
        U_full = build_matchgate_sp_unitary(params, N; spinful=false)
        gu.U = gu.U * U_full'
    end
    return gu
end
