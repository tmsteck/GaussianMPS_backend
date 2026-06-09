const N_SPIN_ORBITALS = 6
const SPIN_UP = 1
const SPIN_DN = 2

spin_orbital_index(orbital::Int, spin::Int) = 2 * (orbital - 1) + spin

function sector_states(n_spin_orbitals::Int, n_electrons::Int)
    if n_electrons < 0 || n_electrons > n_spin_orbitals
        error("Invalid electron count $n_electrons for $n_spin_orbitals spin orbitals.")
    end
    return [state for state in 0:((1 << n_spin_orbitals) - 1) if count_ones(state) == n_electrons]
end

sector_dimension(n_spin_orbitals::Int, n_electrons::Int) = length(sector_states(n_spin_orbitals, n_electrons))

function apply_annihilation(state::Int, p::Int)
    bit = p - 1
    ((state >> bit) & 1) == 1 || return nothing
    parity = count_ones(state & ((1 << bit) - 1))
    sign = isodd(parity) ? -1.0 : 1.0
    return state & ~(1 << bit), sign
end

function apply_creation(state::Int, p::Int)
    bit = p - 1
    ((state >> bit) & 1) == 0 || return nothing
    parity = count_ones(state & ((1 << bit) - 1))
    sign = isodd(parity) ? -1.0 : 1.0
    return state | (1 << bit), sign
end

function apply_op(state::Int, op::Tuple{Symbol, Int})
    kind, p = op
    if kind == :ann
        return apply_annihilation(state, p)
    elseif kind == :cre
        return apply_creation(state, p)
    else
        error("Unknown fermion operator kind $kind")
    end
end

function apply_operator_product(state::Int, ops_left_to_right)
    coeff = 1.0 + 0im
    current = state
    for op in reverse(ops_left_to_right)
        applied = apply_op(current, op)
        applied === nothing && return nothing
        current, sign = applied
        coeff *= sign
    end
    return current, coeff
end

function add_operator_product!(H::Matrix{ComplexF64},
                               state_to_row::Dict{Int, Int},
                               states::Vector{Int},
                               coefficient,
                               ops_left_to_right)
    abs(coefficient) <= 0 && return H
    for (col, state) in enumerate(states)
        applied = apply_operator_product(state, ops_left_to_right)
        applied === nothing && continue
        new_state, sign = applied
        row = state_to_row[new_state]
        H[row, col] += coefficient * sign
    end
    return H
end

function one_body_sector_matrix(h::AbstractMatrix, states::Vector{Int})
    state_to_row = Dict(state => row for (row, state) in enumerate(states))
    H = zeros(ComplexF64, length(states), length(states))
    for i in 1:size(h, 1), j in 1:size(h, 2)
        abs(h[i, j]) <= 0 && continue
        add_operator_product!(H, state_to_row, states, h[i, j], ((:cre, i), (:ann, j)))
    end
    return H
end

function density_expectation(state::Int, p::Int)
    return ((state >> (p - 1)) & 1) == 1 ? 1.0 : 0.0
end
