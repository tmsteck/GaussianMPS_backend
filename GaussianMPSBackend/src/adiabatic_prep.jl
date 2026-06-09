function evolve_dense(H::Hermitian, psi::AbstractVector, dt::Float64)
    eig = eigen(H)
    phases = exp.(-im .* dt .* real.(eig.values))
    out = eig.vectors * (phases .* (eig.vectors' * psi))
    return Vector{ComplexF64}(out ./ norm(out))
end

function gap_scan(model::T2GSOCImpurityConfig, prep::AdiabaticPrepConfig=AdiabaticPrepConfig())
    rows = NamedTuple[]
    prev = nothing
    min_gap = Inf
    min_scale = NaN
    final_scale = prep.final_interaction_scale
    initial_scale = prep.initial_interaction_scale
    ngrid = max(2, prep.gap_grid)

    for (idx, x) in enumerate(range(0.0, 1.0; length=ngrid))
        sched = schedule_value(x, prep.schedule)
        scale = initial_scale + (final_scale - initial_scale) * sched
        H, states = build_hamiltonian(scaled_model(model, scale))
        eig = eigen(H)
        vals = real.(eig.values)
        gap = length(vals) >= 2 ? vals[2] - vals[1] : NaN
        gs = eig.vectors[:, 1]
        overlap_prev = prev === nothing ? NaN : real(abs(dot(prev, gs))^2)
        if isfinite(gap) && gap < min_gap
            min_gap = gap
            min_scale = scale
        end
        push!(rows, (
            grid_index=idx,
            schedule_coordinate=x,
            interaction_scale=scale,
            E0=vals[1],
            E1=length(vals) >= 2 ? vals[2] : NaN,
            gap01=gap,
            overlap_prev_ground=overlap_prev,
            sector_dim=length(states),
        ))
        prev = gs
    end

    isinf(min_gap) && (min_gap = NaN)
    sector_dim = isempty(rows) ? 0 : rows[1].sector_dim
    return GapScanResult(rows, min_gap, min_scale, sector_dim)
end

function prepare_ground_state(model::T2GSOCImpurityConfig, prep::AdiabaticPrepConfig=AdiabaticPrepConfig())
    initial_model = scaled_model(model, prep.initial_interaction_scale)
    final_model = scaled_model(model, prep.final_interaction_scale)
    initial_ref = ground_state(initial_model)
    final_ref = ground_state(final_model)

    psi = copy(initial_ref.state)
    rows = NamedTuple[]
    dt = prep.total_time / prep.steps
    for step in 1:prep.steps
        x_mid = (step - 0.5) / prep.steps
        scale = prep.initial_interaction_scale +
                (prep.final_interaction_scale - prep.initial_interaction_scale) *
                schedule_value(x_mid, prep.schedule)
        H_mid, _ = build_hamiltonian(scaled_model(model, scale))
        psi = evolve_dense(H_mid, psi, dt)

        if step == 1 || step == prep.steps || step % max(1, fld(prep.steps, 20)) == 0
            inst_ref = ground_state(scaled_model(model, scale))
            fidelity_inst = real(abs(dot(inst_ref.state, psi))^2)
            push!(rows, (
                step=step,
                time=step * dt,
                interaction_scale=scale,
                instantaneous_energy=real(dot(psi, Matrix(H_mid) * psi)),
                fidelity_to_instantaneous_ground=fidelity_inst,
            ))
        end
    end

    H_final, states = build_hamiltonian(final_model)
    energy = real(dot(psi, Matrix(H_final) * psi))
    variance = real(dot(Matrix(H_final) * psi, Matrix(H_final) * psi)) - energy^2
    variance = max(0.0, variance)
    fidelity = real(abs(dot(final_ref.state, psi))^2)
    gaps = gap_scan(model, prep)
    obs = local_observables(final_model, psi, states)
    certified = fidelity >= prep.fidelity_success_threshold &&
                isfinite(gaps.minimum_gap) &&
                gaps.minimum_gap > prep.gap_warning_threshold
    summary = (
        model="t2g_soc_impurity",
        n_electrons=model.n_electrons,
        sector_dim=length(states),
        total_time=prep.total_time,
        steps=prep.steps,
        schedule=String(prep.schedule),
        final_fidelity=fidelity,
        final_energy=energy,
        reference_energy=final_ref.energy,
        energy_error=energy - final_ref.energy,
        variance=variance,
        minimum_gap=gaps.minimum_gap,
        minimum_gap_scale=gaps.minimum_gap_scale,
        certified_success=certified,
    )
    return PrepResult(model, prep, psi, final_ref, states, Matrix{ComplexF64}(I, N_SPIN_ORBITALS, N_SPIN_ORBITALS),
                      rows, gaps, summary)
end

function validate_against_reference(result::PrepResult, reference::ReferenceState=result.reference)
    fidelity = real(abs(dot(reference.state, result.final_state))^2)
    H, states = build_hamiltonian(scaled_model(result.model, result.prep_config.final_interaction_scale))
    energy = real(dot(result.final_state, Matrix(H) * result.final_state))
    variance = real(dot(Matrix(H) * result.final_state, Matrix(H) * result.final_state)) - energy^2
    variance = max(0.0, variance)
    obs = local_observables(result.model, result.final_state, states)
    report = (
        fidelity=fidelity,
        energy=energy,
        reference_energy=reference.energy,
        energy_error=energy - reference.energy,
        variance=variance,
        minimum_gap=result.gap_scan.minimum_gap,
        certified_success=result.summary.certified_success,
    )
    return ValidationReport(report, obs)
end
