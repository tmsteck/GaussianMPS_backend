using Test
using LinearAlgebra
using Random
using ITensors
using GaussianMPSBackend

function random_product_state_local(sites::Vector{<:Index}, rng::AbstractRNG)
    tensors = Vector{ITensor}(undef, length(sites))
    for i in eachindex(sites)
        α = randn(rng) + im * randn(rng)
        β = randn(rng) + im * randn(rng)
        nrm = sqrt(abs2(α) + abs2(β))
        T = ITensor(ComplexF64, sites[i])
        T[sites[i] => 1] = α / nrm
        T[sites[i] => 2] = β / nrm
        tensors[i] = T
    end
    psi = MPS(tensors)
    normalize!(psi)
    return psi
end

function random_spinless_matchgate_params_local(rng::AbstractRNG, bond::Int)
    θ = (
        2π * rand(rng) - π,
        2π * rand(rng) - π,
        0.5π * rand(rng),
        2π * rand(rng) - π,
    )
    return SpinlessMatchgateParams(θ, bond, bond + 1)
end

@testset "GaussianMPSBackend" begin
    @testset "Load/API smoke" begin
        @test sector_dimension(6, 2) == 15
        @test isdefined(GaussianMPSBackend, :TwirledDensity)
        @test isdefined(GaussianMPSBackend, :disentangling_ladder!)
        @test isdefined(GaussianMPSBackend, :prepare_ground_state)
    end

    @test sector_dimension(6, 2) == 15
    @test sector_dimension(6, 5) == 6

    model = T2GSOCImpurityConfig(
        n_electrons=2,
        U=2.0,
        J=0.0,
        lambda_soc=0.0,
        crystal_fields=(0.0, 0.0, 0.0),
    )
    H, states = build_hamiltonian(model)
    @test length(states) == 15
    @test Matrix(H) ≈ Matrix(H)'
    @test minimum(real.(eigvals(H))) ≈ 2.0 atol=1e-12

    gapped = default_t2g_mott_config(
        n_electrons=2,
        U=0.5,
        J=0.0,
        lambda_soc=0.2,
        crystal_fields=(0.0, 0.4, 0.9),
    )
    prep = AdiabaticPrepConfig(total_time=20.0, steps=120, gap_grid=9, fidelity_success_threshold=0.95)
    result = prepare_ground_state(gapped, prep)
    report = validate_against_reference(result)
    @test report.summary.fidelity > 0.95
    @test report.summary.minimum_gap > 1e-8
    @test result.summary.certified_success
    @test length(result.gap_scan.rows) == 9
    @test length(report.observables.orbital_occupancies) == 3

    gapless = T2GSOCImpurityConfig(
        n_electrons=1,
        U=0.0,
        J=0.0,
        lambda_soc=0.0,
        crystal_fields=(0.0, 0.0, 0.0),
    )
    gapless_scan = gap_scan(gapless, AdiabaticPrepConfig(total_time=1.0, steps=4, gap_grid=3))
    @test gapless_scan.minimum_gap ≈ 0.0 atol=1e-12

    tmp = mktempdir()
    paths = export_prep_result(result, tmp)
    @test isfile(paths.artifact)
    @test isfile(paths.metadata)
    loaded = load_prep_result(tmp)
    @test loaded.summary.final_fidelity ≈ result.summary.final_fidelity

    @testset "Spinless matchgate exact inverse" begin
        sites = create_sites(4; conserve_qns=false, spinful=false)
        rng = MersenneTwister(11)
        psi0 = random_product_state_local(sites, rng)
        circuit = [
            random_spinless_matchgate_params_local(rng, 1),
            random_spinless_matchgate_params_local(rng, 2),
            random_spinless_matchgate_params_local(rng, 3),
        ]
        psi_ent = copy(psi0)
        for params in circuit
            psi_ent = apply_matchgate!(psi_ent, sites, params; cutoff=0.0, maxdim=typemax(Int))
        end
        @test total_entropy(psi_ent) > 1e-3
        psi_inv = copy(psi_ent)
        for params in Iterators.reverse(circuit)
            psi_inv = apply_matchgate_dagger!(psi_inv, sites, params; cutoff=0.0, maxdim=typemax(Int))
        end
        @test mps_fidelity(psi0, psi_inv) > 1 - 1e-10
        @test total_entropy(psi_inv) < 1e-10
    end

    @testset "Random matchgate disentangling" begin
        sites = create_sites(2; conserve_qns=false, spinful=false)
        psi0 = MPS(sites, ["1", "0"])
        rng = MersenneTwister(7)
        params = random_spinless_matchgate_params_local(rng, 1)
        psi_ent = apply_matchgate!(copy(psi0), sites, params; cutoff=0.0, maxdim=typemax(Int))
        S_ent = total_entropy(psi_ent)
        @test S_ent > 1e-3
        psi_dis, params_list = disentangling_ladder!(
            copy(psi_ent),
            sites,
            1;
            optimizer_max_iter=80,
            cutoff=0.0,
            maxdim=typemax(Int),
        )
        @test !isempty(params_list)
        @test total_entropy(psi_dis) < 1e-4
    end

    @testset "Exact spinless Gaussian reconstruction" begin
        sites = create_sites(4; conserve_qns=false, spinful=false)
        rng = MersenneTwister(23)
        psi0 = random_product_state_local(sites, rng)
        params = [
            random_spinless_matchgate_params_local(rng, 1),
            random_spinless_matchgate_params_local(rng, 2),
            random_spinless_matchgate_params_local(rng, 3),
        ]
        U = Matrix{ComplexF64}(I, 4, 4)
        psi_gate = copy(psi0)
        for p in params
            psi_gate = apply_matchgate!(psi_gate, sites, p; cutoff=0.0, maxdim=typemax(Int))
            U = GaussianMPSBackend.build_matchgate_sp_unitary(p, 4; spinful=false) * U
        end
        psi_givens = apply_accumulated_gaussian_exact!(
            copy(psi0),
            sites,
            GaussianUnitary(U);
            cutoff=0.0,
            maxdim=typemax(Int),
        )
        @test mps_fidelity(psi_gate, psi_givens) > 1 - 1e-10
    end

    @testset "Twirl/disentangle frame invariance" begin
        N = 4
        sites = create_sites(N; conserve_qns=false, spinful=false)
        psi_tracked = MPS(sites, ["1", "0", "1", "0"])
        psi_plain = copy(psi_tracked)
        h = ComplexF64[
            0.2  -1.0   0.0   0.0
           -1.0   0.1  -0.7   0.0
            0.0  -0.7  -0.1  -0.8
            0.0   0.0  -0.8   0.3
        ]
        U_step = gaussian_evolution_unitary(h, 0.08)
        gu_tracked = GaussianUnitary(Matrix{ComplexF64}(I, N, N))
        gu_plain = GaussianUnitary(Matrix{ComplexF64}(I, N, N))
        for _ in 1:2
            update_gaussian_unitary!(gu_tracked, U_step)
            update_gaussian_unitary!(gu_plain, U_step)
            tw_tracked = twirl_density_density(2, 0.4, gu_tracked.U; spinful=false, site_j=3)
            tw_plain = twirl_density_density(2, 0.4, gu_plain.U; spinful=false, site_j=3)
            psi_tracked = apply_twirled_evolution!(psi_tracked, sites, tw_tracked, 0.08;
                                                   cutoff=0.0, maxdim=typemax(Int))
            psi_plain = apply_twirled_evolution!(psi_plain, sites, tw_plain, 0.08;
                                                 cutoff=0.0, maxdim=typemax(Int))
            psi_tracked, params_list = disentangling_ladder!(psi_tracked, sites, 1;
                                                              optimizer_max_iter=30,
                                                              cutoff=0.0,
                                                              maxdim=typemax(Int))
            apply_disentangling_dagger!(gu_tracked, params_list, N; spinful=false)
        end
        full_tracked = reconstruct_gaussian_state(psi_tracked, sites, gu_tracked;
                                                  cutoff=0.0, maxdim=typemax(Int))
        full_plain = reconstruct_gaussian_state(psi_plain, sites, gu_plain;
                                                cutoff=0.0, maxdim=typemax(Int))
        @test mps_fidelity(full_tracked, full_plain) > 1 - 1e-8
    end
end
