using ForwardDiff

function thermo_central_jacobian(f, x, step)
    fd = zeros(length(f(x)), length(x))
    for j in eachindex(x)
        h = step isa Number ? step : step[j]
        up, down = copy(x), copy(x)
        up[j] += h
        down[j] -= h
        fd[:, j] .= (f(up) .- f(down)) ./ (2h)
    end
    return fd
end

function thermo_test_system()
    compile_system(load_database(:phreeqc); elements=["Ca", "C", "S(6)"],
                   phases=["Gypsum", "Anhydrite", "Calcite"])
end

@testset "Pure-water properties, temperature-pressure domain, and equilibrium constants" begin
    db = load_database(:phreeqc)
    sys = thermo_test_system()
    # PHREEQC v3.8.6 reference points for the Bradley–Pitzer relation and water density.
    water_ref = ((25., 0.99704301, 78.38441784, 0.51002479, 0.32849063),
                 (75., 0.97483715, 62.26514985, 0.56452093, 0.33725519))
    species_ref = ("CaSO4" => (2.25, 2.38948068526145),
                   "HCO3-" => (10.3288543785064, 10.1252518355730),
                   "OH-" => (-13.9947515422081, -12.6877276336208))
    phase_ref = ("Gypsum" => (-4.5823799790436, -4.7139996333233),
                 "Anhydrite" => (-4.2775267316387, -4.9078378559843),
                 "Calcite" => (-8.4799646556431, -9.1223719146345))
    for (j, (tc, rho, eps, A, B)) in enumerate(water_ref)
        dh = debye_huckel_params(tc, 1.)
        @test water_density(tc, 1.) == dh.rho
        @test water_dielectric(tc, 1.) == dh.eps
        @test isapprox(dh.rho, rho; atol=3e-5, rtol=0)
        @test isapprox(dh.eps, eps; atol=5e-8, rtol=0)
        @test isapprox(dh.A, A; atol=1e-5, rtol=0)
        @test isapprox(dh.B, B; atol=1e-5, rtol=0)
        slk, plk = zeros(nspecies(sys)), zeros(nphases(sys))
        @test calc_species_logk!(slk, sys, tc, 1.) === slk
        @test calc_phase_logk!(plk, sys, tc, 1.) === plk
        for (name, values) in species_ref
            @test isapprox(slk[species_index(sys, name)], values[j]; atol=1e-11, rtol=0)
        end
        for (name, values) in phase_ref
            @test isapprox(plk[phase_index(sys, name)], values[j]; atol=1e-11, rtol=0)
        end
    end
    @test water_density(75., 200.) > water_density(75., 1.)
    @test all(x -> isfinite(x) && x > 0, values(debye_huckel_params(300., 1000.)))
    @test water_density(0., 1.) > 0.99
    for (tc, p) in ((400., 5000.), (600., 5000.), (-5., 1.), (25., 0.), (25., 1001.), (NaN, 1.))
        @test_throws DomainError water_density(tc, p)
        @test_throws DomainError water_dielectric(tc, p)
        @test_throws DomainError debye_huckel_params(tc, p)
        @test_throws DomainError calc_species_logk!(zeros(nspecies(sys)), sys, tc, p)
        @test_throws DomainError calc_phase_logk!(zeros(nphases(sys)), sys, tc, p)
    end
    @test_throws DomainError ForwardDiff.derivative(t -> water_density(t, 1.), -5.)
    @test_throws DomainError eval_analytic_logk(4., 3., Float64[], 301.)
    @test eval_analytic_logk(4., 3., zeros(6), 75.) == eval_analytic_logk(4., 3., Float64[], 75.)

    ice = PhaseRecord("Ice", "H2O", 10., 0., [0., 0.01], Dict("H2O"=>1.), 0., 0., 0., 19.)
    ice_sys = compile_system(fixture_db(SpeciesRecord[]; phases=Dict("Ice"=>ice));
                             elements=String[], phases=["Ice"])
    out = zeros(1)
    @test only(calc_phase_logk!(out, ice_sys, 25., 1.)) == 0.01 * 298.15
    @test only(calc_phase_logk!(out, ice_sys, 25., 0.5)) == 0.01 * 298.15
    delta_v = 18.016 / water_density(25., 200.) - 19.
    @test only(calc_phase_logk!(out, ice_sys, 25., 200.)) ≈ 2.9815 - delta_v * 199 / (log(10.) * 82.057 * 298.15)
    @test ForwardDiff.derivative(1.) do p
        only(calc_phase_logk!(zeros(typeof(p), 1), ice_sys, 25., p))
    end == 0

    llnl = load_database(:llnl)
    sulfur = compile_system(llnl; elements=["S"])
    species = llnl.species["S2O6-2"]
    idx = species_index(sulfur, species.name)
    named = [38.0229, 7.99407e-3, -2.7655e4, -1.4506e1, 199838.45]
    for tc in (25., 75.)
        expected = eval_analytic_logk(species.logk_25C, species.delta_h, species.analytic_coeffs, tc) +
                   0.5 * eval_analytic_logk(-85.9951, 559.543, named, tc)
        @test calc_species_logk!(zeros(nspecies(sulfur)), sulfur, tc, 1.)[idx] ≈ expected
    end
    @test db.phases["Gypsum"].vm == 73.9
end

@testset "Pitzer magnesite saturation at 34.5 degrees Celsius" begin
    sys = compile_system(load_database(:pitzer); elements=["Na", "Cl", "Mg", "C(4)"],
                         phases=["Magnesite"], redox_mode=:fixed)
    solution = speciate(sys, Dict("Na"=>0.1, "Cl"=>0.102, "Mg"=>0.001, "C(4)"=>0.001);
                        tc=34.5, patm=1.0, pH=6.5, pe=4.0)
    # High-precision selected output from PHREEQC 3.8.6-17100 with pitzer.dat.
    @test isapprox(only(solution.phase_si), -2.578950599775; atol=2e-6, rtol=0)
end

@testset "Thermodynamic AD and central finite differences" begin
    sys = thermo_test_system()
    functions = (
        x -> [water_density(x[1], x[2])],
        x -> [water_dielectric(x[1], x[2])],
        x -> collect(values(debye_huckel_params(x[1], x[2]))),
        x -> calc_species_logk!(zeros(eltype(x), nspecies(sys)), sys, x[1], x[2]; I=0.23),
        x -> calc_phase_logk!(zeros(eltype(x), nphases(sys)), sys, x[1], x[2]; I=0.23),
    )
    report = zeros(5, 2)
    for (i, f) in enumerate(functions), x in ([25., 150.], [75., 550.])
        ad = ForwardDiff.jacobian(f, x)
        fd = thermo_central_jacobian(f, x, [0.003, 0.01])
        differences = abs.(ad - fd)
        @test all(isfinite, ad)
        @test maximum(differences) < 1e-7
        report[i, :] .= max.(report[i, :], vec(maximum(differences; dims=1)))
    end
    println("THERMO_AD_ABS_MAX_T_P=", repr(report))
    by_strength = (
        x -> calc_species_logk!(zeros(eltype(x), nspecies(sys)), sys, 75., 550.; I=only(x)),
        x -> calc_phase_logk!(zeros(eltype(x), nphases(sys)), sys, 75., 550.; I=only(x)),
    )
    strength_errors = Float64[]
    for f in by_strength
        ad = ForwardDiff.jacobian(f, [0.23])
        fd = thermo_central_jacobian(f, [0.23], 1e-5)
        push!(strength_errors, maximum(abs, ad-fd))
        @test last(strength_errors) < 1e-7
        @test all(isfinite, ForwardDiff.jacobian(f, [0.]))
    end
    println("THERMO_AD_ABS_MAX_I=", strength_errors)
end

function phase2_thermo_allocations(sys, slk, plk, tc, patm, strength)
    calc_species_logk!(slk, sys, tc, patm; I=strength)
    calc_phase_logk!(plk, sys, tc, patm; I=strength)
    species = @allocated calc_species_logk!(slk, sys, tc, patm; I=strength)
    phases = @allocated calc_phase_logk!(plk, sys, tc, patm; I=strength)
    return species, phases
end

@testset "Zero-allocation in-place thermodynamic paths" begin
    sys = thermo_test_system()
    bytes = phase2_thermo_allocations(sys, zeros(nspecies(sys)), zeros(nphases(sys)), 75., 550., 0.23)
    @test bytes == (0, 0)
    println("THERMO_ALLOC_BYTES=", bytes)
end
@testset "Pressure correction for gases and solids without Vm" begin
    for (db,mode,elem,phases,tc,p,depends) in (
        (:llnl,:nonredox,["Na","Al","Si"],["Kaolinite","Albite"],225.,50.,false),
        (:phreeqc,:nonredox,["Ca","S(6)"],["Gypsum","Anhydrite"],200.,600.,true),
        (:phreeqc,:nonredox,["C(4)"],["CO2(g)"],200.,580.,true),
    )
        sys=compile_system(load_database(db);redox_mode=mode,elements=elem,phases)
        function thermal(u)
            return calc_phase_logk!(zeros(eltype(u),nphases(sys)),sys,u[1],u[2];I=.6)
        end
        x=[tc,p]
        delta=thermal(x)-thermal([tc,1.])
        jac=ForwardDiff.jacobian(thermal,x)
        @test (maximum(abs,delta)>1e-6) == depends
        @test (maximum(abs,jac[:,2])>1e-9) == depends
        @test maximum(abs,jac-thermo_central_jacobian(thermal,x,[1e-3,1e-2]))<1e-8
    end
end
