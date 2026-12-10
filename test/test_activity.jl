@testset "Davies, extended Debye–Hückel, and water activity" begin
    gamma = GeoChem.species_log10_gamma
    sys = thermo_test_system()
    db = load_database(:phreeqc)
    @test db.species["Ca+2"].gflag == 2
    @test db.species["CO2"].gflag == 0 && db.species["CO2"].dhb == 0.066
    @test sys.gflag[species_index(sys, "e-")] == sys.gflag[species_index(sys, "H2O")] == 3
    dh = debye_huckel_params(25., 1.)
    I, z, a, b = 0.27, -2., 5., 0.165
    root = sqrt(I)
    deriv_davies = -dh.A*z^2 * (1/(2root*(1+root)^2) - 0.3)
    deriv_extended = -dh.A*z^2 / (2root*(1+a*dh.B*root)^2) + b
    errors = Float64[]
    for (flag, expected) in ((1, deriv_davies), (2, deriv_extended))
        f(x) = gamma(z, flag, a, b, x, dh.A, dh.B)
        error = abs(ForwardDiff.derivative(f, I) - expected)
        push!(errors, error)
        @test error < 1e-13
        @test ForwardDiff.derivative(f, 0.) == 0.
        @test f(0.) == 0.
    end
    println("STANDARD_AD_ANALYTIC_ABS_MAX=", maximum(errors))
    @test gamma(0., 0, 0., 0.066, I, dh.A, dh.B) == 0.066I
    @test gamma(-1., 3, a, b, I, dh.A, dh.B) == 0.
    m = zeros(nspecies(sys))
    m[species_index(sys, "Ca+2")] = 0.3
    m[species_index(sys, "H2O")] = 55.5
    m[species_index(sys, "e-")] = 1.0
    out = similar(m)
    @test aqueous_water_activity(sys, m) == 1 - 0.017 * 0.3
    @test calc_activity!(out, sys, m, I, 25., 1.) == aqueous_water_activity(sys, m)
    @test out[species_index(sys, "H2O")] == out[species_index(sys, "e-")] == 0.
    @test out[species_index(sys, "Ca+2")] ≈ gamma(2., 2, 5., 0.165, I, dh.A, dh.B)
end

function pitzer_test_output(sys, m, tc, p)
    T = eltype(m)
    out = similar(m)
    scratch = PitzerScratch{T}(sys)
    aw = calc_pitzer_activity!(out, sys, m, tc, p, scratch)
    return vcat(out, aw)
end

function pitzer_inputs(sys, entries)
    m = zeros(nspecies(sys))
    for (name, value) in entries
        m[species_index(sys, name)] = value
    end
    return m
end

@testset "Pitzer values, dilute limit, and AD in temperature and full composition" begin
    db = load_database(:pitzer)
    salt = compile_system(db; elements=["Na", "Cl"])
    mix = compile_system(db; elements=["Ca", "Na", "Cl", "S(6)"])
    salt_m = pitzer_inputs(salt, ("Na+"=>3., "Cl-"=>3.))
    mix_m = pitzer_inputs(mix, ("Ca+2"=>0.4, "Na+"=>1.1, "Cl-"=>1.4, "SO4-2"=>0.25))
    salt_out = pitzer_test_output(salt, salt_m, 25., 1.)
    gamma_pm = 10^((salt_out[species_index(salt, "Na+")] + salt_out[species_index(salt, "Cl-")]) / 2)
    @test abs(last(salt_out) - 0.89318) < 1e-4
    @test abs(gamma_pm - 0.714) < 0.002
    # The KCl reference coefficients come from the full database even though K+ is absent from this subsystem.
    @test species_index(salt, "K+") === nothing
    @test isapprox(10^salt_out[species_index(salt, "Cl-")], 0.5698354473; atol=3e-6, rtol=0)
    @test isapprox(10^salt_out[species_index(salt, "Na+")], 0.8948829768; atol=3e-6, rtol=0)
    scratch = PitzerScratch(salt)
    out = similar(salt_m)
    @test calc_activity!(out, salt, salt_m, 0., 25., 1.; pitzer_scratch=scratch) == last(salt_out)
    @test out == salt_out[1:end-1]
    @test out[1] == out[3] == 0.
    println("PITZER_3M_NACL_AW_GAMMA=", (last(salt_out), gamma_pm))
    for dilute in (0., 1e-22, 1e-7)
        m = mix_m .* dilute
        val = pitzer_test_output(mix, m, 25., 1.)
        @test all(isfinite, val)
        @test abs(last(val) - 1) < 1e-7
        @test all(isfinite, ForwardDiff.jacobian(x -> pitzer_test_output(mix, x, 25., 1.), m))
    end
    origin = zeros(nspecies(mix))
    at_zero = ForwardDiff.jacobian(x -> pitzer_test_output(mix, x, 25., 1.), origin)
    @test at_zero[end, species_index(mix, "Na+")] ≈ -1 / 55.50837

    for (name, sys, m, tc, p) in (("NaCl", salt, salt_m, 25., 1.), ("mixed", mix, mix_m, 55., 175.))
        f(x) = pitzer_test_output(sys, x, tc, p)
        ad = ForwardDiff.jacobian(f, m)
        fd = thermo_central_jacobian(f, m, 1e-5)
        @test all(isfinite, ad)
        @test maximum(abs, ad - fd) < 1e-7
        pure_tp(x) = pitzer_test_output(sys, m .* one(x[1]), x[1], x[2])
        x = [tc, p == 1. ? 150. : p]
        ad_tp = ForwardDiff.jacobian(pure_tp, x)
        fd_tp = thermo_central_jacobian(pure_tp, x, [0.001, 0.01])
        @test all(isfinite, ad_tp)
        @test maximum(abs, ad_tp - fd_tp) < 1e-7
        println("PITZER_AD_ABS_MAX ", name, " m/T/P=",
                (maximum(abs, ad-fd), maximum(abs, ad_tp[:, 1]-fd_tp[:, 1]),
                 maximum(abs, ad_tp[:, 2]-fd_tp[:, 2])))
    end
end

@testset "Pitzer interactions and small-parameter limits" begin
    base = load_database(:pitzer)
    synthetic_pitzer(params) =
        Database(base.name, base.source_file, base.schema_version, true, base.species,
                 base.master_species, base.phases, base.redox_parents, params, base.named_expressions)
    n, c, a, h = "CO2", "Ca+2", "Cl-", "H+"
    lambda, zeta, psi, theta = 0.13, 0.042, -0.077, 0.11
    params = [
        PitzerParamRecord("lambda", [n,n], [lambda]),
        PitzerParamRecord("zeta", [n,c,a], [zeta]),
        PitzerParamRecord("psi", [c,h,a], [psi]),
        PitzerParamRecord("theta", [c,h], [theta]),
    ]
    reference = compile_system(synthetic_pitzer(PitzerParamRecord[]); elements=["Ca","Cl","C"])
    full = compile_system(synthetic_pitzer(params); elements=["Ca","Cl","C"])
    mn, mc, ma, mh = 0.5, 0.2, 0.5, 0.1
    m = pitzer_inputs(full, (n=>mn, c=>mc, a=>ma, h=>mh))
    actual = pitzer_test_output(full, m, 25., 1.)
    ideal_terms = pitzer_test_output(reference, m, 25., 1.)
    delta = (actual - ideal_terms) .* log(10.)
    @test delta[species_index(full,n)] ≈ 2lambda*mn + zeta*mc*ma
    @test delta[species_index(full,c)] ≈ zeta*mn*ma + psi*mh*ma + 2theta*mh
    @test delta[species_index(full,a)] ≈ zeta*mn*mc + psi*mc*mh
    @test delta[species_index(full,h)] ≈ psi*mc*ma + 2theta*mc
    osmot = lambda*mn^2/2 + zeta*mn*mc*ma + psi*mc*mh*ma + theta*mc*mh
    @test log(actual[end]/ideal_terms[end]) ≈ -2osmot/55.50837
    @test GeoChem._pitzer_alpha(:b1, 2., -2.) == 1.4
    @test GeoChem._pitzer_alpha(:b1, 4., -2.) == 2.
    @test GeoChem._pitzer_alpha(:b2, 2., -1.) == GeoChem._pitzer_alpha(:b2, 2., -2.) == 12.
    @test GeoChem._pitzer_alpha(:b2, 3., -2.) == GeoChem._pitzer_alpha(:b2, 4., -2.) == 50.
    @test GeoChem._pitzer_g_gp(0.) == (1., 0.)
    @test ForwardDiff.derivative(y -> first(GeoChem._pitzer_g_gp(y)), 0.) ≈ -2/3
    for x in (1e-9, prevfloat(0.125), nextfloat(0.125), 2.)
        g, gp = GeoChem._pitzer_g_gp(x)
        @test gp ≈ (x/2) * ForwardDiff.derivative(y -> first(GeoChem._pitzer_g_gp(y)), x)
        @test g + gp ≈ exp(-x)
    end
end

function phase2_activity_allocations(sys, gamma, salt, output, m, scratch, tc, p, I=0.23)
    dh = debye_huckel_params(tc, p)
    calc_standard_activity!(gamma, sys, I, dh.A, dh.B)
    calc_pitzer_activity!(output, salt, m, tc, p, scratch)
    standard = @allocated calc_standard_activity!(gamma, sys, I, dh.A, dh.B)
    pitzer = @allocated calc_pitzer_activity!(output, salt, m, tc, p, scratch)
    return standard, pitzer
end

@testset "Zero-allocation in-place activity paths" begin
    sys = thermo_test_system()
    pitzer = compile_system(load_database(:pitzer); elements=["Ca", "Na", "Cl", "S(6)", "C"])
    m = pitzer_inputs(pitzer, ("Ca+2"=>0.4, "Na+"=>1.1, "Cl-"=>1.4, "SO4-2"=>0.25, "CO2"=>0.07))
    bytes = phase2_activity_allocations(sys, zeros(nspecies(sys)), pitzer, similar(m), m,
                                        PitzerScratch(pitzer), 55., 175.)
    @test bytes == (0, 0)
    println("ACTIVITY_ALLOC_BYTES=", bytes)
end

function llnl_test_gamma(sys, inputs)
    I, tc = inputs
    out = zeros(eltype(inputs), nspecies(sys))
    calc_activity!(out, sys, out, I, tc, 1.)
    return out
end

@testset "LLNL B-dot activity, temperature AD, and workspace" begin
    sys = compile_system(load_database(:llnl); elements=["Na","Cl","Ca","C(4)"])
    sodium, co2 = species_index(sys, "Na+"), species_index(sys, "CO2")
    I = 0.64
    for (tc, A, B, bdot) in ((25., 0.5114, 0.3288, 0.041),
                              (75., 0.566375, 0.3374125, 0.044625))
        out = llnl_test_gamma(sys, [I,tc])
        want_na = -A*sqrt(I)/(1+4*B*sqrt(I)) + bdot*I
        K = tc + 273.15
        want_co2 = ((-1.0312 + 0.0012806*K + 255.9/K)*I - (0.4445 - 0.001606*K)*I/(1+I))/log(10)
        @test out[sodium] ≈ want_na atol=1e-13
        @test out[co2] ≈ want_co2 atol=1e-13
    end
    fd = (llnl_test_gamma(sys,[I+1e-5,75.]) - llnl_test_gamma(sys,[I-1e-5,75.])) / 2e-5
    fdt = (llnl_test_gamma(sys,[I,75.1]) - llnl_test_gamma(sys,[I,74.9])) / 0.2
    J = ForwardDiff.jacobian(u -> llnl_test_gamma(sys,u), [I,75.])
    @test maximum(abs, J[:,1]-fd) < 1e-8
    @test maximum(abs, J[:,2]-fdt) < 1e-8
    # At the 25 °C node use a forward difference on the upper interpolation segment.
    h = 0.01
    f(t) = llnl_test_gamma(sys,[I,t])
    upper_fd = (-3f(25.) + 4f(25. + h) - f(25. + 2h))/(2h)
    upper_ad = ForwardDiff.jacobian(u -> llnl_test_gamma(sys,u), [I,25.])
    @test maximum(abs, upper_ad[:,2]-upper_fd) < 1e-8
end
@testset "MacInnes activities, AD, and zero allocation for chloride-free Pitzer" begin
    db = load_database(:pitzer)
    sys = compile_system(db; elements=["Na", "S(6)"])
    control = compile_system(db; elements=["Na", "Cl", "S(6)"])
    @test species_index(sys, "Cl-") === nothing && sys.chloride_index == 0
    @test all(p -> all(i -> 1 <= i <= nspecies(sys), p.species), sys.pitzer_params)
    function obs(sys, u, p)
        T = eltype(u)
        m = zeros(T, nspecies(sys))
        m[species_index(sys,"Na+")] = 2u[1]
        m[species_index(sys,"SO4-2")] = u[1]
        state = pitzer_test_output(sys,m,u[2],p)
        return [state[species_index(sys,"Na+")], state[species_index(sys,"SO4-2")], last(state)]
    end
    for (tc,p) in ((25.,1.), (150.,20.))
        u = [0.5,tc]
        @test obs(sys,u,p) ≈ obs(control,u,p) atol=1e-13 rtol=0
        ad = ForwardDiff.jacobian(x -> obs(sys,x,p),u)
        @test ad ≈ ForwardDiff.jacobian(x -> obs(control,x,p),u) atol=1e-12 rtol=0
        @test maximum(abs, ad-thermo_central_jacobian(x -> obs(sys,x,p),u,[1e-5,1e-3])) < 1e-8
    end
    normal = thermo_test_system()
    m = pitzer_inputs(sys, ("Na+"=>1., "SO4-2"=>0.5))
    for (t,p,I) in ((150.,20.,1.5), (ForwardDiff.Dual(150.,.3), ForwardDiff.Dual(20.,.2), ForwardDiff.Dual(1.5,.4)))
        T=typeof(t)
        bytes=phase2_activity_allocations(normal, zeros(T,nspecies(normal)),sys,zeros(T,nspecies(sys)),
                                           T.(m),PitzerScratch(sys,T),t,p,I)
        println("FREEZE_NO_CHLORIDE_ACTIVITY ",T," standard/Pitzer=",bytes)
        @test bytes==(0,0)
    end
end
