@testset "Sensitivity parameter mapping and input checks" begin
    db = load_database(:phreeqc)
    sys = compile_system(db; elements=["Ca","S(6)"], phases=["Gypsum"], redox_mode=:free)
    map = SensitivityParamMap(sys; include_Q_target=true, include_si_targets=true)
    @test param_index(map,:tc) == 1
    @test param_index(map,:patm) == 2
    @test param_index(map,:B_O) == 5
    @test param_index(map,:B_H2O) == 6
    @test param_index(map,:Q_target) == 7
    @test param_index(map,:si_Gypsum) == 8
    @test param_index(map,:unknown) === nothing
    failed = equilibrate(sys,ExtensiveProblem(sys; B_O=0.))
    sen = implicit_sensitivity(sys,failed)
    @test sen.certificate.status === :not_converged && !sen.certificate.smooth
    @test all(isnan,sen.dx_du) && all(isnan,sen.dmoles_du)
end

function compare_phase4a_derivatives(label,sys,res;
                                     include_Q_target=false, include_si_targets=false,
                                     pressure_sensitive=true)
    @test res.converged
    map = SensitivityParamMap(sys;include_Q_target,include_si_targets)
    work = SensitivityWorkspace(sys,res.layout,map)
    sen = implicit_sensitivity(sys,res;ws=work,include_Q_target,include_si_targets)
    @test sen.certificate.smooth
    identified = res.pe_status === :identified
    analytic = phase4a_sensitivity_matrix(sen;report_pe=identified)
    reference = phase4a_high_precision_difference(sys,res,map)
    errors = maximum(abs.(analytic - reference);dims=1)
    largest = maximum(errors)
    @test all(isfinite,analytic)
    @test largest < 1e-6
    if pressure_sensitive
        @test maximum(abs,analytic[:,2]) > 1e-9
    else
        @test all(iszero,analytic[:,2]) && all(iszero,reference[:,2])
    end
    if identified
        @test maximum(abs,sen.dpe_du-reference[5,:]) < 1e-6
    end
    println("SENSITIVITY_FD ",label," max=",largest," per_parameter=",vec(errors))
    return sen
end

@testset "Total derivatives of multiphase and Pitzer observables" begin
    for (name, label) in (("01",:gypsum),("10",:calcite))
        sys,res = phase4a_mineral_case(label)
        sen = compare_phase4a_derivatives(name,sys,res)
        @test sen.certificate.status === :reduced_smooth && sen.certificate.redox_degraded
        @test all(isnan,sen.dpe_du) && all(iszero,sen.dx_du[res.layout.mh,:])
        @test abs(sen.dW_du[param_index(sen.param_map,:patm)]) > 1e-10
        result = coupled_extensive_sensitivities(sen)
        @test result.dmoles_du === sen.dmoles_du && result.certificate === sen.certificate
        if label === :calcite
            optional = compare_phase4a_derivatives("10 optional Q/SI",sys,res;
                                                   include_Q_target=true,include_si_targets=true)
            j = param_index(optional.param_map,Symbol("si_CO2(g)"))
            @test abs(optional.dphase_si_du[phase_index(sys,"CO2(g)"),j]) > 0.99
        end
    end
    for (label,mixed) in (("Pitzer NaCl",false),("Pitzer mix",true))
        sys,res = phase4a_brine_case(mixed)
        sen = compare_phase4a_derivatives(label,sys,res)
        @test sen.certificate.status === :smooth && !sen.certificate.redox_degraded
        @test all(iszero,sen.dpe_du)
    end
end

@testset "Free pe certification across an Fe dilution series" begin
    sys = phase4a_iron_system()
    res = phase4a_iron_case(sys,1e-3)
    sen = compare_phase4a_derivatives("Fe",sys,res)
    @test res.pe_status === :identified && sen.certificate.status === :smooth
    @test !sen.certificate.redox_degraded && all(isfinite,sen.dpe_du)
    @test abs(sen.dpe_du[param_index(sen.param_map,:B_H2O)]) > 1.0
    states = Symbol[]
    for power in 2:12
        molality = 10.0^-power
        solution = phase4a_iron_case(sys,molality)
        certified = implicit_sensitivity(sys,solution)
        @test solution.converged && certified.certificate.smooth
        @test all(isfinite,certified.dW_du)
        push!(states,solution.pe_status)
        if solution.pe_status === :identified
            @test certified.certificate.status === :smooth
        else
            @test certified.certificate.status === :reduced_smooth && all(isnan,certified.dpe_du)
        end
        println("FE_DILUTION ",molality," ",solution.pe_status," ",certified.certificate.status,
                " ",something(solution.pe_final,NaN)," ",solution.pe_err_bound)
    end
    @test first(states) === :identified && last(states) === :unresolved
    first_unresolved = findfirst(==(:unresolved),states)
    @test first_unresolved !== nothing && all(==(:unresolved),states[first_unresolved:end])

    salt = compile_system(load_database(:phreeqc);elements=["Na","Cl"],redox_mode=:free)
    seed = speciate(salt,Dict("Na"=>.1,"Cl"=>.1);tc=25.,patm=50.)
    water = equilibrate(salt,add_reaction(seed,salt,Dict{String,Float64}());x0=seed.x)
    salt_sen = compare_phase4a_derivatives("NaCl unresolved",salt,water)
    @test salt_sen.certificate.status === :reduced_smooth && all(isnan,salt_sen.dpe_du)
end

@testset "Gypsum depletion boundary and one-sided analytical derivatives" begin
    sys = compile_system(load_database(:phreeqc);elements=["Ca","S(6)"],phases=["Gypsum"],redox_mode=:free)
    base = speciate(sys,Dict{String,Float64}();pe=4.)
    function fully_dissolved(c)
        p = add_reaction(base,sys,"CaSO4:2H2O"=>c)
        r = equilibrate(sys,p)
        r.converged || error("Aqueous-only solve failed while locating the depletion boundary")
        return r
    end
    low, high = 0.015,0.0165
    @test only(fully_dissolved(low).phase_si) < 0 < only(fully_dissolved(high).phase_si)
    for _ in 1:38
        mid = (low+high)/2
        if only(fully_dissolved(mid).phase_si) > 0
            high = mid
        else
            low = mid
        end
    end
    critical = (low+high)/2
    println("GYPSUM_CRITICAL=",critical)
    for (c,classification) in ((0.005,:inactive),(0.015,:inactive),(critical-1e-9,:degenerate_boundary),
         (critical,:degenerate_boundary),(critical+1e-9,:degenerate_boundary),(0.0165,:active),(0.05,:active))
        prob = with_phases(base,sys,Dict("Gypsum"=>(0.,c)))
        initial = fully_dissolved(min(c,critical)).x
        r = equilibrate(sys,prob;x0=initial)
        @test r.converged
        sen = implicit_sensitivity(sys,r)
        cert = sen.certificate
        @test only(cert.phase_status) === classification
        expected = classification === :inactive ? 0.036032 : 0.0
        vector = [0.,0.,1.,1.,6.,-8.]
        dW = sum(sen.dW_du .* vector)
        if classification === :degenerate_boundary
            @test cert.status === :degenerate_boundary && !cert.smooth && all(isnan,sen.dx_du)
        else
            @test cert.smooth && abs(dW-expected) < 1e-7
        end
        println("GYPSUM_SCAN ",c," ",only(r.phase_moles)," ",only(cert.phase_margins)," ",classification,
                " ",cert.status," ",dW)
    end
end

function phase4a_implicit_alloc(sys,res,work)
    implicit_sensitivity(sys,res;ws=work)
    return @allocated implicit_sensitivity(sys,res;ws=work)
end

@testset "Preallocation, failure states, and differentiation cost" begin
    sys,res = phase4a_mineral_case(:calcite)
    map = SensitivityParamMap(sys)
    work = SensitivityWorkspace(sys,res.layout,map)
    sen = implicit_sensitivity(sys,res;ws=work)
    first_copy = copy(sen.dmoles_du)
    @test implicit_sensitivity(sys,res;ws=work).dmoles_du == first_copy
    @test sen.dmoles_du == first_copy
    @test implicit_sensitivity(sys,res;cond_tol=0.9).certificate.status === :ill_conditioned
    other = compile_system(load_database(:phreeqc);elements=["Ca","C"],phases=["Calcite","CO2(g)"],redox_mode=:free)
    @test_throws ArgumentError SensitivityWorkspace(sys,res.layout,SensitivityParamMap(other))
    phase4a_finite_difference(sys,res,map;richardson=false)
    implicit_us = minimum([@elapsed(for _ in 1:40; implicit_sensitivity(sys,res;ws=work); end)
                           for _ in 1:3])/40*1e6
    finite_us = minimum([@elapsed(for _ in 1:3; phase4a_finite_difference(sys,res,map;richardson=false); end)
                         for _ in 1:3])/3*1e6
    bytes = phase4a_implicit_alloc(sys,res,work)
    @test bytes < 16_384
    @test implicit_us < finite_us
    println("SENSITIVITY_COST_TEST ",(implicit_us,finite_us,finite_us/implicit_us,bytes))
end


@testset "Total derivatives of extended-benchmark observables" begin
    ocean = Dict("Ca"=>0.01066148175579, "Mg"=>0.05508202893223, "Na"=>0.4854115747279,
        "K"=>0.01057874448261, "Cl"=>0.565730059461, "Si"=>7.383650095577e-5,
        "S(6)"=>0.0292643420337, "C(4)"=>0.002220603827042, "N(5)"=>4.847486213628e-6,
        "N(-3)"=>1.723597769525e-6, "Fe"=>3.711422713966e-8, "Mn"=>3.772831633966e-9,
        "U"=>1.43679345851e-8)
    llnl = compile_system(load_database(:llnl); elements=sort!(collect(keys(ocean))),
                          phases=["Calcite","Dolomite","Coffinite","Uraninite"])
    # Avoid the slope kink at the installed table's 25 °C node.
    sea = speciate(llnl,ocean;tc=75.,patm=50.,pH=8.22,pe=8.451)
    compare_phase4a_derivatives("LLNL seawater 75 °C",llnl,sea; pressure_sensitive=false)

    sys, prob = ext_pyrite_problem(0.05)
    at_one = equilibrate(sys,prob)
    # Center pressure differences away from the 1 atm thermodynamic branch point.
    pyrite = equilibrate(sys,with_tp(prob,sys;tc=25.,patm=50.);x0=at_one.x)
    @test pyrite.pe_status === :identified
    compare_phase4a_derivatives("Pyrite 50 mmol / 50 atm",sys,pyrite)

    co2 = compile_system(load_database(:phreeqc); elements=["C(4)"],
                         phases=["CO2(g)"], redox_mode=:nonredox)
    base = speciate(co2,Dict{String,Float64}(); tc=25.,patm=500.)
    high = equilibrate(co2,with_phases(base,co2,Dict("CO2(g)"=>(log10(500.),10.))))
    compare_phase4a_derivatives("CO₂ 500 atm",co2,high)
end
@testset "Physically infeasible water activity prevents certification" begin
    sys=compile_system(load_database(:phreeqc);elements=["Na","Cl"])
    r=speciate(sys,Dict("Na"=>.01,"Cl"=>.01))
    coordinates=copy(r.x)
    coordinates[r.layout.ah2o]=log10(1.05)
    step=(;x=coordinates,success=true,infeasible=false,iterations=0,norm=0.,reason="")
    corrupt=GeoChem._make_result(sys,r.problem,r.layout,step,r.pe_status)
    @test corrupt.converged && corrupt.water_activity ≈ 1.05
    sen=implicit_sensitivity(sys,corrupt)
    @test sen.certificate.status === :not_converged && !sen.certificate.smooth
    @test all(isnan,sen.dx_du) && all(isnan,sen.dmoles_du)
    ws=EquilibriumWorkspace(sys)
    @test !GeoChem._physical_check(zeros(length(coordinates)),coordinates,r.problem,r.layout,ws)
end
