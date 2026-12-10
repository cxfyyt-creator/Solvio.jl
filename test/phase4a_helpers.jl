using GeoChem
using LinearAlgebra

function phase4a_mineral_case(label)
    db = load_database(:phreeqc)
    elements, phases, specifications = if label === :gypsum
        ["Ca","S(6)"], ["Gypsum","Anhydrite"], Dict("Gypsum"=>(0.,1.),"Anhydrite"=>(0.,1.))
    else
        ["Ca","C"], ["Calcite","CO2(g)"], Dict("Calcite"=>(0.,10.),"CO2(g)"=>(-1.5,10.))
    end
    sys = compile_system(db; elements, phases, redox_mode=:free)
    seed = speciate(sys,Dict{String,Float64}();tc=25.,patm=50.,pe=4.)
    return sys, equilibrate(sys,with_phases(seed,sys,specifications))
end

function phase4a_brine_case(mixed)
    db = load_database(:pitzer)
    elements, totals = mixed ?
        (["Ca","Na","Cl","S(6)"],Dict("Ca"=>.4,"Na"=>1.1,"Cl"=>1.4,"S(6)"=>.25)) :
        (["Na","Cl"],Dict("Na"=>3.,"Cl"=>3.))
    sys = compile_system(db;elements)
    seed = speciate(sys,totals;tc=25.,patm=50.)
    prob = add_reaction(seed,sys,Dict{String,Float64}())
    return sys, equilibrate(sys,prob; x0=seed.x)
end

function phase4a_iron_system()
    return compile_system(load_database(:phreeqc);
                          elements=["Fe(2)","Fe(3)","Cl"],redox_mode=:free)
end

function phase4a_iron_case(sys, strength)
    seed = speciate(sys,Dict("Fe(2)"=>strength/2,"Fe(3)"=>strength/2,"Cl"=>2.5strength);
                    pH=5.,pe=4.,tc=25.,patm=50.)
    prob = add_reaction(seed,sys,Dict{String,Float64}())
    return equilibrate(sys,prob;x0=seed.x)
end

function phase4a_observations(result; report_pe=false)
    scalar = [result.mass_water,result.pH,result.ionic_strength,result.water_activity]
    report_pe && push!(scalar,something(result.pe_final))
    phases = [result.problem.phase_active_mask[i] ? result.x[result.layout.pp[i]] : 0.
              for i in 1:nphases(result.system)]
    return vcat(scalar,result.molality,result.moles,phases,result.phase_si)
end

function phase4a_sensitivity_matrix(sen; report_pe=false)
    scalar = [sen.dW_du,sen.dpH_du,sen.dI_du,sen.daw_du]
    report_pe && push!(scalar,sen.dpe_du)
    return vcat((transpose(v) for v in scalar)...,sen.dmolality_du,sen.dmoles_du,
                sen.dphase_moles_du,sen.dphase_si_du)
end

function phase4a_perturbation(sys, p, map, u)
    Q = map.Q_target == 0 ? p.Q_target : u[map.Q_target]
    targets = map.include_si_targets ? u[map.si_targets] : p.si_inputs
    return GeoChem._rebuild_problem(sys,p;tc=u[1],patm=u[2],b_elements=u[map.b_elements],
                                    B_O=u[map.B_O],B_H2O=u[map.B_H2O],
                                    Q_target=Q,si_targets=targets)
end

function phase4a_fd_steps(u,map)
    steps = [max(abs(v)*2e-4,1e-7) for v in u]
    steps[1],steps[2] = 0.01,0.02
    steps[map.B_O] = .002
    for i in map.si_targets
        steps[i] = 0.0002
    end
    return steps
end

# Use Richardson extrapolation with two central-difference step sizes to cancel O(h²) error. Each perturbation must converge on the same physical branch.
function phase4a_finite_difference(sys,res,map; richardson=true, steps=nothing)
    u = GeoChem._pack_sensitivity_parameters!(zeros(length(map)),res.problem,map)
    h = steps === nothing ? phase4a_fd_steps(u,map) : steps
    report_pe = res.pe_status === :identified
    y0 = phase4a_observations(res;report_pe)
    output = zeros(length(y0),length(u))
    solver = LMANCPSolver(tol=5e-14)
    function y(j,delta)
        v = copy(u)
        v[j] += delta
        problem = phase4a_perturbation(sys,res.problem,map,v)
        if res.pe_status === :unresolved
            # Compare the certified reduced model, whose frozen gauge is fixed.
            # An independent H−2O perturbation may identify pe in the full model.
            problem = GeoChem._rebuild_problem(sys,problem; freeze_pe=true,
                                               pe_prescribed=-res.x[res.layout.mh])
        end
        candidate = equilibrate(sys,problem;x0=res.x,solver)
        candidate.converged || error("Solve failed after perturbing parameter $(map.names[j]): $(candidate.infeasible_reason)")
        candidate.pe_status == res.pe_status || error("Finite difference crossed a pe certification boundary")
        candidate.phase_status == res.phase_status || error("Finite difference crossed a phase boundary")
        return phase4a_observations(candidate;report_pe)
    end
    for j in eachindex(u)
        large = (y(j,h[j]) - y(j,-h[j])) / (2h[j])
        output[:,j] .= if richardson
            fine = (y(j,h[j]/2) - y(j,-h[j]/2)) / h[j]
            (4fine-large)/3
        else
            large
        end
    end
    return output
end

function phase4a_batch_problems(n)
    db = load_database(:phreeqc)
    sys = compile_system(db;elements=["Ca","S(6)","C"],phases=["Gypsum","Anhydrite","Calcite"])
    seed = speciate(sys,Dict("Ca"=>.0002,"S(6)"=>.0001,"C"=>.0002);pH=6.8)
    problems = Vector{ExtensiveProblem{Float64}}(undef,n)
    for i in 1:n
        f = mod(37i,997)/996
        g = mod(137i,991)/990
        low = mod(i,3) == 0
        competition = mod(i,3) == 2
        aq = add_reaction(seed,sys,"CaSO4"=>(.001+.003f))
        aq = add_reaction(aq,sys,"CO2"=>(.00005+.0002g))
        phases = Dict("Gypsum"=>(0.,low ? 0. : .022+.018g),
                      "Anhydrite"=>(0.,competition ? .018+.012f : 0.),
                      "Calcite"=>(0.,low ? 0. : .0001+.0003f))
        problem = with_phases(aq,sys,phases)
        problems[i] = with_tp(problem,sys;tc=10+80f,patm=1+99g)
    end
    return sys,problems
end

# Audit the tangent at the returned point with high-precision central differences. In unbuffered water,
# perturbing a single cation or anion inventory can give pH derivatives of O(1e6). Hold the small residual
# defect fixed at the returned point to avoid shifting the reference equilibrium through rounding. The local reference solver uses only finite-difference Jacobians.
function phase4a_high_precision_difference(sys,res,map)
    return setprecision(BigFloat,256) do
        n = length(res.x)
        u = GeoChem._pack_sensitivity_parameters!(zeros(BigFloat,length(map)),res.problem,map)
        source = BigFloat.(res.x)
        base = phase4a_perturbation(sys,res.problem,map,u)
        work = EquilibriumWorkspace(sys,BigFloat)
        f(x,p) = residual!(zeros(BigFloat,n),x,p,sys,res.layout,work)
        anchor = f(source,base)
        maximum(abs,anchor) < big"1e-10" || error("Central residual is too large for high-precision finite differences")
        jacobian = zeros(BigFloat,n,n)
        step_x = big"1e-24"
        for j in 1:n
            lo, hi = copy(source), copy(source)
            lo[j] -= step_x
            hi[j] += step_x
            jacobian[:,j] .= (f(hi,base)-f(lo,base))/(2step_x)
        end
        factor = lu(jacobian)
        report_pe = res.pe_status === :identified
        function observations(j,delta)
            v = copy(u)
            v[j] += delta
            p = phase4a_perturbation(sys,res.problem,map,v)
            x = copy(source)
            for _ in 1:16
                r = f(x,p)-anchor
                if maximum(abs,r) < big"1e-60"
                    state = evaluate_state!(work,x,p,sys,res.layout)
                    out = [state.water,-x[res.layout.cb],state.strength,state.aw]
                    report_pe && push!(out,-x[res.layout.mh])
                    phases = [p.phase_active_mask[k] ? x[res.layout.pp[k]] : BigFloat(0)
                              for k in 1:nphases(sys)]
                    return vcat(out,work.molality,state.water .* work.molality,phases,work.phase_si)
                end
                x -= factor \ r
            end
            error("Local equilibrium solve failed for high-precision central differences")
        end
        result = zeros(length(phase4a_observations(res;report_pe)),length(map))
        h = big"1e-17"
        for j in eachindex(u)
            result[:,j] .= (observations(j,h)-observations(j,-h))/(2h)
        end
        return result
    end
end
