using GeoChem
using LinearAlgebra
include(joinpath(@__DIR__, "..", "redox_cases.jl"))

function diagnose_context(x, sys, prob, layout, ws, r, J, A, iteration)
    state = evaluate_state!(ws, x, prob, sys, layout)
    raw = ws.log10_a .- ws.log10_gamma
    high = [(sys.species_names[i], raw[i]) for i in sys.solutes if raw[i] >= 50]
    largest = argmax(raw[sys.solutes])
    i = sys.solutes[largest]
    joint = CoordinateLayout(sys, prob; freeze_pe=false)
    r_joint, J_joint, A_joint = similar(r), similar(J), similar(A)
    residual!(r_joint, x, prob, sys, joint, ws)
    f!, config = GeoChem._jacobian_workspace(sys, prob, joint, x, similar(r))
    GeoChem.ForwardDiff.jacobian!(J_joint, f!, similar(r), x, config, Val(false))
    GeoChem._balance_jacobian!(A_joint, ones(length(r)), ones(length(r)), J_joint)
    k = layout.mh
    println("iteration=",iteration," x=",x)
    println("  clamped_high=", high, " max_raw=", (sys.species_names[i],raw[i]),
            " W=",state.water," MH(old)=",r[k]," MH(joint)=",r_joint[k],
            " col∞(old/joint/scaled)=", (norm(J[:,k],Inf),norm(J_joint[:,k],Inf),norm(A_joint[:,k],Inf)),
            " phase_residual=",r_joint[layout.pp])
end

source = read(joinpath(@__DIR__, "..", "..", "src", "solver.jl"), String)
occursin("reference.success || continue", source) ||
    error("This trace must run with the pre-fix GeoChem v0.2 solver")
body = split(split(source, "function _newton(", limit=2)[2], "function _pe_error_bound", limit=2)[1]
body = replace(body, "        rhs = weights .* r" => """
        Main.diagnose_context(x, sys, prob, layout, ws, r, J, A, iteration)
        rhs = weights .* r
""")
Base.include_string(GeoChem, "function _trace_frozen(" * body)
for (name, make, dose) in (("Ext-02 step 1",ext_rain_problem,10.546),
                          ("Ext-03 0 mmol",ext_pyrite_problem,0.0),
                          ("Ext-03 50 mmol",ext_pyrite_problem,0.05))
    sys, prob = make(dose)
    layout = CoordinateLayout(sys, prob; freeze_pe=true)
    println("\n",name," species=",nspecies(sys)," pools=",sys.elements,
            " phases=",sys.phase_names," initial_phase_moles=",prob.phase_start)
    GeoChem._trace_frozen(sys, prob, layout, nothing, LMANCPSolver(max_iter=5))
end
