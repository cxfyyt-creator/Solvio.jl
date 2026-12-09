# Re-execute failed solves with observers on a renamed, in-memory copy of
# the committed solver methods. The ordinary benchmark calls remain untouched.
const AUDIT_TRACES=Dict{String,Any}()
const AUDIT_EVENTS=Any[]
const TRACE_READY=Ref(false)

function install_trace()
    TRACE_READY[] && return
    source=read(joinpath(@__DIR__,"..","..","src","solver.jl"),String)
    function extract(first_marker,last_marker)
        tail=split(source,first_marker;limit=2)[2]
        return first_marker*split(tail,last_marker;limit=2)[1]
    end
    lines=extract("function _line_search!(", "function _with_thermo_cache")
    lines=replace(lines,"function _line_search!("=>"function _ext2_trace_linesearch!(",
        "for _ in 1:30"=>"for backtrack in 1:30",
        "                return true"=>"""
                Main.audit_linesearch(step, backtrack-1, value)
                return true""",
        "    return false"=>"""
    Main.audit_linesearch(nothing, 30, nothing)
    return false""")
    first_newton=occursin("function _newton_attempt(",source) ? "function _newton_attempt(" : "function _newton("
    newton=extract(first_newton, "function _pe_error_bound")
    newton=replace(newton,"_newton_attempt("=>"_ext2_trace_attempt(",
        "function _newton("=>"function _ext2_trace_newton(",
        "_line_search!("=>"_ext2_trace_linesearch!(",
        "    residual!(r, x, prob, sys, layout, ws)\n    norm_r = Inf"=>"""
    residual!(r, x, prob, sys, layout, ws)
    Main.audit_newton_start(x,layout)
    norm_r = Inf""",
        "        norm_r = maximum(abs, rhs)"=>"""
        norm_r = maximum(abs, rhs)
        Main.audit_iteration(iteration,x,r,prob,sys,layout,ws,norm_r)""")
    eq=extract("function equilibrate(solver::LMANCPSolver", "function _pool_index")
    eq=replace(eq,"function equilibrate("=>"function _ext2_trace_equilibrate(",
        "_newton("=>"_ext2_trace_newton(")
    Base.include_string(GeoChem,lines*newton*eq,"ext2_in_memory_trace.jl")
    TRACE_READY[]=true
end

audit_newton_start(x,l)=push!(AUDIT_EVENTS,(kind="start",freeze_pe=l.mh!=0 && l.fixed[l.mh],
                                            coordinates=safe.(x)))
audit_linesearch(step,backtracks,merit)=push!(AUDIT_EVENTS,(kind="line_search",step,backtracks,merit=something(merit,0.)==Inf ? nothing : merit))

function audit_iteration(iteration,x,r,prob,sys,layout,ws,norm)
    active=[sys.phase_names[j] for (j,k) in enumerate(layout.pp) if prob.phase_active_mask[j] && x[k]>1e-8]
    push!(AUDIT_EVENTS,(kind="iteration",iteration,residual=safe(norm),
                        unscaled_residual=safe(maximum(abs,r)), mh=layout.mh==0 ? nothing : safe(r[layout.mh]),
                        active, phase_amounts=safe.(x[layout.pp]), phase_SI=safe.(ws.phase_si),
                        pe=layout.mh==0 ? nothing : safe(-x[layout.mh])))
end

function trace_failure(id,step,mode,sys,p,x0)
    key=join((id,step,mode),"/")
    empty!(AUDIT_EVENTS)
    try
        install_trace()
        r=Base.invokelatest(() -> getfield(GeoChem,:_ext2_trace_equilibrate)(LMANCPSolver(),sys,p;x0))
        AUDIT_TRACES[key]=(converged=r.converged,iterations=r.iterations,residual=safe(r.max_scaled_residual),
                          reason=r.infeasible_reason,events=copy(AUDIT_EVENTS))
    catch err
        AUDIT_TRACES[key]=(exception=sprint(showerror,err,catch_backtrace()),events=copy(AUDIT_EVENTS))
    end
end
