# Observational replay of the frozen 4B-1 FB implementation. No source is rewritten.
include("run_arena_4b1.jl")

const TRACE_ROOT = normpath(joinpath(@__DIR__,"..",".."))
const TRACE = NamedTuple[]
const SEARCH = NamedTuple[]
const ATTEMPT = Ref(0)
const DAMPING = Ref(0.0)
const ITER = Ref(0)

function equation(sys,l,i)
    i in l.mb && return "element/"*sys.elements[i]
    i in l.pp && return "phase/"*sys.phase_names[i-first(l.pp)+1]
    i in l.lg && return "gamma/"*sys.species_names[l.indices[i]]
    return string(l.kinds[i])
end

function trace_iter(sys,l,x,ws,J,r,weights,iteration)
    ITER[]=iteration
    raw=argmax(abs.(r))
    scaled=argmax(abs.(r).*weights)
    bad=findfirst(!isfinite,J)
    im=argmax(ws.log10_m)
    push!(TRACE,(;attempt=ATTEMPT[],iteration,norm=abs(r[scaled])*weights[scaled],
                 raw_eq=equation(sys,l,raw),raw=r[raw],scaled_eq=equation(sys,l,scaled),
                 I=x[l.mu],pH=-x[l.cb],pe=l.mh==0 ? NaN : -x[l.mh],aw=10.0^x[l.ah2o],
                 logm=ws.log10_m[im],species=sys.species_names[im],
                 bad=bad===nothing ? "" : equation(sys,l,bad[1])*":"*equation(sys,l,bad[2])))
end

function trace_trial(sys,l,dx,alpha,trial,ws,value,merit,reason)
    basis=zeros(length(dx))
    caps=map(eachindex(dx)) do i
        basis[i]=dx[i]
        cap=GeoChem._step_limit(basis,l)
        basis[i]=0.
        return cap
    end
    i=argmin(caps)
    push!(SEARCH,(;attempt=ATTEMPT[],iteration=ITER[],alpha,cap=caps[i],
                  limiting=equation(sys,l,i),direction=dx[i],damping=DAMPING[],
                  ratio=value/merit,reason,species_logm=maximum(ws.log10_m;init=-Inf)))
end

function install_diagnostic()
    source=read(pipeline(Cmd(["git","-C",TRACE_ROOT,"-c","safe.directory="*replace(TRACE_ROOT,'\\'=>'/'),
                              "show","fe2d6cac:src/solver.jl"])),String)
    extract(a,b) = a*split(split(source,a;limit=2)[2],b;limit=2)[1]
    ls=extract("function _line_search!(", "function _with_thermo_cache")
    ls=replace(ls,"function _line_search!("=>"function _diag4b_linesearch!(",
        "            if finite_state && isfinite(value) && value < merit*(1 - 1e-4*step)"=>"""
            accepted = finite_state && isfinite(value) && value < merit*(1 - 1e-4*step)
            why = !finite_state ? :logm : !isfinite(value) ? :nonfinite : accepted ? :accepted : :armijo
            Main.trace_trial(sys,layout,dx,step,trial,ws,value,merit,why)
            if accepted""",
        "        end\n        step *= 0.5"=>"""
        else
            why = _valid_coordinates(trial,layout) ? :water_activity : :coordinate
            Main.trace_trial(sys,layout,dx,step,trial,ws,Inf,merit,why)
        end
        step *= 0.5""")
    nw=extract("function _newton_attempt(", "function _pe_error_bound")
    nw=replace(nw,"_newton_attempt("=>"_diag4b_attempt(","function _newton("=>"function _diag4b_newton(",
        "_line_search!("=>"_diag4b_linesearch!(",
        "    cache = _constant_logk"=>"""
    Main.ATTEMPT[] += 1
    cache = _constant_logk""",
        "        all(isfinite, J) || return"=>"""
        if !all(isfinite, J)
            Main.trace_iter(sys,layout,x,ws,J,r,weights,iteration)
        end
        all(isfinite, J) || return""",
        "        norm_r = maximum(abs, rhs)"=>"""
        norm_r = maximum(abs, rhs)
        Main.trace_iter(sys,layout,x,ws,J,r,weights,iteration)""",
        "        jac = lu(A; check=false)"=>"""
        Main.DAMPING[] = 0.
        jac = lu(A; check=false)""",
        "            for damping in (1e-12,"=>"""
            for damping in (1e-12,""",
        "                dx = scales .* (augmented \\ target)"=>"""
                Main.DAMPING[] = damping
                dx = scales .* (augmented \\ target)""")
    Base.include_string(GeoChem,ls*nw,"4B-1-observational-replay.jl")
end

function run_diagnostics()
    BLAS.set_num_threads(1)
    install_diagnostic()
    official=vcat(first_batch(),second_batch())
    stress=seed_perturbations(official)
    for (points,key) in ((official,("ext10_60",4)),(official,("ext10_60",8)),(official,("ext10_25",4)),
                         (stress,("ext07a",9)),(stress,("ext07a",10)),(stress,("ext07b",13)),(stress,("ext07b",14)))
        p=only(r for r in points if case_key(r)==key)
        empty!(TRACE)
        empty!(SEARCH)
        ATTEMPT[]=0
        z=Base.invokelatest() do
            GeoChem._solve_equilibrium(LMANCPSolver(),p.system,p.problem,p.x0,EquilibriumWorkspace(p.system)) do sys,q,l,x,s,w,b
                GeoChem._diag4b_newton(sys,q,l,x,s,w;restart_budget=b)
            end
        end
        measured=equilibrate(p.system,p.problem;x0=p.x0)
        @assert isequal(z.x,measured.x) && z.converged==measured.converged && z.iterations==measured.iterations
        attempts=unique(r.attempt for r in TRACE if r.iteration==z.iterations &&
                        (isequal(r.norm,z.max_scaled_residual) || !isempty(r.bad)))
        kept=isempty(attempts) ? ATTEMPT[] : first(attempts)
        println(key," result=",z.converged," selected_attempt=",kept," attempts=",ATTEMPT[],
                " iterations=",z.iterations," norm=",z.max_scaled_residual," alpha=",z.last_step)
        for r in TRACE
            (r.attempt==kept && r.iteration in (0,1,5,10,20,40,80)) || continue
            searches=filter(t->t.attempt==r.attempt && t.iteration==r.iteration,SEARCH)
            accepted=findlast(t->t.reason===:accepted,searches)
            reasons=Dict(k=>count(t->t.reason===k,searches) for k in unique(t.reason for t in searches))
            println("  ",r," search=",reasons," accepted=",accepted===nothing ? nothing : searches[accepted])
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    run_diagnostics()
end
