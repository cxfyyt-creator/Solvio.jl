"""
    KineticSolver(; method=:bdf2, jacobian=:analytic, dt0=0.1, dt_min=1e-10, dt_max=1e8, rtol=1e-5, atol=1e-12, max_steps=100000, max_newton=14, adaptive=true)

Configure backward Euler (`:be`) or variable-step BDF2, analytical or finite-difference Jacobians, step sizes in seconds, and stock error tolerances.
"""
Base.@kwdef struct KineticSolver
    method::Symbol = :bdf2
    jacobian::Symbol = :analytic
    dt0::Float64 = 0.1
    dt_min::Float64 = 1e-10
    dt_max::Float64 = 1e8
    rtol::Float64 = 1e-5
    atol::Float64 = 1e-12
    max_steps::Int = 100000
    max_newton::Int = 14
    adaptive::Bool = true
end

"""Saved time points in seconds, a mineral-by-time matrix of stocks in moles, equilibrium snapshots, accepted step sizes, solver statistics, maximum inventory error, and one depletion time or `nothing` per mineral."""
struct KineticResult
    time::Vector{Float64}
    moles::Matrix{Float64}
    equilibria::Vector{EquilibriumResult}
    step_sizes::Vector{Float64}
    statistics::KineticStatistics
    max_balance_mol::Float64
    depletion_times::Vector{Union{Float64,Nothing}}
end

function _kinetic_balance(k,n,r)
    sys=k.base.system
    ns=r.phase_moles
    terms=vcat(sys.elem_matrix*r.moles+sys.phase_elem*ns,
        dot(sys.species_o,r.moles)+dot(sys.phase_o,ns),
        dot(sys.species_q,r.moles)+dot(sys.phase_q,ns),
        dot(sys.species_charge,r.moles))
    return maximum(abs,terms+k.stoichiometry*n-k.total_inventory)
end

function _bdf_history(s,n,previous,h,h_previous)
    if s.method===:bdf2 && previous!==nothing
        ratio=h/h_previous
        dropped=any(i->iszero(n[i]) && previous[i]>0,eachindex(n))
        if ratio <= 1+sqrt(2.) && !dropped
            return n+(ratio^2/(1+2ratio))*(n-previous),h*(1+ratio)/(1+2ratio),2
        end
    end
    return n,h,1
end

function _active_kinetic_residual(n,r,h,history,weight)
    candidate=history-h*r
    active=candidate.<=0
    residual=n-max.(candidate,0.)
    return residual,active,maximum(abs,residual./weight)
end

function _kinetic_step(k,s,start,prev,h,hprev,w)
    current=start.n
    history,gamma_h,order=_bdf_history(s,current,prev,h,hprev)
    n=copy(current)
    v=_kinetic_eval(k,n,_inventory(k,n),start.eq.x,w,true)
    weight=max.(1e-15,s.atol.+s.rtol.*abs.(current))
    for iteration in 0:s.max_newton
        residual,active,norm=_active_kinetic_residual(n,v.rates,gamma_h,history,weight)
        if norm<=0.02
            if any(i->active[i] && !iszero(n[i]),eachindex(n))
                n[active].=0.
                v=_kinetic_eval(k,n,_inventory(k,n),v.equilibrium.x,w,true)
                _,_,norm=_active_kinetic_residual(n,v.rates,gamma_h,history,weight)
            end
            norm<=0.02 && return (;n,eq=v.equilibrium,order)
        end
        iteration==s.max_newton && break
        J,_,_=_kinetic_jacobian(k,n,v,w,s.jacobian,true,false)
        all(isfinite,J) || throw(_KineticFailure("nonfinite implicit-step Jacobian"))
        matrix=Matrix(I,length(n),length(n))+gamma_h*J
        for i in eachindex(n)
            if active[i]
                matrix[i,:].=0.
                matrix[i,i]=1.
            end
        end
        factor=lu!(matrix;check=false)
        issuccess(factor) || throw(_KineticFailure("singular implicit-step Jacobian"))
        direction=factor \ (-residual)
        w.stats.newton_iterations+=1
        moved=false
        for j in 0:17
            alpha=exp2(-j)
            trial=max.(0.,n+alpha*direction)
            t=try
                _kinetic_eval(k,trial,_inventory(k,trial),v.equilibrium.x,w,true)
            catch err
                err isa _KineticFailure || rethrow()
                continue
            end
            _,_,merit=_active_kinetic_residual(trial,t.rates,gamma_h,history,weight)
            if merit<norm*(1-1e-4alpha)
                n,v=trial,t
                moved=true
                break
            end
        end
        moved || throw(_KineticFailure("implicit-step line search stalled"))
    end
    throw(_KineticFailure("implicit-step iteration limit"))
end

_crossed_inventory(before,after)=any(i->before[i]>0 && iszero(after[i]),eachindex(before))

function _locate_depletion(k,s,current,previous,h,hprev,w,result,t)
    lo,hi=0.,h
    tolerance=max(s.dt_min,4eps(t+h),h*min(s.rtol,1e-6))
    for _ in 1:24
        hi-lo<=tolerance && break
        mid=(lo+hi)/2
        candidate=try
            _kinetic_step(k,s,current,previous,mid,hprev,w)
        catch err
            err isa _KineticFailure || rethrow()
            # Keep the known physical upper bracket when a trial cannot solve.
            break
        end
        if _crossed_inventory(current.n,candidate.n)
            hi,result=mid,candidate
        else
            lo=mid
        end
    end
    return hi,result
end

function _integrator_options(s)
    s.method in (:be,:bdf2) && s.jacobian in (:analytic,:finite_difference) &&
        all(x->isfinite(x) && x>0,(s.dt_min,s.dt0,s.dt_max,s.rtol,s.atol)) &&
        s.dt_min<=s.dt0<=s.dt_max && s.max_steps>0 && s.max_newton>0 ||
        throw(ArgumentError("invalid kinetic integration options"))
end

"""Integrate a closed PEA cell over a time interval in seconds.

Each invocation owns its equilibrium and Newton scratch. Output includes both
endpoints and all requested saveat times, with no interpolation across exhaustion.
"""
function integrate_kinetics(k::KineticProblem,tspan;solver=KineticSolver(),saveat=(),x0=nothing)
    _integrator_options(solver)
    t0,tf=Float64.(tspan)
    isfinite(t0) && isfinite(tf) && t0<=tf || throw(ArgumentError("invalid kinetic time interval"))
    stops=sort!(unique(vcat(t0,Float64[saveat...],tf)))
    all(t->t0<=t<=tf,stops) || throw(ArgumentError("saveat outside kinetic interval"))
    s=solver
    w=_KineticWorkspace(k)
    n=copy(k.initial_moles)
    initial=_kinetic_eval(k,n,k.initial_inventory,x0,w,false)
    current=(;n,eq=initial.equilibrium)
    previous=nothing
    hprev=s.dt0
    hnext=s.dt0
    hsteps=Float64[]
    saved=[current.n]
    equilibria=[current.eq]
    events=Union{Float64,Nothing}[nothing for _ in n]
    max_balance=_kinetic_balance(k,current.n,current.eq)
    max_balance<1e-12 || throw(_KineticFailure("initial equilibrium does not close the kinetic inventory"))
    t=t0
    for stop in stops[2:end]
        while t<stop
            w.stats.accepted_steps+w.stats.rejected_steps < s.max_steps ||
                throw(_KineticFailure("kinetic step limit at t=$t"))
            h=min(hnext,stop-t)
            h>0 && t+h>t || throw(_KineticFailure("kinetic time step underflow at t=$t"))
            error_norm=0.
            failure=""
            result=try
                full=_kinetic_step(k,s,current,previous,h,hprev,w)
                if s.adaptive
                    left=_kinetic_step(k,s,current,previous,h/2,hprev,w)
                    right=_kinetic_step(k,s,left,current.n,h/2,h/2,w)
                    weight=s.atol.+s.rtol.*max.(abs.(full.n),abs.(right.n))
                    error_norm=maximum(abs,(full.n-right.n)./weight)
                end
                full
            catch err
                err isa _KineticFailure || rethrow()
                failure=err.msg
                nothing
            end
            if result===nothing || error_norm>1
                w.stats.rejected_steps+=1
                if h<=s.dt_min || h/2<eps(t+h)
                    why=result===nothing ? failure : "local error $error_norm"
                    throw(_KineticFailure("kinetic step failed at t=$t: "*why))
                end
                hnext=max(s.dt_min,h/2)
                continue
            end
            if _crossed_inventory(current.n,result.n)
                h,result=_locate_depletion(k,s,current,previous,h,hprev,w,result,t)
            end
            t=h==stop-t ? stop : t+h
            for i in eachindex(n)
                if current.n[i]>0 && iszero(result.n[i]) && events[i]===nothing
                    events[i]=t
                end
            end
            previous,current=current.n,result
            hprev=h
            push!(hsteps,h)
            w.stats.accepted_steps+=1
            max_balance=max(max_balance,_kinetic_balance(k,current.n,current.eq))
            max_balance<1e-12 || throw(_KineticFailure("kinetic inventory did not balance at t=$t"))
            if s.adaptive
                factor=clamp(0.85/max(error_norm,1e-12)^(1/(result.order+1)),0.5,1.8)
                hnext=clamp(h*factor,s.dt_min,s.dt_max)
            else
                hnext=s.dt0
            end
        end
        push!(saved,current.n)
        push!(equilibria,current.eq)
    end
    return KineticResult(stops,hcat(saved...),equilibria,hsteps,w.stats,max_balance,events)
end
