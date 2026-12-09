function observables(r,x,p,ws;report_pe=false)
    sys,l=r.system,r.layout
    state=evaluate_state!(ws,x,p,sys,l)
    y=[state.water,-x[l.cb],state.strength,state.aw]
    report_pe && push!(y,-x[l.mh])
    phases=[p.phase_active_mask[k] ? x[l.pp[k]] : zero(eltype(x)) for k in 1:nphases(sys)]
    return vcat(y,ws.molality,state.water .* ws.molality,phases,ws.phase_si)
end

function sensitivity_matrix(s;report_pe=false)
    items=[s.dW_du,s.dpH_du,s.dI_du,s.daw_du]
    report_pe && push!(items,s.dpe_du)
    return vcat((transpose(v) for v in items)...,s.dmolality_du,s.dmoles_du,s.dphase_moles_du,s.dphase_si_du)
end

function sampled_fd(r,map,columns)
    setprecision(BigFloat,256) do
        sys,l=r.system,r.layout
        x=BigFloat.(r.x); n=length(x)
        u=GeoChem._pack_sensitivity_parameters!(zeros(BigFloat,length(map)),r.problem,map)
        work=EquilibriumWorkspace(sys,BigFloat)
        build(v)=GeoChem._rebuild_problem(sys,r.problem; tc=v[1],patm=v[2],b_elements=v[map.b_elements],
                                          B_O=v[map.B_O], B_H2O=v[map.B_H2O])
        f(x,p)=residual!(zeros(BigFloat,n),x,p,sys,l,work)
        p=build(u)
        defect=f(x,p)
        J=zeros(BigFloat,n,n)
        h=big"1e-23"
        for j in 1:n
            hi,lo=copy(x),copy(x)
            hi[j]+=h; lo[j]-=h
            J[:,j]=(f(hi,p)-f(lo,p))/(2h)
        end
        factor=lu(J)
        pe=r.pe_status===:identified
        function y(j,delta)
            v=copy(u); v[j]+=delta
            p_new=build(v); z=copy(x)
            for _ in 1:16
                residual=f(z,p_new)-defect
                if maximum(abs,residual)<big"1e-58"
                    return observables(r,z,p_new,work;report_pe=pe)
                end
                z-=factor\residual
            end
            error("high precision local finite-difference root did not converge")
        end
        step=big"1e-17"
        return hcat([Float64.((y(j,step)-y(j,-step))/(2step)) for j in columns]...)
    end
end

const TARGETS=Dict("ext06"=>("ext06",20,"cold"),"ext07a"=>("ext07a",9,"cold"),
                   "ext07b"=>("ext07b",15,"cold"),"ext08"=>("ext08",8,"cold"),
                   "ext09"=>("ext09",12,"warm"),"ext10"=>("ext10_60",8,"cold"))

function sample_sensitivities(cases,results)
    out=Dict{String,Any}()
    for (group,want) in TARGETS
        available=[k for (k,r) in results if k[1]==want[1] && r.converged]
        sort!(available;by=k->(abs(k[2]-want[2]),k[3]!=want[3],k[2]))
        tried=NamedTuple[]
        for k in available
            r=results[k]
            local s
            try
                s=implicit_sensitivity(r.system,r)
            catch err
                push!(tried,(point=k,status="exception",reason=sprint(showerror,err)))
                continue
            end
            cert=s.certificate
            p=r.problem
            info=(point=k,status=cert.status,tc=p.tc,patm=p.patm,pe_status=r.pe_status,cond_Fx=safe(cert.cond_Fx))
            push!(tried,info)
            cert.smooth || continue
            map=s.param_map
            columns=[map.B_O]
            if p.tc ∉ (0.,25.,60.,100.,150.,200.,250.,300.) || !r.system.llnl_mode
                0<p.tc<300 && pushfirst!(columns,1)
            end
            if 1<p.patm<1000
                push!(columns,2)
            end
            pe=r.pe_status===:identified
            try
                ref=sampled_fd(r,map,columns)
                calc=sensitivity_matrix(s;report_pe=pe)[:,columns]
                err=vec(maximum(abs.(calc-ref);dims=1))
                out[group]=(;requested=want,selected=k,certificate=cert.status,condition=safe(cert.cond_Fx),
                             tc=p.tc,patm=p.patm,pe_status=r.pe_status,
                             columns=String.(map.names[columns]),errors=err,max_abs_error=maximum(err),tried)
                break
            catch error
                push!(tried,(;info...,fd_error=sprint(showerror,error)))
            end
        end
        if !haskey(out,group)
            state=haskey(results,want) ? (; converged=results[want].converged,reason=results[want].infeasible_reason) : nothing
            out[group]=(; requested=want, selected=nothing, target_result=state, tried)
        end
    end
    return out
end
