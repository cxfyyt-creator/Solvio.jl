using Solvio, ForwardDiff, LinearAlgebra, SHA, Statistics
include("cases.jl")

const INSTALL=get(ENV, "SOLVIO_PHREEQC_DIR", get(ENV,"GEOCHEM_PHREEQC_DIR",raw"C:\Program Files\USGS\phreeqc-3.8.6-17100-x64"))
const EXE=joinpath(INSTALL,"bin","ClrRelease","phreeqc.exe")
const DAT=joinpath(INSTALL,"database","phreeqc.dat")
const DEFAULT_OPTIONS=(dt0=.1,dt_min=1e-10,dt_max=2e7,rtol=2e-6,atol=1e-13)

function phreeqc_once(folder,deck)
    mkpath(folder)
    write(joinpath(folder,"input.pqi"),deck)
    cmd=Cmd(Cmd([EXE,"input.pqi","output.pqo",DAT]);dir=folder,windows_hide=true)
    capture=joinpath(folder,"console.txt")
    elapsed=@elapsed process=open(capture,"w") do out
        run(pipeline(ignorestatus(cmd),stdout=out,stderr=out))
    end
    console=read(capture,String)
    success(process) || error("PHREEQC failed: "*console)
    occursin("PHREEQC-3.8.6",console) || error("unexpected PHREEQC banner")
    path=joinpath(folder,"kinetics.sel")
    isfile(path) || error("PHREEQC did not write reference output: "*console)
    log=read(joinpath(folder,"output.pqo"),String)
    errors=filter(l->startswith(strip(l),"ERROR:"),split(log,'\n'))
    isempty(errors) || error(join(errors,"\n"))
    lines=filter(!isempty,strip.(readlines(path)))
    fields=strip.(split(first(lines),'\t'))
    rows=[Dict(zip(fields,strip.(split(l,'\t')))) for l in lines[2:end]]
    initial=only(filter(r->r["state"]=="i_soln",rows))
    accepted=filter(r->r["state"]=="react",rows)
    return (;initial,accepted,elapsed,bytes=read(path),console,
             warnings=count(l->startswith(strip(l),"WARNING:"),split(log,'\n')))
end

function phreeqc_reference(c,k,root)
    deck=reference_deck(c,k)
    data=phreeqc_once(joinpath(root,c.id,"original"),deck)
    replay=phreeqc_once(joinpath(root,c.id,"replay"),deck)
    data.bytes==replay.bytes || error("reference replay changed for $(c.id)")
    length(data.accepted)==length(c.times)-(c.redox ? 0 : 1) || error("reference time count mismatch for $(c.id)")
    times=c.redox ? c.times : c.times[2:end]
    for (r,t) in zip(data.accepted,times)
        isapprox(parse(Float64,r["clock_s"]),t;rtol=2e-12,atol=1e-12) ||
            error("PHREEQC time does not match $(c.id) at $t")
    end
    return (;data...,digest=bytes2hex(sha256(data.bytes)))
end

function kinetic_comparison(c,k,z,ph)
    rows=NamedTuple[]
    gs=k.base.system
    sulfur=zeros(nspecies(gs))
    if c.redox
        sv=compile_system(gs.database;elements=["S(6)","Fe","Na","Cl","C(4)","Ca"],redox_mode=:fixed)
        sidx=Solvio._pool_index(sv,"S(6)")
        for (i,name) in enumerate(gs.species_names)
            at=species_index(sv,name)
            at===nothing || (sulfur[i]=sv.elem_matrix[sidx,at])
        end
    end
    for (j,r) in enumerate(z.equilibria)
        ref=c.redox ? ph.accepted[j] : j==1 ? ph.initial : ph.accepted[j-1]
        val(name)=parse(Float64,ref[name])
        pe=r.pe_final
        ca=sum(r.molality.*view(gs.elem_matrix,Solvio._pool_index(gs,"Ca"),:))
        ca_ref=val("Ca")
        fe=0.
        sulfate=0.
        go=0.
        if c.redox
            fe=dot(view(gs.elem_matrix,Solvio._pool_index(gs,"Fe"),:),r.molality)
            sulfate=dot(sulfur,r.molality)
            go=r.phase_moles[phase_index(gs,"Goethite")]
        end
        for (i,m) in enumerate(c.minerals)
            n=z.moles[i,j]
            n_ref=j==1 && !c.redox ? m.stock : val("n$i")
            si=r.phase_si[k.phase_indices[i]]
            si_ref=val("si$i")
            push!(rows,(;case=c.id,time_s=z.time[j],mineral=m.phase,geo_pH=r.pH,ref_pH=val("pH"),
                 geo_pe=pe,ref_pe=c.redox ? val("pe") : nothing,geo_Ca=ca,ref_Ca=ca_ref,
                 geo_Fe=c.redox ? fe : nothing,ref_Fe=c.redox ? val("Fe") : nothing,
                 geo_SVI=c.redox ? sulfate : nothing,ref_SVI=c.redox ? val("sulfate") : nothing,
                 geo_goethite=c.redox ? go : nothing,ref_goethite=c.redox ? val("goethite") : nothing,
                 geo_n=n,ref_n=n_ref,geo_si=si,ref_si=si_ref> -99.98 ? si_ref : nothing,
                 abs_pH=abs(r.pH-val("pH")),abs_pe=c.redox && pe!==nothing ? abs(pe-val("pe")) : nothing,
                 abs_mol=abs(n-n_ref),abs_si=si_ref> -99.98 ? abs(si-si_ref) : nothing,
                 balance=Solvio._kinetic_balance(k,z.moles[:,j],r),pe_status=r.pe_status))
        end
    end
    return rows
end

function fpfield(v)
    v===nothing && return ""
    s=string(v)
    return occursin(r"[,\n\r\"]",s) ? "\""*replace(s,"\""=>"\"\"")*"\"" : s
end

function csv_write(path,rows)
    open(path,"w") do io
        println(io,join(keys(first(rows)),","))
        for row in rows
            println(io,join(fpfield.(values(row)),","))
        end
    end
end

function bigint_reference(k,n,result)
    return setprecision(BigFloat,256) do
        x0=BigFloat.(result.x)
        n0=BigFloat.(n)
        sys=k.base.system
        layout=result.layout
        ws=EquilibriumWorkspace(sys,BigFloat)
        initial_inventory=BigFloat.(k.initial_inventory)
        initial_stock=BigFloat.(k.initial_moles)
        stoichiometry=BigFloat.(k.stoichiometry)
        native_problem(n)=Solvio._inventory_problem(k,initial_inventory+stoichiometry*(initial_stock-n))
        r(x,p)=residual!(similar(x),x,p,sys,layout,ws)
        p0=native_problem(n0)
        anchor=r(x0,p0)
        function jac(x,p)
            J=zeros(BigFloat,length(x),length(x))
            coordinate_step=big"1e-22"
            for col in eachindex(x)
                hi,lo=copy(x),copy(x)
                hi[col]+=coordinate_step
                lo[col]-=coordinate_step
                J[:,col]=(r(hi,p)-r(lo,p))/(2coordinate_step)
            end
            return J
        end
        function local_rates(n)
            p=native_problem(n)
            x=copy(x0)
            for _ in 1:16
                residual=r(x,p)-anchor
                if maximum(abs,residual)<big"1e-57"
                    evaluate_state!(ws,x,p,sys,layout)
                    return [kinetic_rate(m.law,n[i],KineticState(sys,ws.log10_a,ws.molality,
                        ws.phase_si,nothing,k.phase_indices[i],false),p.tc,p.patm)
                        for (i,m) in enumerate(k.minerals)]
                end
                x-=jac(x,p)\residual
            end
            error("256-bit centered reference failed")
        end
        stock_step=big"1e-15"
        return Float64.(hcat((begin
            lo,hi=copy(n0),copy(n0)
            lo[i]-=stock_step
            hi[i]+=stock_step
            (local_rates(hi)-local_rates(lo))/(2stock_step)
        end for i in eachindex(n0))...))
    end
end

function compare_jacobians(c,k,z)
    j=findlast(i->all(>(1e-12),view(z.moles,:,i)),eachindex(z.time))
    j===nothing && error("K2 never reached a strictly positive stock for K5")
    n=z.moles[:,j]
    analytical=kinetic_rates_and_jacobian(k,n;x0=z.equilibria[j].x)
    numeric=kinetic_rates_and_jacobian(k,n;x0=z.equilibria[j].x,method=:finite_difference)
    reference=bigint_reference(k,n,analytical.equilibrium)
    max_error(a)=maximum(abs,a-reference)
    normalized(a)=maximum(abs.(a-reference)./max.(1e-12,abs.(reference)))
    d1,d2=analytical.dr_dn,numeric.dr_dn
    scale=maximum(abs,reference)
    @assert analytical.status===:smooth && scale>0
    @assert max_error(d1)<=1e-7scale
    @assert max_error(d2)<=3e-5scale
    study=NamedTuple[]
    for (name,maxerr,relative,status) in ((:analytic,max_error(d1),normalized(d1),analytical.status),
                  (:finite_difference,max_error(d2),normalized(d2),numeric.status))
        solver=KineticSolver(;DEFAULT_OPTIONS...,jacobian=name)
        integrate_kinetics(k,(first(c.times),last(c.times));saveat=c.times,solver)
        duration=@elapsed out=integrate_kinetics(k,(first(c.times),last(c.times));saveat=c.times,solver)
        push!(study,(;method=name,status,at_time=z.time[j],error_256bit=maxerr,
                     relative_256bit=relative,analytic_vs_fd=maximum(abs,d1-d2),
                     equilibrium_calls=out.statistics.equilibrium_calls,
                     newton_iterations=out.statistics.newton_iterations,
                     accepted_steps=out.statistics.accepted_steps,rejected_steps=out.statistics.rejected_steps,
                     fd_fallbacks=out.statistics.fd_fallbacks,elapsed_s=duration,
                     trajectory_delta_mol=maximum(abs,out.moles-z.moles)))
    end
    return study
end

display_num(::Nothing)="—"
display_num(x::AbstractFloat)=string(round(x;sigdigits=5))
display_num(x)=string(x)
row(io,cells...)=println(io,"| ",join(display_num.(cells)," | ")," |")
function write_report(path,summary,jacs)
    open(path,"w") do io
        println(io,"# Solvio differentiable mineral kinetics benchmarks\n")
        println(io,"Solvio PEA/BDF2 and local USGS PHREEQC 3.8.6-17100/CVODE use the same initial mol/kgw, temperature, pressure, chemical formulas, and mineral inventories. Each high-precision reference table reproduced byte for byte in a separate run. Solvio timings exclude JIT warmup. PHREEQC timings include one process startup.\n")
        println(io,"| Scenario | Time points | Max ΔpH | Max Δpe | Max Δn mol | Max element, O, H−2O, and charge balance error mol | Accepted / rejected steps | Solvio s | PHREEQC s |")
        println(io,"|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for s in summary
            row(io,s.case,s.points,s.dpH,s.dpe,s.dn,s.balance,"$(s.accepted)/$(s.rejected)",s.geo_s,s.ph_s)
        end
        println(io,"\n- K1 and K3 use the distributed calcite PWP rate law. K2 uses the same PK2004 TST parameters and CO₂ fugacity proxy for the carbonate mechanism in both engines. K4 uses the distributed Williamson–Rimstidt pyrite oxidation law and fast-equilibrium Goethite. The inventory balance is the largest absolute Solvio closure error across accepted steps. K4's max Δn includes Goethite.")
        k1,k2,k3,k4=summary
        println(io,"- K1 max ΔCa ",display_num(k1.dca)," mol/kgw and max ΔSI(Calcite) ",display_num(k1.dsi),".")
        println(io,"- K3 PHREEQC last positive and first zero Calcite inventory checkpoints: ",
                join(display_num.(k3.ref_depletion_bracket)," / ")," s.")
        println(io,"- K4 free pe certified at ",k4.points," / ",k4.points," checkpoints. Max ΔFe ",
                display_num(k4.dfe),", ΔS(VI) ",display_num(k4.dsvi)," mol/kgw, and max ΔGoethite ",
                display_num(k4.dgo)," mol.")
        for s in summary
            println(io,"- ",s.case," high-precision reference SHA-256 `",s.sha,"`, warnings ",s.warnings,
                ", exhaustion events ",s.exhausted,", maximum growth from zero initial inventory ",s.nucleated,
                " mol, minimum / maximum accepted step ",s.dt_min," / ",s.dt_max," s.")
        end
        println(io,"\n## K5 Jacobians for the stiff case\n")
        println(io,"| Method | Max absolute difference from 256-bit central differences | Max relative difference (floor 1e-12) | Equilibrium calls | Newton iterations | Accepted / rejected steps | s |")
        println(io,"|---|---:|---:|---:|---:|---:|---:|")
        for s in jacs
            row(io,s.method,s.error_256bit,s.relative_256bit,s.equilibrium_calls,s.newton_iterations,
                "$(s.accepted_steps)/$(s.rejected_steps)",s.elapsed_s)
        end
        println(io,"\nAccuracy is compared at K2 t=",first(jacs).at_time,
                " s. The 256-bit reference recomputes the same local equilibrium using an independent central-difference Jacobian, holding the small residual offset of the Float64 center point fixed.")
        println(io,"\nPK2004 parameter source: [USGS OFR 2004-1068](https://pubs.usgs.gov/publication/ofr20041068). Julia ",
                VERSION,", ",Threads.nthreads()," threads, BLAS ",BLAS.get_num_threads(),
                " threads. PHREEQC executable SHA-256 `",bytes2hex(sha256(read(EXE))),"`, database SHA-256 `",
                bytes2hex(sha256(read(DAT))),"`.")
    end
end

function main()
    isfile(EXE) && isfile(DAT) || error("install PHREEQC 3.8.6-17100 or set SOLVIO_PHREEQC_DIR")
    all(name->isdir(get(ENV,name,"")) && !occursin(r"[\s#]",ENV[name]),("TEMP","TMP")) ||
        error("TEMP/TMP need a clean path")
    BLAS.set_num_threads(1)
    output=NamedTuple[]
    summary=NamedTuple[]
    jacs=NamedTuple[]
    mktempdir(;prefix="geochem_kinetics_") do temp
        for c in kinetic_cases()
            println("Kinetics ",c.id);flush(stdout)
            k=kinetic_problem(c)
            ph=phreeqc_reference(c,k,temp)
            s=KineticSolver(;DEFAULT_OPTIONS...)
            integrate_kinetics(k,(0.,last(c.times));solver=s,saveat=c.times)
            elapsed=@elapsed z=integrate_kinetics(k,(0.,last(c.times));solver=s,saveat=c.times)
            rows=kinetic_comparison(c,k,z,ph)
            append!(output,rows)
            dpH=maximum(r->r.abs_pH,rows)
            pe=[r.abs_pe for r in rows if r.abs_pe!==nothing]
            dca=maximum(r->abs(r.geo_Ca-r.ref_Ca),rows)
            dsi=maximum((r.abs_si for r in rows if r.abs_si!==nothing);init=0.)
            dn=maximum(r->r.abs_mol,rows)
            dfe,dsvi,dgo=nothing,nothing,nothing
            ref_depletion_bracket=nothing
            @assert z.max_balance_mol<1e-12
            @assert all(>=(0),z.moles)
            if c.id=="K3"
                @assert z.moles[1,end]==0 && z.moles[2,end]>0
                calcite=filter(r->r.mineral=="Calcite",rows)
                j=findfirst(r->r.ref_n==0.,calcite)
                @assert j!==nothing && j>1
                ref_depletion_bracket=(calcite[j-1].time_s,calcite[j].time_s)
                @assert ref_depletion_bracket[1]<=z.depletion_times[1]<=ref_depletion_bracket[2]
            elseif c.id=="K4"
                @assert all(r->r.pe_status===:identified,z.equilibria)
                dfe=maximum(r->abs(r.geo_Fe-r.ref_Fe),rows)
                dsvi=maximum(r->abs(r.geo_SVI-r.ref_SVI),rows)
                dgo=maximum(r->abs(r.geo_goethite-r.ref_goethite),rows)
                dn=max(dn,dgo)
            end
            zero_indices=findall(iszero,k.initial_moles)
            push!(summary,(;case=c.id,points=length(z.time),dpH,dpe=isempty(pe) ? nothing : maximum(pe),dn,
                 dca,dsi,dfe,dsvi,dgo,ref_depletion_bracket,balance=z.max_balance_mol,
                 accepted=z.statistics.accepted_steps,rejected=z.statistics.rejected_steps,
                 geo_s=elapsed,ph_s=ph.elapsed,sha=ph.digest,warnings=ph.warnings,exhausted=z.depletion_times,
                 nucleated=maximum(z.moles[zero_indices,:];init=0.),dt_min=minimum(z.step_sizes),dt_max=maximum(z.step_sizes)))
            println(last(summary));flush(stdout)
            if c.id=="K2"
                append!(jacs,compare_jacobians(c,k,z))
            end
        end
    end
    csv_write(joinpath(@__DIR__,"results_kinetics.csv"),output)
    csv_write(joinpath(@__DIR__,"results_kinetics_jacobian.csv"),jacs)
    write_report(joinpath(@__DIR__,"REPORT_KINETICS.md"),summary,jacs)
end

if abspath(PROGRAM_FILE)==@__FILE__
    main()
end
