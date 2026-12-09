function csv_field(x)
    ismissing(x) && return ""
    x isa AbstractFloat && !isfinite(x) && return ""
    s = string(x)
    return occursin(r"[,\r\n\"]",s) ? "\""*replace(s,"\""=>"\"\"")*"\"" : s
end

function write_csv(path,rows)
    columns = unique(k for row in rows for k in keys(row))
    open(path,"w") do io
        println(io,join(columns,","))
        for row in rows
            println(io,join((csv_field(get(row,k,missing)) for k in columns),","))
        end
    end
end

fmt(x::Missing) = "—"
fmt(x::AbstractFloat) = string(round(x;sigdigits=5))
fmt(x) = string(x)
available(rows,k) = collect(skipmissing(r[k] for r in rows))
maxvalue(rows,k) = isempty(available(rows,k)) ? missing : maximum(available(rows,k))
maxabsvalue(rows,k) = isempty(available(rows,k)) ? missing : maximum(abs,available(rows,k))
medianvalue(rows,k) = isempty(available(rows,k)) ? missing : median(available(rows,k))
digest(path) = bytes2hex(open(sha256,path))
mdrow(io,cells...) = println(io,"| ",join(fmt.(cells)," | ")," |")

function comparison(io, rows)
    println(io,"| 算法 | 验收 / 工况 | 失败率 | 迭代中位 / 最大 | 累计 ms | 最大守恒差 mol | 最大 ΔpH | 最大 Δpe | 最大 ΔSI |")
    println(io,"|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for (name,_) in SOLVERS
        values = filter(r->r.solver==name,rows)
        passed = filter(r->r.converged,values)
        mdrow(io,name,"$(length(passed))/$(length(values))",
              string(round(100*(1-length(passed)/length(values));digits=2),"%"),
              "$(fmt(medianvalue(passed,:iterations))) / $(fmt(maxvalue(passed,:iterations)))",
              sum(available(values,:elapsed_us))/1000,
              maxvalue(passed,:balance),maxabsvalue(passed,:delta_pH),
              maxabsvalue(passed,:delta_pe),maxvalue(passed,:delta_SI))
    end
end

function highlights(io, rows)
    groups = [
        ("Ext-04 原始与白云石变体",r->startswith(r.case,"ext04")),
        ("Ext-06 步 20",r->r.case=="ext06" && r.step==20),
        ("Ext-09",r->r.case=="ext09"),
        ("Ext-10 60 °C",r->r.case=="ext10_60"),
        ("Ext-10 60 °C 步 4–8",r->r.case=="ext10_60" && r.step in 4:8)]
    println(io,"| 工况 | 算法 | 验收 / 工况 | 迭代中位 / 最大 | 最终 I / aw | 失败步 |")
    println(io,"|---|---|---:|---:|---:|---|")
    for (title,select) in groups,(name,_) in SOLVERS
        a = filter(r->select(r) && r.solver==name,rows)
        passed = filter(r->r.converged,a)
        point=length(a)==1 ? "$(fmt(only(a).I)) / $(fmt(only(a).aw))" : "—"
        failed = ["$(r.case)/$(r.step)" for r in a if !r.converged]
        failures = isempty(failed) ? "—" : join(failed,", ")
        mdrow(io,title,name,"$(length(passed))/$(length(a))",
              "$(fmt(medianvalue(passed,:iterations))) / $(fmt(maxvalue(passed,:iterations)))",point,failures)
    end
end

function failure_clusters(io,rows)
    println(io,"| 测试族 | 子案 | 算法 | 最终返回原因 | 数量 | 迭代中位 | 最后步长中位 | 最终残差中位 |")
    println(io,"|---|---|---|---|---:|---:|---:|---:|")
    failed=filter(r->!r.converged,rows)
    key(r)=(r.family,r.case,r.solver,r.reason)
    for k in sort!(unique(key.(failed)))
        a=filter(r->key(r)==k,failed)
        mdrow(io,k...,length(a),medianvalue(a,:iterations),medianvalue(a,:last_step),medianvalue(a,:residual))
    end
end

function stress_details(io,stress)
    println(io,"| 算法 | Stress-1 最高幅度 | Stress-2 最大痕量相对余额 | Stress-3 欠饱和相精确清零 | Stress-3 最大欠饱和相库存 mol | Stress-3 相分支切换中位 / 最大 |")
    println(io,"|---|---:|---:|---:|---:|---:|")
    for (name,_) in SOLVERS
        a=filter(r->r.solver==name && r.family=="Stress-1" && r.level==1.,stress)
        b=filter(r->r.solver==name && r.family=="Stress-2" && r.converged,stress)
        c=filter(r->r.solver==name && r.family=="Stress-3" && r.converged,stress)
        mdrow(io,name,"$(count(r->r.converged,a))/$(length(a))",maxvalue(b,:trace_relative),
              "$(sum(available(c,:n_exact_zero)))/$(sum(available(c,:n_depleted)))",maxvalue(c,:max_depleted_mol),
              "$(fmt(medianvalue(c,:phase_switches))) / $(fmt(maxvalue(c,:phase_switches)))" )
    end
    println(io)
    println(io,"欠饱和相定义为相对目标 SI 低于 −1e-8 的启用相。痕量相对余额只对元素库存不超过 2.1e-10 mol 的独立守恒行统计。")
    println(io)
    println(io,"| 算法 | 可微证书状态计数 | 最大 cond_Fx | 与同拓扑基准比较数 | 最大绝对导数差 | 最大归一化导数差 |")
    println(io,"|---|---|---:|---:|---:|---:|")
    for (name,_) in SOLVERS
        s=filter(r->r.solver==name && r.family=="Stress-4",stress)
        statuses=sort!(unique([r.certificate for r in s]))
        compared=filter(r->!ismissing(r.max_derivative_delta) && r.derivative_reference!=r.solver,s)
        mdrow(io,name,join(("$c=$(count(r->r.certificate===c,s))" for c in statuses),", "),
              maxvalue(s,:cond_Fx),length(compared),maxvalue(compared,:max_derivative_delta),
              maxvalue(compared,:max_normalized_derivative_delta))
    end
    println(io)
    println(io,"逐点以首个光滑证书作基准，只有 pe 状态、相证书及有限参数矩阵一致时才比较。归一化差除以 max(1, 两方导数绝对值)。")
end

function routing(io,rows)
    println(io,"## 阶段 4B-2 的切换候选")
    println(io)
    stalled(r) = !r.converged && (occursin("线搜索",r.reason) || occursin("迭代上限",r.reason))
    index = Dict((r.family,r.case,r.step,r.description,r.level,r.solver)=>r for r in rows)
    key(r,a)=(r.family,r.case,r.step,r.description,r.level,a)
    for (src,dst) in (("fb","min"),("fb","xlma"),("min","fb"),("xlma","fb"))
        failures=filter(r->r.solver==src && stalled(r),rows)
        rescued=filter(r->haskey(index,key(r,dst)) && index[key(r,dst)].converged,failures)
        med=medianvalue(failures,:last_step)
        println(io,"- `",src,"` 线搜索或迭代上限组有 ",length(failures)," 点，末次接受步长中位数 ",
                fmt(med),"。同点独立切至 `",dst,"` 通过 ",length(rescued)," 点。")
    end
    println(io,"- 记录连续缩步与残差下降率的联合信号，再验证实际在线切换。无相系统的 xLMA 使用共用水相牛顿。临界带先核对 SI、精确清零与证书分类，出现退化边界时单列导数。")
end

function write_report(path,official,stress)
    rows = filter(r->r.counted,official)
    open(path,"w") do io
        println(io,"# GeoChem 阶段 4B-1 求解器擂台")
        println(io)
        println(io,"两套 PHREEQC 3.8.6-17100 归档提供 205 条工况记录。Ext-09 的 13 个热启动记录和冷启动共享同一输入与参考值。CSV 保留这些记录的映射，`counted=false` 的副行不计时；统计表基于 192 个各自独立冷启动的工况。")
        println(io,"三种后端共用编译系统、绝对库存和物理验收。以预热之后的单次求解计时，含该次求解内部重启和自由 pe 候选尝试，独立物理复核不计时。迭代列仅统计验收成功且返回的末次尝试，失败的末次接受步长和缩放残差另列。NCP 的残差范数基于行均衡，xLMA 失败时使用含障碍互补项的范数。相分支切换按迭代点跨越「缩放相量等于欠饱和量」的次数统计。")
        println(io)
        println(io,"## 官方工况")
        println(io)
        comparison(io,rows)
        println(io)
        println(io,"按 205 条原归档记录计数（含重复映射）")
        for (name,_) in SOLVERS
            println(io,"\n- `",name,"` ",count(r->r.solver==name && r.converged,official),"/205")
        end
        println(io)
        highlights(io,rows)
        println(io)
        println(io,"## 数值压力")
        for family in ("Stress-1","Stress-2","Stress-3","Stress-4")
            println(io,"\n### ",family,"\n")
            comparison(io,filter(r->r.family==family,stress))
        end
        println(io)
        stress_details(io,stress)
        println(io,"\n## 失败集群\n")
        println(io,"表中的停滞依据末次接受步长、返回迭代数及残差。迭代上限与线搜索拒步是观测事实，单凭末态无法唯一识别完整动力学。")
        println(io)
        failure_clusters(io,vcat(rows,stress))
        println(io)
        routing(io,vcat(rows,filter(r->r.family!="Stress-4",stress)))
        println(io,"\n## 复现\n")
        println(io,"- Julia ",VERSION,"，",Threads.nthreads()," 线程，BLAS ",BLAS.get_num_threads()," 线程，",BLAS.get_config(),"。")
        safe_directory = "safe.directory="*replace(ROOT,'\\'=>'/')
        git = Cmd(["git","-C",ROOT,"-c",safe_directory,"-c","core.excludesFile="])
        println(io,"- 执行时 Git HEAD `",strip(read(`$git rev-parse HEAD`,String)),
                "`。文件 SHA-256 识别用于验收的工作树与归档。")
        println(io,"- 通用设置 max_iter=80，tol=1e-11，ncp_scale=1，pe_error_tol=1e-4。xLMA 障碍初值 1e-4、下限 1e-15，边界步长系数 0.995。")
        println(io,"- 算法参考 [Leal 等（2016）](https://geg.ethz.ch/publications/computational-methods-for-reactive-transport-model)。")
        for file in vcat([joinpath(dir,f) for dir in (ARCHIVE_FIRST,ARCHIVE_SECOND) for f in INPUT_FILES],
                         [joinpath(ROOT,f) for f in ("Manifest-v1.12.toml","src/residual.jl","src/solver.jl","src/solver_xlma.jl")],
                         [joinpath(@__DIR__,f) for f in ("inputs.jl","run_arena_4b1.jl","report.jl")])
            println(io,"- `",replace(relpath(file,ROOT),'\\'=>'/'),"` `",digest(file),"`")
        end
    end
end
