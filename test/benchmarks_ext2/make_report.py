"""Render the audit artifacts as a portable Markdown report."""
from collections import Counter
import json

from compare import fmt, load


def raw_database_hits(run, cases, provenance, geo):
    from compare import write_csv
    import re
    rows=[]
    for case in cases:
        db=case["database"]
        differences=provenance["database"][db]["differences"]
        text=(run/"reference"/case["id"]/"reference.pqo").read_text(encoding="latin-1")
        active={s for r in geo[case["id"]]["rows"] for s in r.get("species",[])}
        for name,fields in differences.get("species",{}).get("changed_records",{}).items():
            matches=re.findall(r"^\s*"+re.escape(name)+
                               r"\s+([0-9.]+[eE][+-][0-9]+)\s+[0-9.]+[eE][+-][0-9]+",text,re.M)
            if name in active or matches:
                rows.append(dict(case=case["id"],database=db,species=name,
                                 json_fields=" ".join(fields),compiled_geochem=name in active,
                                 phreeqc_max_molality_pqo=max(map(float,matches),default=None)))
    write_csv(run/"database_hits.csv",rows)
    return rows


def make_report(run,steps,metrics,anomalies,summary):
    prov=load(run,"provenance.json")
    cases=load(run,"cases.json")
    ph=load(run,"reference_recheck.json")
    sens=load(run,"sensitivity.json")
    geo=load(run,"geochem.json")["cases"]
    warm=load(run,"ext10_warm_diagnostic.json")
    chloride=load(run,"ext06_chloride_topology.json")
    llnl=load(run,"ext08_activity_control.json")
    dbhits=raw_database_hits(run,cases,prov,geo)
    lines=[
        "# 第二批 PHREEQC 扩展审计",
        "",
        f"GeoChem 基线 {prov['git_head']}。参考由本机 USGS PHREEQC 3.8.6-17100 生成，"
        f"{sum(r['same_bytes'] for r in ph.values())}/{len(ph)} 张高精度表在独立临时目录复跑后逐字节一致。"
        "GeoChem 使用默认 LMANCPSolver，Julia 与 BLAS 均为单线程。",
        "",
        f"总计 {len(steps)} 个 GeoChem 工况记录，包含 Ext-09 路径下两种初始化策略各 13 条。"
        "Grid 表含独立反应工况，原液行另存于 cases.json。Ext-09 与 Ext-10 表含初始原液。"
        "单案时间为该行各点初始化和求解计时之和，包含首次 JIT 的时间，失败追踪和附加诊断另计。",
        "",
        "| 工况 | 模式 | 收敛 / 总数 | 最大 ΔpH | 最大 Δpe | 最大 ΔI | 最大 ΔSI | 最大相量差 mol | 最大相对差 | 最大余额 mol | s |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for x in summary:
        vals=[x["group"],x["mode"],f"{x['converged']}/{x['points']}"]+[x[k] for k in
            ("max_pH","max_pe","max_I","max_si","max_n","max_relative","max_balance_mol","time_s")]
        lines.append("| "+" | ".join(map(fmt,vals))+" |")
    lines.extend(["","差值仅针对收敛且双方提供的指标。相对差限于线性量，且参考绝对值至少 1e-8。"
                  "余额取元素、氧、H−2O 与电荷的最大绝对差。科学异常与求解器收敛分别列示。",
                  "", "## 隐式微分抽检", "",
                  "| 子案 | 目标步 → 实际步 | 温度 °C / 压力 atm | 证书 | 抽检参数 | 最大绝对误差 |",
                  "|---|---|---|---|---|---:|"])
    for case in ("ext06","ext07a","ext07b","ext08","ext09","ext10"):
        v=sens[case]
        hit=v.get("selected")
        lines.append("| "+" | ".join(map(str,(
            case,v["requested"][1] if not hit else f"{v['requested'][1]} {v['requested'][2]} → {hit[1]} {hit[2]}",
            "—" if not hit else f"{v['tc']} / {v['patm']}",
            v.get("certificate","无可计算代表点"),", ".join(v.get("columns",[])),fmt(v.get("max_abs_error")))))+" |")
    lines.extend(["","用 256 位 BigFloat 中心差分重求局部非线性平衡。参考差分雅可比独立构造，固定有限精度平衡点的微小残差。"
                  "在 1 atm 分段点及 1,000 atm 上界跳过跨界压力差分。"
                  "Ext-10 优先使用同剂量的热启动收敛解补验碱性末步。证书检查局部可微性及水活度可行域。",
                  "","## 初始条件与参考口径","",
                  "- 全部初始液为 1 kg 水和 mol/kgw。100、150、200 °C 的最低液相压力为 20 atm，250 °C 取 50 atm。"
                  "同一水模型估算 200、250 °C 的饱和压力分别为 15.38、39.24 atm。",
                  "- Ext-07b 的 Barite 与 Gypsum/Anhydrite 放在同一相组，共 15 点。Ext-08 显式输入 Cl(-1) 以匹配 LLNL 主物种池。",
                  "- Ext-09 参考 Step 0 输入 O(0) 0.0006 mol O/kgw，即 O₂ 0.0003 mol/kgw。"
                  "按 O₂ 半反应确定共同 pe，并校准传入的 O₂ 广延库存。"
                  "两个模式采用相同的累积投料和绝对库存，热启动仅沿用最近收敛点的坐标和初猜。",
                  "- Ext-10 通过 PHREEQC 的 S(6) 电荷平衡确定两个温度各自的硫酸盐浓度，再锁定为双方明确输入。"
                  "用参考预扫选取八个 NaOH 剂量。这些 B-dot/矿物和反应路径为题给扩展工况。"
                  "热力学背景见 [Appelo 2015](https://doi.org/10.1016/j.apgeochem.2014.11.007)。"
                  "反应路径背景见 [USGS Ex7](https://water.usgs.gov/water-resources/software/PHREEQC/documentation/phreeqc3-html/phreeqc3-69.htm)"
                  " 与 [USGS Ex18](https://water.usgs.gov/water-resources/software/PHREEQC/documentation/phreeqc3-html/phreeqc3-80.htm)。",
                  "","## 异常与归因","",
                  "完整逐项明细见 [anomalies.csv](anomalies.csv)。其中阈值为 |ΔpH| 和 |Δpe| > 1e-4、"
                  "|ΔSI| 或 |ΔlogK| > 1e-3、非痕量相对差 > 1e-3，另列新增相库存超过 1e-5 mol。"
                  "水活度超过 1 + 1e-10 即列入审计，超过 1 + 1e-6 才越过求解器可行域。",
                  "", "| 分类 | 条数 |", "|---|---:|"])
    bins=Counter(x["category"] for x in anomalies)
    lines.extend(f"| {k} | {v} |" for k,v in sorted(bins.items()))
    lines.extend(["","### JSON 记录",""])
    for key,check in prov["database"].items():
        bits=[]
        for field,entry in check["differences"].items():
            if "changed_records" in entry:
                hits={s for c in cases if c["database"]==key for row in geo[c["id"]]["rows"]
                      for s in row.get("species" if field=="species" else "phases",[])}
                matched=sorted(set(entry["changed_records"])&hits)
                suffix="；命中 "+", ".join(matched) if matched else "；当前编译系统无命中"
                bits.append(f"{field} {len(entry['changed_records'])} 条"+suffix)
            else:
                bits.append(field)
        lines.append(f"- {key} 工作区 JSON 与本机 DAT 重新转换的差异为 "+"；".join(bits or ["0"])+"。")
    wateq=[r for r in dbhits if r["database"]=="wateq4f" and (r["phreeqc_max_molality_pqo"] or 0)>0]
    lines.append("\n[database_hits.csv](database_hits.csv) 同时记录 GeoChem 编译命中与 PHREEQC 原始文本物种分布。"
                 "文本浓度为低精度，用于筛查。Pitzer 命中 H⁺ 的字段只有扩散系数 dw，现有平衡和活度读取路径不消费该字段。"
                 "LLNL 的差异记录在本工况两端均没有活动物种命中。")
    if wateq:
        peak=max(wateq,key=lambda r:r["phreeqc_max_molality_pqo"])
        lines.append(f"WATEQ4F 有 {len(set(r['species'] for r in wateq))} 个差异物种出现在 PHREEQC 分布中，"
                     f"工作区 GeoChem 编译子图没有这些记录。参考峰值为 {peak['species']} "
                     f"{fmt(peak['phreeqc_max_molality_pqo'])} mol/kgw。例子包括铀二聚物产品词元缺失左括号、"
                     "S5-2 在旧 JSON 中含 lhs) 和 S 假词元。可达性筛除见 src/subgraph.jl 的反应依赖检查。"
                     "这项差异影响痕量物种覆盖，60 °C 的冷启动失败可单独由同一数据库的热启动恢复。")
    lines.extend(["","### Pitzer 和高压控制",""])
    cl=[x for x in chloride if x["converged"]]
    if cl:
        before=max(abs(s["geochem:pH"]-s["phreeqc:pH"]) for s in steps
                   if s["group"]=="ext06" and s["step"] in {x["index"] for x in cl})
        after=max(abs(x["pH"]-x["reference_pH"]) for x in cl)
        lines.append(f"- Ext-06 无氯点的默认编译拓扑最大 |ΔpH| 为 {fmt(before)}，"
                     f"显式保留零 Cl⁻ 坐标的对照为 {fmt(after)}。"
                     "对照中记录了初始 H⁺ 与电荷差。见 [ext06_chloride_topology.json](ext06_chloride_topology.json)。")
    p19=next(x for x in geo["ext06"]["rows"] if x["index"]==19)
    gamma=p19["checks"]["gamma_deltas_ref_m"]
    lines.append(f"- Ext-06 第 19 步在相同参考组成直接计算时，Ca²⁺、SO₄²⁻ 的 log₁₀γ 差为 "
                 f"{fmt(gamma['Ca+2'])}、{fmt(gamma['SO4-2'])}。"
                 "该控制固定组成，用来量化活度项偏差。"
                 "各水物性项的贡献尚未拆分。零氯点的 Halite logK 偏差出现在双边均无 Halite 库存的名义相上。")
    node=next(x for x in llnl if x["tc"]==225)
    llk=[r for r in metrics if r["case"]=="ext08" and r["metric"].startswith("lk_phase:")
         and r["delta"] is not None]
    observed_logk=max((abs(r["delta"]) for r in llk),default=None)
    lines.append(f"- Ext-08 的 225 °C 非节点，在参考 I 下 LLNL 所测 log₁₀γ 最大差为 "
                 f"{fmt(node['max_log_gamma_difference'])}。50 atm 同温相 logK 最大差为 {fmt(observed_logk)}。"
                 "活度控制见 [ext08_activity_control.json](ext08_activity_control.json)。")
    fugacity=max((abs(r["delta"]) for r in metrics if r["case"]=="ext07a" and r["metric"]=="phi"
                  and r["delta"] is not None),default=None)
    lines.append(f"- Ext-07a 纯 CO₂ 逸度系数全网格最大绝对差为 {fmt(fugacity)}。")
    for st in steps:
        if st.get("reference_x0_converged") is None:continue
        lines.append(f"- {st['case']} 步 {st['step']} 冷启动 I={fmt(st['geochem:I'])}、aw={fmt(st['geochem:aw'])}。"
                     f"同一库存使用参考坐标重启的 I={fmt(st['reference_x0_I'])}、aw={fmt(st['reference_x0_aw'])}，"
                     f"参考 I={fmt(st['phreeqc:I'])}、aw={fmt(st['phreeqc:aw'])}。"
                     f"在 PHREEQC 组成直接计算的 GeoChem aw={fmt(st['aw_at_reference_m'])}。")
    lines.extend(["","### 氧化还原与失败诊断",""])
    ext09=next(x for x in cases if x["id"]=="ext09")
    for i in (1,6,7,12):
        p=ext09["points"][i]; r=p["reference"]
        lines.append(f"- Ext-09 步 {i}、CH₂O {p['dose']*1000:.4g} mmol 时的 PHREEQC "
                     f"pe={fmt(r['pe'])}，O₂={fmt(r['m:O2'])}、N₂={fmt(r['m:N2'])}、"
                     f"CH₄={fmt(r['m:CH4'])} mol/kgw，Pyrite={fmt(r['n:Pyrite'])} mol。")
    end=ext09["points"][-1]["reference"]
    lines.append(f"- 60 mmol 点出现明显产甲烷。CH₄={fmt(end['m:CH4'])}，C(4)={fmt(end['total:C(4)'])} mol/kgw，"
                 f"因此甲烷仍低于溶解态氧化碳。末步 pe={fmt(end['pe'])}。")
    for mode in ("cold","warm"):
        subset=[x for x in steps if x["group"]=="ext09" and x["mode"]==mode and x["step"]>0]
        lines.append(f"- Ext-09 {mode} 反应点累计返回迭代数 {sum(x['iterations'] or 0 for x in subset)}，"
                     f"未认证 pe 的步为 {', '.join(str(x['step']) for x in subset if x['pe_status']!='identified') or '无'}。")
    lines.extend(["","| 失败工况 | 迭代 | 缩放残差 | 最后接受步长 | 最小接受步长 | 活跃集合变更次数 |",
                  "|---|---:|---:|---:|---:|---|"])
    for r in steps:
        if r["converged"]:continue
        lines.append("| "+" | ".join(map(fmt,(f"{r['case']}/{r['step']}/{r['mode']}",r["iterations"],r["scaled_residual"],
             r.get("trace_last_step"),r.get("trace_min_step"),r.get("trace_active_changes"))))+" |")
    if "rows" in warm:
        last=warm["rows"][-1]
        reference=next(c for c in cases if c["id"]=="ext10_60")["points"][-1]["reference"]
        lines.append(f"\nExt-10 60 °C 附加热启动诊断收敛 {sum(r['converged'] for r in warm['rows'])}/{len(warm['rows'])}。"
                     f"末步热启动 pH 为 {fmt(last.get('values',{}).get('pH'))}，PHREEQC 为 {fmt(reference['pH'])}。"
                     "冷启动数据为主验收结果。失败点的迭代、步长和活跃相次数见上表。")
    lines.extend(["","### 文件","","- [summary.csv](summary.csv)、[steps.csv](steps.csv)、[metrics.csv](metrics.csv)、"
                  "[sensitivity.json](sensitivity.json)、[failure_traces.json](failure_traces.json)。"
                  "失败追踪使用默认参数在内存中复跑，活跃集合按库存大于 1e-8 mol 统计。",
                  "- [provenance.json](provenance.json) 记录数据库字段、文件和示例哈希。"
                  "[reference_recheck.json](reference_recheck.json) 记录逐字节复跑结果。"])
    (run/"REPORT.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
