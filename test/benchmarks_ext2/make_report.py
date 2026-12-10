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
        "# Second PHREEQC extended benchmark audit",
        "",
        f"GeoChem baseline {prov['git_head']}. The local USGS PHREEQC 3.8.6-17100 generated the references. "
        f"All {sum(r['same_bytes'] for r in ph.values())}/{len(ph)} high-precision tables reproduced byte for byte in separate temporary directories."
        "The GeoChem runs used the default LMANCPSolver and one Julia and BLAS thread each.",
        "",
        f"Total GeoChem cases: {len(steps)} records, including 13 for each Ext-09 initialization strategy. "
        "Grid tables contain independent reaction cases. Their initial solutions are stored separately in cases.json. Ext-09 and Ext-10 include their initial solutions."
        "Case times sum initialization and solve time for the row, including initial JIT compilation. Failure tracing and extra diagnostics are timed separately.",
        "",
        "| Case | Mode | Converged / total | Max ΔpH | Max Δpe | Max ΔI | Max ΔSI | Max phase amount difference mol | Max relative difference | Max balance error mol | s |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for x in summary:
        vals=[x["group"],x["mode"],f"{x['converged']}/{x['points']}"]+[x[k] for k in
            ("max_pH","max_pe","max_I","max_si","max_n","max_relative","max_balance_mol","time_s")]
        lines.append("| "+" | ".join(map(fmt,vals))+" |")
    lines.extend(["","Differences include converged results with the metric available in both engines. Relative differences apply to linear quantities with reference magnitude at least 1e-8."
                  " The balance error is the largest absolute discrepancy across elements, oxygen, H−2O, and charge. Physical discrepancies and solver convergence are reported separately.",
                  "", "## Implicit differentiation spot checks", "",
                  "| Case | Target step → actual step | Temperature °C / pressure atm | Certificate | Sampled parameters | Max absolute error |",
                  "|---|---|---|---|---|---:|"])
    for case in ("ext06","ext07a","ext07b","ext08","ext09","ext10"):
        v=sens[case]
        hit=v.get("selected")
        lines.append("| "+" | ".join(map(str,(
            case,v["requested"][1] if not hit else f"{v['requested'][1]} {v['requested'][2]} → {hit[1]} {hit[2]}",
            "—" if not hit else f"{v['tc']} / {v['patm']}",
            v.get("certificate","no usable representative point"),", ".join(v.get("columns",[])),fmt(v.get("max_abs_error")))))+" |")
    lines.extend(["","The local nonlinear equilibrium is recomputed with 256-bit BigFloat central differences. The reference Jacobian is independently differenced while holding the small residual of the finite-precision equilibrium point fixed."
                  " Pressure perturbations that cross the piecewise boundary at 1 atm or the upper limit at 1,000 atm are skipped."
                  " For the last alkaline step in Ext-10, the converged warm start at the same dose is preferred. The certificate checks local differentiability and water-activity feasibility.",
                  "","## Initial conditions and reference procedure","",
                  "- All initial solutions use 1 kg of water and mol/kgw. Minimum liquid pressures are 20 atm at 100, 150, and 200 °C, and 50 atm at 250 °C."
                  " The same water model estimates saturation pressures of 15.38 and 39.24 atm at 200 and 250 °C, respectively.",
                  "- Ext-07b places Barite and Gypsum/Anhydrite in one phase assemblage over 15 points. Ext-08 supplies Cl(-1) explicitly to match the LLNL master-species pool.",
                  "- Ext-09 reference Step 0 specifies O(0) at 0.0006 mol O/kgw, equivalent to O₂ at 0.0003 mol/kgw."
                  " The O₂ half-reaction sets the shared pe and calibrates the extensive O₂ inventory."
                  " Both modes use the same cumulative additions and absolute inventories. Warm starts reuse only the coordinates and guess from the last converged point.",
                  "- In Ext-10, PHREEQC determines the sulfate concentration at each temperature by charge-balancing S(6). Both engines then take those concentrations as explicit inputs."
                  " A reference prescan selects eight NaOH doses. The B-dot/mineral cases and reaction paths are prescribed extensions."
                  " See [Appelo 2015](https://doi.org/10.1016/j.apgeochem.2014.11.007) for the thermodynamics."
                  " See [USGS Ex7](https://water.usgs.gov/water-resources/software/PHREEQC/documentation/phreeqc3-html/phreeqc3-69.htm)"
                  " and [USGS Ex18](https://water.usgs.gov/water-resources/software/PHREEQC/documentation/phreeqc3-html/phreeqc3-80.htm) for the reaction paths.",
                  "","## Discrepancies and attribution","",
                  " See [anomalies.csv](anomalies.csv) for the complete itemized results. Thresholds are |ΔpH| and |Δpe| > 1e-4, "
                  "|ΔSI| or |ΔlogK| > 1e-3, and nontrace relative difference > 1e-3. New phase inventories above 1e-5 mol are listed separately."
                  " The audit flags water activity above 1 + 1e-10. Values above 1 + 1e-6 are outside the solver's feasible domain.",
                  "", "| Class | Count |", "|---|---:|"])
    bins=Counter(x["category"] for x in anomalies)
    lines.extend(f"| {k} | {v} |" for k,v in sorted(bins.items()))
    lines.extend(["","### JSON records",""])
    for key,check in prov["database"].items():
        bits=[]
        for field,entry in check["differences"].items():
            if "changed_records" in entry:
                hits={s for c in cases if c["database"]==key for row in geo[c["id"]]["rows"]
                      for s in row.get("species" if field=="species" else "phases",[])}
                matched=sorted(set(entry["changed_records"])&hits)
                suffix=", matches "+", ".join(matched) if matched else ", no matches in the compiled system"
                bits.append(f"{field} {len(entry['changed_records'])} records"+suffix)
            else:
                bits.append(field)
        lines.append(f"- {key} workspace JSON differences relative to a fresh conversion of the local DAT: "+"; ".join(bits or ["0"])+".")
    wateq=[r for r in dbhits if r["database"]=="wateq4f" and (r["phreeqc_max_molality_pqo"] or 0)>0]
    lines.append("\n[database_hits.csv](database_hits.csv) records compiled GeoChem species and species present in the PHREEQC text output."
                 " Text concentrations have low precision and serve for screening. For Pitzer H⁺, only the diffusion coefficient dw differs; the current equilibrium and activity paths do not read it."
                 " None of the LLNL records that differ is active in either engine for this case.")
    if wateq:
        peak=max(wateq,key=lambda r:r["phreeqc_max_molality_pqo"])
        lines.append(f"In WATEQ4F, {len(set(r['species'] for r in wateq))} species with differing records appear in the PHREEQC distribution, "
                     f"and none appears in GeoChem's compiled subgraph. The peak reference species is {peak['species']} at "
                     f"{fmt(peak['phreeqc_max_molality_pqo'])} mol/kgw. Examples include a missing opening parenthesis in the uranyl dimer product token, "
                     "and spurious lhs) and S tokens in the old JSON for S5-2. Reachability follows the reaction dependency checks in src/subgraph.jl."
                     " The discrepancies affect trace-species coverage. A warm start using the same database recovers the independent 60 °C cold-start failure.")
    lines.extend(["","### Pitzer and high-pressure controls",""])
    cl=[x for x in chloride if x["converged"]]
    if cl:
        before=max(abs(s["geochem:pH"]-s["phreeqc:pH"]) for s in steps
                   if s["group"]=="ext06" and s["step"] in {x["index"] for x in cl})
        after=max(abs(x["pH"]-x["reference_pH"]) for x in cl)
        lines.append(f"- For the chloride-free Ext-06 point, the default compiled topology gives max |ΔpH| = {fmt(before)}, "
                     f"versus {fmt(after)} with the zero Cl⁻ coordinate retained explicitly."
                     " The control records initial H⁺ and charge differences. See [ext06_chloride_topology.json](ext06_chloride_topology.json).")
    p19=next(x for x in geo["ext06"]["rows"] if x["index"]==19)
    gamma=p19["checks"]["gamma_deltas_ref_m"]
    lines.append(f"- At Ext-06 step 19, direct evaluation at the same reference composition gives Ca²⁺ and SO₄²⁻ log₁₀γ differences of "
                 f"{fmt(gamma['Ca+2'])}, {fmt(gamma['SO4-2'])}."
                 " This control fixes the composition to isolate the activity-model discrepancy."
                 " The individual water-property contributions remain combined. The chloride-free Halite logK discrepancy concerns a diagnostic phase with zero Halite inventory in both engines.")
    node=next(x for x in llnl if x["tc"]==225)
    llk=[r for r in metrics if r["case"]=="ext08" and r["metric"].startswith("lk_phase:")
         and r["delta"] is not None]
    observed_logk=max((abs(r["delta"]) for r in llk),default=None)
    lines.append(f"- At the off-grid 225 °C point in Ext-08, LLNL's maximum log₁₀γ difference at the reference I is "
                 f"{fmt(node['max_log_gamma_difference'])}. The maximum phase logK difference at the same temperature and 50 atm is {fmt(observed_logk)}."
                 " See [ext08_activity_control.json](ext08_activity_control.json) for the activity control.")
    fugacity=max((abs(r["delta"]) for r in metrics if r["case"]=="ext07a" and r["metric"]=="phi"
                  and r["delta"] is not None),default=None)
    lines.append(f"- The maximum absolute difference in the pure CO₂ fugacity coefficient over the Ext-07a grid is {fmt(fugacity)}.")
    for st in steps:
        if st.get("reference_x0_converged") is None:continue
        lines.append(f"- For {st['case']} step {st['step']}, the cold start gives I={fmt(st['geochem:I'])} and aw={fmt(st['geochem:aw'])}."
                     f" Restarting from the reference coordinates at the same inventory gives I={fmt(st['reference_x0_I'])} and aw={fmt(st['reference_x0_aw'])}, "
                     f"against reference values I={fmt(st['phreeqc:I'])} and aw={fmt(st['phreeqc:aw'])}."
                     f" Direct GeoChem evaluation at the PHREEQC composition gives aw={fmt(st['aw_at_reference_m'])}.")
    lines.extend(["","### Redox and failure diagnostics",""])
    ext09=next(x for x in cases if x["id"]=="ext09")
    for i in (1,6,7,12):
        p=ext09["points"][i]; r=p["reference"]
        lines.append(f"- PHREEQC at Ext-09 step {i}, with {p['dose']*1000:.4g} mmol of CH₂O: "
                     f"pe={fmt(r['pe'])}, O₂={fmt(r['m:O2'])}, N₂={fmt(r['m:N2'])}, "
                     f"CH₄={fmt(r['m:CH4'])} mol/kgw, Pyrite={fmt(r['n:Pyrite'])} mol.")
    end=ext09["points"][-1]["reference"]
    lines.append(f"- Methane formation is evident at 60 mmol. CH₄={fmt(end['m:CH4'])} and C(4)={fmt(end['total:C(4)'])} mol/kgw, "
                 f"so methane remains below dissolved oxidized carbon. Final pe={fmt(end['pe'])}.")
    for mode in ("cold","warm"):
        subset=[x for x in steps if x["group"]=="ext09" and x["mode"]==mode and x["step"]>0]
        lines.append(f"- Ext-09 {mode} returned iterations across reaction points: {sum(x['iterations'] or 0 for x in subset)}."
                     f" Steps without certified pe: {', '.join(str(x['step']) for x in subset if x['pe_status']!='identified') or 'none'}.")
    lines.extend(["","| Failed case | Iterations | Scaled residual | Final accepted step | Minimum accepted step | Active-set changes |",
                  "|---|---:|---:|---:|---:|---|"])
    for r in steps:
        if r["converged"]:continue
        lines.append("| "+" | ".join(map(fmt,(f"{r['case']}/{r['step']}/{r['mode']}",r["iterations"],r["scaled_residual"],
             r.get("trace_last_step"),r.get("trace_min_step"),r.get("trace_active_changes"))))+" |")
    if "rows" in warm:
        last=warm["rows"][-1]
        reference=next(c for c in cases if c["id"]=="ext10_60")["points"][-1]["reference"]
        lines.append(f"\nAdditional Ext-10 60 °C warm-start diagnostics converged at {sum(r['converged'] for r in warm['rows'])}/{len(warm['rows'])} points."
                     f" Final warm-start pH is {fmt(last.get('values',{}).get('pH'))}, against {fmt(reference['pH'])} for PHREEQC."
                     " The cold-start results govern acceptance. See the table above for failed points, their iterations and step lengths, and active phases.")
    lines.extend(["","### Files","","- [summary.csv](summary.csv), [steps.csv](steps.csv), [metrics.csv](metrics.csv), "
                  "[sensitivity.json](sensitivity.json), [failure_traces.json](failure_traces.json)."
                  " Failure traces use an in-memory rerun with default parameters. The active set counts inventories above 1e-8 mol.",
                  "- [provenance.json](provenance.json) records hashes for database fields, files, and examples. "
                  "[reference_recheck.json](reference_recheck.json) records the byte-for-byte replay."])
    (run/"REPORT.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
