"""Generate matched metrics, failure summaries and a reproducible audit report."""
from collections import Counter
import csv
import json
from pathlib import Path
import sys

TRACE_FLOOR=1e-8


def load(run,name):
    return json.loads((run/name).read_bytes())


def write_csv(path,rows):
    names=list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,names)
        writer.writeheader()
        writer.writerows(rows)


def trace_summary(entry, point):
    events=entry.get("events",[])
    trials=[]
    for event in events:
        if event["kind"]=="start":trials.append([])
        if trials:trials[-1].append(event)
    iters=lambda trial:[e for e in trial if e["kind"]=="iteration"]
    attempts=[trial for trial in trials if iters(trial)]
    if not attempts:
        return {"trace_trials":len(trials),"trace_exception":entry.get("exception")}
    resid=point.get("residual")
    def by_distance(trial):
        v=iters(trial)[-1]["residual"]
        return abs(v-resid) if resid is not None and v is not None else float("inf")
    trial=min(attempts,key=by_distance)
    chosen=iters(trial)
    accepted=[e for e in trial if e["kind"]=="line_search" and e["step"] is not None]
    last=accepted[-1] if accepted else {}
    phase_counts=Counter(name for a,b in zip(chosen,chosen[1:]) for name in set(a["active"])^set(b["active"]))
    return dict(trace_trials=len(trials),trace_last_iter=chosen[-1]["iteration"],
                trace_last_residual=chosen[-1]["residual"],trace_last_mh=chosen[-1]["mh"],
                trace_last_pe=chosen[-1]["pe"],trace_last_step=last.get("step"),
                trace_min_step=min((e["step"] for e in accepted),default=None),
                trace_last_backtracks=last.get("backtracks"),
                trace_rejected_searches=sum(1 for e in trial if e["kind"]=="line_search" and e["step"] is None),
                trace_active_changes=json.dumps(phase_counts,sort_keys=True),trace_final_phases=" ".join(chosen[-1]["active"]))


def rules(metric,ref,geo):
    if geo is None or ref is None:
        if metric=="pe" and ref is not None: return "pe_unavailable"
        if geo is None and ref is not None and ref>TRACE_FLOOR and metric.startswith(("m:","total:")):
            return "metric_unavailable"
        return ""
    delta=abs(geo-ref)
    if metric in {"pH","pe"} and delta>1e-4:return "absolute"
    if metric.startswith(("si:","lk_phase:")) and delta>1e-3:return "absolute"
    if metric=="aw" and geo>1+1e-6:return "water_activity_gt_one"
    if metric=="aw" and geo>1+1e-10:return "water_activity_roundoff"
    if metric.startswith("n:") and abs(ref)<TRACE_FLOOR and delta>1e-5:return "new_phase"
    if (metric in {"W","aw","I","phi"} or metric.startswith(("m:","n:","total:"))) and abs(ref)>=TRACE_FLOOR and delta/abs(ref)>1e-3:
        return "relative"
    return ""


def differences(provenance,db,metric):
    changed=provenance["database"][db]["differences"]
    kind="species" if metric.startswith("m:") else "phases" if metric.startswith(("n:","si:","lk_phase:")) else None
    if kind is None:return ""
    key=metric.split(":",1)[1]
    return " ".join(changed.get(kind,{}).get("changed_records",{}).get(key,[]))


def classify(c,item,point,metric,alert,changed,chloride_control):
    if not point.get("converged"):
        if point.get("stage")=="exception":
            return "2_driver_or_model_domain","Setup or evaluation exception; see steps/backtrace"
        return "3_solver_convergence","Default LMA-NCP returned an unconverged state; see failure trace"
    if alert=="pe_unavailable":
        if c["mode"]=="grid":return "","Grid intentionally uses the nonredox model"
        return "3_pe_observability","Converged state has no certified pe; certificate limit is in steps.csv"
    if alert=="metric_unavailable":
        return "2_observable_or_pool_coverage","Species or oxidation-state pool not exposed in this compiled system"
    if alert=="water_activity_roundoff":
        return "water_activity_near_one","Above the audit threshold and within the solver physical tolerance"
    aux=point.get("checks",{})
    alt=aux.get("reference_seed_diagnostic")
    if alt and alt["converged"] and abs(alt["I"]-item["reference"]["I"])<1e-3:
        return "3_solution_branch","Same GeoChem problem from PHREEQC coordinates converges to reference-like I"
    if (c["group"]=="ext06" and chloride_control and chloride_control["converged"]
            and abs(chloride_control["pH"]-item["reference"]["pH"])<1e-4
            and abs(point["values"]["pH"]-item["reference"]["pH"])>1e-4
            and (metric=="pH" or metric.startswith("m:"))):
        return "2_pitzer_initial_activity_scale","Keeping the zero-Cl coordinate during initial speciation restores the MacInnes reference and reduces the pH difference"
    if changed and changed!="dw":
        return "1_json_field_difference","Field mismatch on this record; numerical contribution not isolated"
    if metric.startswith("lk_phase:"):
        name=metric.split(":",1)[1]
        lk=item["reference"].get(metric)
        low=aux.get("lk_1atm_ref_I",{}).get(name)
        near=aux.get("lk_ref_I",{}).get(name)
        if low is not None and near is not None and abs(low-lk)<min(1e-4,0.1*abs(near-lk)):
            return "2_pressure_model","The same GeoChem phase logK at 1 atm is much closer to PHREEQC"
        return "2_thermodynamic_model","Phase logK mismatch after evaluating at common temperature, pressure and PHREEQC I"
    if c["group"]=="ext08":
        return "2_thermodynamic_model_coupled","Compare phase logK and 1 atm control; individual propagation not isolated"
    if c["group"]=="ext06" and aux.get("gamma_deltas_ref_m"):
        return "2_pitzer_activity_coupled","Pitzer coefficient differences measured at identical PHREEQC composition; individual contribution not isolated"
    return "unresolved_attribution","Matched input and output; this metric alone does not isolate the cause"


def report_rows(run):
    cases=load(run,"cases.json"); g=load(run,"geochem.json")["cases"]
    traces=load(run,"failure_traces.json"); prov=load(run,"provenance.json")
    rows=[]; metrics=[]; anomalies=[]
    chloride={a["index"]:a for a in load(run,"ext06_chloride_topology.json")}
    for c in cases:
        attempt=g[c["id"]]
        record={(p["mode"],p["index"]):p for p in attempt["rows"]}
        modes=("cold","warm") if c["id"]=="ext09" else ("cold",)
        for mode in modes:
            for item in c["points"]:
                index=item["index"]; ref,cfg=item["reference"],item["config"]
                point=record.get((mode,index),{})
                cl_control=chloride.get(index) if c["group"]=="ext06" else None
                geo=point.get("values",{}); conv=point.get("converged",False)
                aux=point.get("checks",{})
                row=dict(case=c["id"],group=c["group"],mode=mode,step=index,tc=cfg["tc"],patm=cfg["patm"],
                         label=cfg["label"],dose_mol=item.get("dose"),converged=conv,
                         iterations=point.get("iterations"),scaled_residual=point.get("residual"),
                         final_pe_iterate=point.get("pe_iterate"),pe_status=point.get("pe_status"),
                         pe_error_bound=point.get("pe_error_bound"),seed_step=point.get("seed_step"),
                         elapsed_s=point.get("elapsed_s"),reason=point.get("reason",attempt.get("reason","")),
                         stage=point.get("stage",attempt.get("stage")),aw_at_reference_m=aux.get("aw_ref_m"),
                         initial_O2_stock_adjustment_mol=point.get("initial_O2_stock_adjustment_mol"))
                row.update(point.get("balance",{}))
                for k in ("pH","pe","W","I","aw","m:O2","m:N2","m:NO3-","m:CH4","total:C(4)","total:C(-4)"):
                    row["phreeqc:"+k],row["geochem:"+k]=ref.get(k),geo.get(k)
                gamma=aux.get("gamma_deltas_ref_m",{})
                if gamma:
                    row["max_abs_gamma_delta_at_reference_m"]=max(abs(x) for x in gamma.values())
                if alt:=aux.get("reference_seed_diagnostic"):
                    row.update({"reference_x0_"+k:alt[k] for k in ("converged","I","aw","pH","iterations","residual")})
                if not conv:
                    t=traces.get(f"{c['id']}/{index}/{mode}",{})
                    row.update(trace_summary(t,point))
                    label_code,evidence=classify(c,item,point,"","", "",cl_control)
                    anomalies.append(dict(case=c["id"],mode=mode,step=index,tc=cfg["tc"],patm=cfg["patm"],
                        metric="solve", category=label_code,evidence=row["reason"] or evidence,
                        residual=point.get("residual"),iterations=point.get("iterations")))
                rows.append(row)
                keys=["pH","pe","I","W","aw"]+[f"total:{k}" for k in c["totals"]]+[f"m:{k}" for k in c["species"]]
                if c["group"]=="ext07a":keys.append("phi")
                keys += [f"{prefix}:{n}" for prefix in ("si","n","lk_phase") for n in c["phases"]]
                for k in keys:
                    a=ref.get(k)
                    b=geo.get(k)
                    if k.startswith("lk_phase:"):
                        b=aux.get("lk_ref_I",{}).get(k.split(":",1)[1])
                    if k.startswith("m:") and a==1e-99:a=None
                    if k.startswith(("si:","lk_phase:")) and a is not None and a<=-99.98:a=None
                    if k.startswith(("n:","si:","lk_phase:")) and c["mode"]=="path" and index==0:
                        continue
                    compare=conv and a is not None and b is not None
                    delta=b-a if compare else None
                    rel=delta/abs(a) if compare and a else None
                    hit=differences(prov,c["database"],k)
                    alert=rules(k,a,b) if conv else ""
                    code,evidence=classify(c,item,point,k,alert,hit,cl_control) if alert else ("","")
                    d=dict(case=c["id"],group=c["group"],mode=mode,step=index,tc=cfg["tc"],patm=cfg["patm"],
                           metric=k,phreeqc=a,geochem=b,delta=delta,relative_delta=rel,
                           status="compared" if compare else ("unconverged" if not conv else "unavailable"),
                           trigger=alert,category=code,evidence=evidence,direct_json_fields=hit)
                    metrics.append(d)
                    if alert and code:anomalies.append(d)
    write_csv(run/"steps.csv",rows)
    write_csv(run/"metrics.csv",metrics)
    write_csv(run/"anomalies.csv",anomalies)
    return rows,metrics,anomalies


def summarize(steps,metrics):
    out=[]
    for group,mode in dict.fromkeys((r["group"],r["mode"]) for r in steps):
        ss=[r for r in steps if (r["group"],r["mode"])==(group,mode)]
        vv=[r for r in metrics if (r["group"],r["mode"])==(group,mode) and r["status"]=="compared"]
        row=dict(group=group,mode=mode,points=len(ss),converged=sum(x["converged"] for x in ss),
                 time_s=sum(x["elapsed_s"] or 0. for x in ss))
        for k in ("pH","pe","I","si:","n:"):
            row["max_"+k.rstrip(":")]=max((abs(r["delta"]) for r in vv if
                (r["metric"].startswith(k) if k.endswith(":") else r["metric"]==k)),default=None)
        lin=[r for r in vv if abs(r["phreeqc"])>=TRACE_FLOOR and
            (r["metric"] in {"W","I","aw","phi"} or r["metric"].startswith(("m:","n:","total:")))]
        maxrel=max(lin,key=lambda x:abs(x["relative_delta"]),default=None)
        row["max_relative"]=abs(maxrel["relative_delta"]) if maxrel else None
        row["max_relative_metric"]=maxrel["metric"] if maxrel else None
        row["max_balance_mol"]=max((abs(r[k]) for r in ss if r["converged"]
                                   for k in ("element","O","H_minus_2O","charge")
                                   if r.get(k) is not None),default=None)
        out.append(row)
    return out


def fmt(value):
    if value is None:return "—"
    if isinstance(value,float):return f"{value:.5g}"
    return str(value)


def main(run):
    steps,metrics,anomalies=report_rows(run)
    summary=summarize(steps,metrics)
    write_csv(run/"summary.csv",summary)
    from make_report import make_report
    make_report(run,steps,metrics,anomalies,summary)
    print(f"{sum(x['converged'] for x in summary)}/{len(steps)} converged across modes, {len(anomalies)} audit flags")


if __name__=="__main__":
    main(Path(sys.argv[1]))
