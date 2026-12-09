"""Build second-batch PHREEQC decks, normalize inputs and replay references."""
import argparse
import json
import math
import re
import sys
from pathlib import Path
import tempfile
import subprocess
from io_util import HERE, ROOT, DEFAULT_INSTALL, compare_database, dump, sha, selected, reference, solution, assemblage

PHASES = {
    "ext06": ["Gypsum", "Anhydrite", "Mirabilite", "Glauberite", "Thenardite", "Halite"],
    "ext07a": ["Calcite", "CO2(g)"],
    "ext07b": ["Gypsum", "Anhydrite", "Barite"],
    "ext08": ["Quartz", "Calcite", "Dolomite", "Anhydrite", "K-Feldspar", "Albite", "Kaolinite"],
    "ext09": ["Calcite", "Dolomite", "Gypsum", "Goethite", "Pyrite"],
    "ext10": ["Goethite", "Gibbsite", "Gypsum", "Tenorite", "Smithsonite", "Manganite", "Pyrochroite"],
}
BASE = {"ext06":"pitzer", "ext07a":"pitzer", "ext07b":"phreeqc", "ext08":"llnl", "ext09":"phreeqc", "ext10":"wateq4f"}
SPECIES = {
    "ext06":"Na+ Ca+2 SO4-2 Cl- HSO4- H+ OH-",
    "ext07a":"CO2 HCO3- CO3-2 Ca+2 Na+ Cl- H+ OH-",
    "ext07b":"Ba+2 BaSO4 Ca+2 CaSO4 SO4-2 Na+ Cl-",
    "ext08":"SiO2 Al+3 Al(OH)4- Ca+2 Mg+2 K+ Na+ Cl- SO4-2 CO2 HCO3-",
    "ext09":"O2 N2 NO3- NO2- NH4+ Fe+2 Fe+3 SO4-2 HS- H2S CH4 CO2 HCO3-",
    "ext10":"Fe+2 Fe+3 Al+3 Al(OH)4- Cu+2 Zn+2 Mn+2 UO2+2 UO2CO3 UO2(CO3)2-2 UO2(CO3)3-4 U+4 HCO3- SO4-2",
}
TOTALS = {
    "ext06":"Na Ca S S(6) Cl", "ext07a":"Na Cl Ca C C(4)", "ext07b":"Na Cl Ca Ba S S(6)",
    "ext08":"Na Cl Ca Mg K Al Si S S(6) C C(4)",
    "ext09":"O(0) N N(5) N(0) N(-3) Fe Fe(2) Fe(3) S S(6) S(-2) C C(4) C(-4) Ca Mg Na Cl",
    "ext10":"Fe Fe(2) Fe(3) Al Mn Cu U U(6) Zn Ca S S(6) Cl Na C C(4)",
}


def pressure_guard(tc, p):
    psat = math.exp(11.6702 - 3816.44/(tc+273.15-46.13))
    if not (0 <= tc <= 300 and psat < p <= 1000):
        raise ValueError(f"Outside prescribed liquid-water region: {tc}, {p}, psat={psat}")
    return psat


def points(tc, p, initial, phases, label="", ph=7.0, pe=4.0):
    return dict(tc=tc, patm=p, initial=initial, phases=phases, label=label,
                pH=ph, pe=pe, psat_atm=pressure_guard(tc,p))


def grid_specs():
    cases = {}
    cases["ext06"] = [
        points(t, 1 if t <= 70 else 20, {"Na":2*s+n,"S(6)":s,**({"Cl":n} if n else {})},
               {k:[0, 5 if k=="Gypsum" else 0] for k in PHASES["ext06"]},
               f"Na2SO4={s}m, NaCl={n}m")
        for t in (25,70,100,150,200) for s,n in ((.5,0),(2,0),(2,2),(3.5,3))
    ]
    cases["ext07a"] = [
        points(t,p,{"Na":3.0,"Cl":3.0},{"Calcite":[0,10],"CO2(g)":[math.log10(p),10]})
        for t in (100,200) for p in (50,150,300,580,1000)
    ]
    cases["ext07b"] = [
        points(t,p,{"Na":1.0,"Cl":1.0},{"Gypsum":[0,5],"Anhydrite":[0,0],"Barite":[0,5]})
        for t in (25,100,200) for p in (1 if t==25 else 20,100,300,600,1000)
    ]
    cases["ext08"] = [
        points(t,50,{"Na":.57,"Cl(-1)":.55,"C(4)":.05,"Ca":.01,"Mg":.01,"K":.01,"S(6)":.01},
               dict(zip(PHASES["ext08"], [[0,.1],[0,.02],[0,.02],[0,.01],[0,.1],[0,.1],[0,.05]])))
        for t in (25,45,60,100,125,150,200,225,250)
    ]
    return cases


def deck_header(group):
    species = SPECIES[group].split()
    extras = {}
    if group == "ext09":
        extras = {"pe_O2": '(LA("O2") - 4*(-LA("H+")) - 2*LA("H2O") - LK_SPECIES("O2")) / 4'}
    if group == "ext07a":
        extras = {"phi": 'PR_PHI("CO2(g)")', "gas_pressure": 'PR_P("CO2(g)")'}
    for key in species:
        extras["la:"+key] = f'LA("{key}")'
    for key in PHASES[group]:
        extras["lk_phase:"+key] = f'LK_PHASE("{key}")'
    return selected(TOTALS[group].split(), species, PHASES[group], extras)


def source_path(number,p):
    return solution(number,p["initial"],p["pH"],p["pe"],p["tc"],p["patm"])


def grid_input(group, configs):
    text = [deck_header(group)]
    for i,p in enumerate(configs,1):
        text.extend((source_path(i,p), assemblage(i,p["phases"])))
        if group == "ext07a":
            text.append(f"REACTION_PRESSURE {i}\n {p['patm']}\n")
        text.append("END\n")
    return "".join(text)


def path_input(group, config, doses, reagent, *, test_charge=False):
    hdr = deck_header(group)
    src = source_path(1,config)
    if test_charge:
        src = re.sub(r"(?m)^ S\(6\) ([^\r\n]+)$",r" S(6) \1 charge",src)
        return hdr+src+"END\n"
    return (hdr+src+assemblage(1,config["phases"])+f"REACTION 1\n {reagent} 1\n "+
            " ".join(format(x,".17g") for x in doses)+" moles\nINCREMENTAL_REACTIONS false\nEND\n")


def checked_reference(directory, exe, dat, deck, count):
    result = reference(directory, exe, dat, deck)
    if result["exit_code"] != 0 or len(result["rows"]) != count:
        raise RuntimeError(f"{directory.name}: expected {count} rows, got {len(result['rows'])}, "
                           f"exit={result['exit_code']} issues={result['issues'][:10]}")
    return result


def validate_reference_start(cfg, row):
    if (row["state"],row["tc"],row["patm"]) != ("i_soln",cfg["tc"],cfg["patm"]):
        raise ValueError("Unexpected reference initial state or temperature/pressure")
    if abs(row["W"]-1)>1e-12 or abs(row["pH"]-cfg["pH"])>1e-9:
        raise ValueError("Unexpected reference initial water or pH")
    for name,amount in cfg["initial"].items():
        key="total:"+name
        if key not in row:
            key="total:"+name.split("(",1)[0]
        if key in row and not math.isclose(row[key],amount,rel_tol=5e-8,abs_tol=1e-13):
            raise ValueError(f"Reference initial input differs for {name}: {row[key]} versus {amount}")


def get_rows_from_grid(ref, configs):
    rows = []
    for i,(config,start,end) in enumerate(zip(configs,ref["rows"][::2],ref["rows"][1::2],strict=True),1):
        if (start["state"],end["state"],end["tc"],end["patm"]) != ("i_soln","react",config["tc"],config["patm"]):
            raise ValueError(f"Wrong grid alignment {i}: {start['state']} {end['state']} {end['tc']} {end['patm']}")
        validate_reference_start(config,start)
        rows.append(dict(index=i, config=config, initial_ref=start, reference=end))
    return rows


def get_rows_from_path(ref, config, doses, reagent):
    validate_reference_start(config,ref["rows"][0])
    data = [dict(index=0,config=config,initial_ref=ref["rows"][0],reference=ref["rows"][0])]
    for i,(dose,r) in enumerate(zip(doses,ref["rows"][1:],strict=True),1):
        if r["state"]!="react" or r["step"]!=i or not math.isclose(r["dose"],dose,abs_tol=1e-12):
            raise ValueError(f"Wrong reaction step {i}: {r['step']} dose {r['dose']}")
        data.append(dict(index=i,config=config,initial_ref=ref["rows"][0],reference=r,
                         reaction=reagent,dose=dose))
    return data


def ext09_config(exe, dat, origins):
    initial = {"O(0)":.0006,"N(5)":.001,"S(6)":.002,"C(4)":.002,"Ca":.002,
               "Mg":.001,"Na":.005,"Cl":.005}
    cfg = points(25,1,initial,dict(zip(PHASES["ext09"],[[0,0],[0,1],[0,.01],[0,.005],[0,0]])),
                 ph=7.5,pe=13.15)
    oxygen = checked_reference(origins/"ext09_oxygen",exe,dat,
                              deck_header("ext09")+source_path(1,cfg)+"END\n",1)["rows"][0]
    if not math.isclose(oxygen["m:O2"],.0003,rel_tol=1e-8):
        raise ValueError(f"Ext-09 O2 Step 0 mismatch {oxygen['m:O2']}")
    cfg["pe"] = oxygen["pe_O2"]
    # The 1.55 mmol nitrate-exhaustion point resolves the transition between buffers.
    pilot=[.00154,.001545,.00155,.001555,.00156]
    checked_reference(origins/"ext09_nitrate_transition",exe,dat,path_input("ext09",cfg,pilot,"CH2O"),len(pilot)+1)
    doses = [0,.0001,.0003,.0006,.001,.00155,.002,.004,.008,.015,.025,.060]
    return cfg,doses


def ext10_config(tc, exe, dat, origins):
    initial = {"Fe(2)":.005,"Fe(3)":.002,"Al":.005,"Mn(2)":.001,"Cu(2)":.001,
               "Zn":.002,"U(6)":.00005,"Ca":.005,"S(6)":.02,"Cl":.002,"C(4)":.001}
    cfg = points(tc,1,initial,{k:[0,0] for k in PHASES["ext10"]},ph=2.2,pe=11.0)
    charged=checked_reference(origins/f"ext10_{tc}_charge",exe,dat,
                              path_input("ext10",cfg,[],"NaOH",test_charge=True),1)
    cfg["initial"]["S(6)"]=charged["rows"][0]["total:S(6)"]
    pilot_doses=[i*.001 for i in range(0,81)]
    pilot=checked_reference(origins/f"ext10_{tc}_dose_scan",exe,dat,
                            path_input("ext10",cfg,pilot_doses,"NaOH"),len(pilot_doses)+1)
    vals=list(zip(pilot_doses,pilot["rows"][1:],strict=True))
    # Select increasing doses nearest to target pH. Between pilot points
    # interpolate the dose; the final reference always uses a fresh solve.
    doses=[]
    for goal in (2.7,3.4,4.2,5.2,6.2,7.2,8.0,8.75):
        candidates=[(a,r["pH"],b,s["pH"]) for (a,r),(b,s) in zip(vals,vals[1:])
                    if r["pH"]<=goal<=s["pH"] and (not doses or b>doses[-1])]
        if not candidates:
            raise ValueError(f"Ext-10 {tc}: target pH {goal} not bracketed by pilot")
        a,x,b,y=candidates[0]
        dose=(a+(b-a)*(goal-x)/(y-x)) if y>x else b
        if doses and dose<=doses[-1]:
            raise ValueError(f"Ext-10 {tc} dose order")
        doses.append(dose)
    return cfg,doses


def replay(run,exe,dat,all_cases):
    result={}
    with tempfile.TemporaryDirectory(prefix="geochem_ext2_replay_") as temp:
        for c in all_cases:
            source=run/"reference"/c["id"]
            new=reference(Path(temp)/c["id"],exe,dat[c["database"]],
                          (source/"input.pqi").read_text(encoding="utf-8"))
            newpath=Path(temp)/c["id"]/"reference.selected.csv"
            expected=source/"reference.selected.csv"
            version=next((s.strip() for s in (source/"reference.console.txt").read_text(
                encoding="utf-8",errors="replace").splitlines() if "PHREEQC-3.8.6" in s),None)
            result[c["id"]]=dict(exit_code=new["exit_code"],same_bytes=newpath.read_bytes()==expected.read_bytes(),
                                 sha256=sha(expected),pqi_sha256=sha(source/"input.pqi"),version=version)
    dump(run/"reference_recheck.json",result)
    if not all(r["same_bytes"] and r["exit_code"]==0 and r["version"] for r in result.values()):
        raise RuntimeError("Reference replay failed")


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("run_id")
    ap.add_argument("--install",type=Path,default=DEFAULT_INSTALL)
    args=ap.parse_args()
    if not re.fullmatch("[A-Za-z0-9_-]+",args.run_id):
        ap.error("run_id must be a single safe directory name")
    inst=args.install.resolve()
    exe=inst/"bin"/"ClrRelease"/"phreeqc.exe"
    dat={k:inst/"database"/(k+".dat") for k in set(BASE.values())}
    if not exe.is_file():
        ap.error(f"Missing PHREEQC executable: {exe}")
    run=HERE/"runs"/args.run_id
    run.mkdir(parents=True,exist_ok=False)
    out=run/"reference"; out.mkdir()
    origins=run/"pilots"; origins.mkdir()
    git=["git","-c",f"safe.directory={ROOT.as_posix()}","-c","core.excludesFile="]
    head=subprocess.check_output([*git,"rev-parse","HEAD"],cwd=ROOT,text=True).strip()
    changes=subprocess.check_output([*git,"status","--porcelain","--untracked-files=no"],
                                    cwd=ROOT,text=True).splitlines()
    database=compare_database(inst)
    phase_data={}
    for group, names in PHASES.items():
        chosen=json.loads((ROOT/"database"/(BASE[group]+".json")).read_bytes())["phases"]
        rows={x["name"]:x for x in chosen}
        phase_data[group]={name:{field:rows[name].get(field) for field in
            ("formula","analytic","delta_h","Vm","pr_eos")} for name in names}
    dump(run/"provenance.json",dict(git_head=head,working_tree_changes=changes,exe=str(exe),exe_sha256=sha(exe),
         python=sys.version,manifest_sha256=sha(ROOT/"Manifest-v1.12.toml"),
         sources={p.name:sha(p) for p in (ROOT/"src").glob("*.jl")},
         usgs_examples={key:sha(inst/"examples"/key) for key in ["ex7","ex18"]},
         selected_phase_fields=phase_data,database=database))
    cases=[]
    def record(case_id,group,deck,n,parse,mode):
        ref=checked_reference(out/case_id,exe,dat[BASE[group]],deck,n)
        c=dict(id=case_id,group=group,database=BASE[group],mode=mode,issues=ref["issues"],
               totals=TOTALS[group].split(),species=SPECIES[group].split(),phases=PHASES[group],points=parse(ref))
        cases.append(c)
        print(case_id,"PHREEQC",n,"rows",len(ref["issues"]),"warnings",flush=True)
        dump(run/"cases.json",cases)
    for group,configs in grid_specs().items():
        record(group,group,grid_input(group,configs),2*len(configs),
               lambda r:get_rows_from_grid(r,configs),"grid")
    cfg,doses=ext09_config(exe,dat["phreeqc"],origins)
    record("ext09","ext09",path_input("ext09",cfg,doses,"CH2O"),len(doses)+1,
           lambda r:get_rows_from_path(r,cfg,doses,"CH2O"),"path")
    for tc in (25,60):
        cfg,doses=ext10_config(tc,exe,dat["wateq4f"],origins)
        record(f"ext10_{tc}","ext10",path_input("ext10",cfg,doses,"NaOH"),len(doses)+1,
               lambda r:get_rows_from_path(r,cfg,doses,"NaOH"),"path")
    replay(run,exe,dat,cases)
    print(f"{len(cases)}/{len(cases)} archived reference tables reproduced byte for byte",flush=True)


if __name__=="__main__":
    main()
