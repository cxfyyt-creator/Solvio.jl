# PHREEQC 3.8.6 Example 4 Step 0 in mol/kgw (25 °C, pH 4.5).
const EXT_RAIN_INITIAL = Dict(
    "Ca"=>9.580864353428e-6, "Mg"=>1.768678711181e-6, "Na"=>6.133171366488e-6,
    "K"=>9.206715208426e-7, "Cl"=>6.656718505788e-6, "C(4)"=>1.091338009091e-5,
    "S(6)"=>1.353268167009e-5, "N(-3)"=>1.485007640007e-5, "N(5)"=>1.692051974431e-5)
const EXT_PYRITE_PHASES = Dict(
    "Pyrite"=>(0.0,10.0), "Goethite"=>(0.0,10.0), "Calcite"=>(0.0,10.0),
    "CO2(g)"=>(-3.5,10.0), "Gypsum"=>(0.0,0.0))

function ext_rain_problem(loss)
    db = load_database(:phreeqc)
    elements = sort!(collect(keys(EXT_RAIN_INITIAL)))
    independent = compile_system(db; elements, redox_mode=:nonredox)
    initial = speciate(independent, EXT_RAIN_INITIAL; pH=4.5)
    sys = compile_system(db; elements, redox_mode=:free)
    b = zeros(nelements(sys))
    for (i, label) in pairs(independent.elements)
        b[GeoChem._pool_index(sys, label)] += initial.problem.b_elements[i]
    end
    seed = ExtensiveProblem(sys; b_elements=b, B_O=initial.problem.B_O, B_H2O=initial.problem.B_H2O,
                           Q_target=initial.problem.Q_target, pH_prescribed=4.5, redox_supported=true)
    return sys, add_reaction(seed, sys, "H2O" => -loss)
end

function ext_pyrite_problem(dose)
    db = load_database(:phreeqc)
    sys = compile_system(db; elements=["C","Ca","Cl","Fe","Na","S"],
                        phases=collect(keys(EXT_PYRITE_PHASES)), redox_mode=:free)
    pure = compile_system(db; elements=String[], redox_mode=:nonredox)
    initial = speciate(pure, Dict{String,Float64}(); pH=7.0)
    seed = ExtensiveProblem(sys; B_O=initial.problem.B_O, B_H2O=initial.problem.B_H2O,
                           Q_target=initial.problem.Q_target, redox_supported=true,
                           phase_active_mask=falses(nphases(sys)))
    phases = with_phases(seed, sys, EXT_PYRITE_PHASES)
    return sys, add_reaction(phases, sys, Dict("O"=>2dose, "Na"=>dose/2, "Cl"=>dose/2))
end
