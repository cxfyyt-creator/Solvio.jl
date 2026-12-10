using GeoChem
using Printf

function certify(system, result, description, expected)
    result.converged || error(result.infeasible_reason)
    sensitivity = implicit_sensitivity(system, result)
    status = sensitivity.certificate.status
    status === expected || error("Expected $expected for $description, got $status")
    if sensitivity.certificate.smooth
        t_index = param_index(sensitivity.param_map, :tc)
        @printf("%-26s %-21s d(pH)/dT = % .4e per °C\n", description, status, sensitivity.dpH_du[t_index])
    else
        @printf("%-26s %-21s equilibrium retained, derivative unavailable\n", description, status)
    end
end

pitzer = compile_system(load_database(:pitzer); elements=["Na", "Cl"], redox_mode=:nonredox)
rich = speciate(pitzer, Dict("Na"=>3.0, "Cl"=>3.0); tc=25.0, patm=50.0)
certify(pitzer, equilibrate(pitzer, add_reaction(rich, pitzer, Dict{String,Float64}()); x0=rich.x),
    "3 mol/kgw Pitzer", :smooth)

database = load_database(:phreeqc)
salt = compile_system(database; elements=["Na", "Cl"], redox_mode=:free)
dilute = speciate(salt, Dict("Na"=>0.1, "Cl"=>0.1); tc=25.0, patm=50.0)
certify(salt, equilibrate(salt, add_reaction(dilute, salt, Dict{String,Float64}()); x0=dilute.x),
    "Unresolved free pe", :reduced_smooth)

gypsum = compile_system(database; elements=["Ca", "S(6)"], phases=["Gypsum"], redox_mode=:free)
water = speciate(gypsum, Dict{String,Float64}(); pe=4.0)
# Search for the inventory at which completely dissolved gypsum just reaches SI = 0.
lo, hi = 0.015, 0.0165
function dissolved_at(stock)
    result = equilibrate(gypsum, add_reaction(water, gypsum, "CaSO4:2H2O"=>stock))
    result.converged || error(result.infeasible_reason)
    return result
end
for _ in 1:38
    mid = (lo + hi) / 2
    if only(dissolved_at(mid).phase_si) > 0
        global hi = mid
    else
        global lo = mid
    end
end
critical = (lo + hi) / 2
boundary = with_phases(water, gypsum, Dict("Gypsum"=>(0.0, critical)))
certify(gypsum, equilibrate(gypsum, boundary; x0=dissolved_at(critical).x),
    "Gypsum exhaustion", :degenerate_boundary)
