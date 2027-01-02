# Morris–Lecar: two Hopf points, two folds of cycles, and the period of the cycles. Then with
# class I parameters, where the cycles end at a SNIC or a homoclinic orbit, and a canard
# explosion.

# 1. AUTO: the labelled points that morris-lecar.auto found, saved in reference.toml
auto = auto_reference(@__DIR__)
auto_hopf = auto_points(auto, "HB"; branch=1)
auto_fold = auto_points(auto, "LPC"; branch=2)
auto_150 = only(auto_points(auto, "UZ"; branch=2))         # the cycle at I = 150

# 2. Forca: the same as `forca continue morris-lecar`, in one parameter
forca = run_forca("morris-lecar", "continuation.param2=\"\"")
hopf = forca_points(forca, "hopf")
fold = forca_points(forca, "fold_of_cycles")
cycles = forca["branches"]["cycle_H1"]

# 3. Compare: a name, Forca's number, AUTO's number, and the largest relative difference
# allowed. Points are in order of I.
compare("number of Hopf points", length(hopf), length(auto_hopf); rtol=0)
for i in 1:2
    compare("Hopf $i: I", hopf[i]["param"], auto_hopf[i]["I"]; rtol=1e-6)
    compare("Hopf $i: V", hopf[i]["state"]["V"], auto_hopf[i]["V"]; rtol=1e-5)
    compare("Hopf $i: w", hopf[i]["state"]["w"], auto_hopf[i]["w"]; rtol=1e-5)
end
for i in 1:2
    compare("fold of cycles $i: I", fold[i]["param"], auto_fold[i]["I"]; rtol=1e-5)
    compare(
        "fold of cycles $i: max V", fold[i]["max"]["V"], auto_fold[i]["MAX V"]; rtol=1e-3
    )
end
compare(
    "period at I = 150", value_at(cycles, "period", 150.0), auto_150["period"]; rtol=1e-3
)

# 4. Class I, `forca continue morris-lecar-class1`, for three values of phi. AUTO's branches are
# 11, 21 and 31 for the steady states, and one more for the cycles (see morris-lecar.auto).
function class1(number, phi, overrides...)
    f = run_forca("morris-lecar-class1", "phi=$phi", overrides...)
    hopf, auto_hopf = forca_points(f, "hopf"), auto_points(auto, "HB"; branch=number)
    compare("phi = $phi: Hopf points", length(hopf), length(auto_hopf); rtol=0)
    for (h, a) in zip(hopf, auto_hopf)
        compare("phi = $phi: Hopf I", h["param"], a["I"]; rtol=1e-6)
    end
    return f, f["branches"]["cycle_H$(length(hopf))"]
end
function canards(cycle)
    return filter(a -> a["type"] == "canard_explosion", get(cycle, "abrupt_growth", []))
end
# the fold of the steady states within the range of Forca, and the first fold of cycles
auto_steady_fold(number) = first(auto_points(auto, "LP"; branch=number))["I"]
auto_cycle_fold(number) = first(auto_points(auto, "LPC"; branch=number))["I"]

# phi = 0.06667: a SNIC, at the fold of the steady states
forca, cycles = class1(11, 0.06667)
fold, snic = only(forca_points(forca, "fold_of_cycles")), only(forca_points(forca, "snic"))
compare("fold of cycles: I", fold["param"], auto_cycle_fold(12); rtol=1e-5)
compare("SNIC: I", snic["param"], auto_steady_fold(11); rtol=1e-6)
at_500 = value_at(Dict("param" => cycles["period"], "I" => cycles["param"]), "I", 500.0)
auto_500 = first(auto_points(auto, "UZ"; branch=12))        # the cycle of period 500
compare("I at period 500", at_500, auto_500["I"]; rtol=1e-3)
compare("SNIC: homoclinic orbits", length(forca_points(forca, "homoclinic")), 0; rtol=0)
compare("SNIC: canard explosions", length(canards(cycles)), 0; rtol=0)

# phi = 0.23: a homoclinic orbit. AUTO's I is that at a period of 250, where it has settled
forca, cycles = class1(21, 0.23)
fold = only(forca_points(forca, "fold_of_cycles"))
homoclinic = only(forca_points(forca, "homoclinic"))
compare("fold of cycles: I", fold["param"], auto_cycle_fold(22); rtol=1e-5)
auto_end = only(auto_points(auto, "UZ"; branch=22))
compare("homoclinic orbit: I", homoclinic["param"], auto_end["I"]; rtol=1e-5)
compare("homoclinic: SNICs", length(forca_points(forca, "snic")), 0; rtol=0)
compare("homoclinic: canards", length(canards(cycles)), 0; rtol=0)

# phi = 0.005: a canard explosion. Only its position is compared: the size of the cycles is
# not well defined in it. Forca has to refine its mesh to get through, and needs short steps along the
# steady states: the first Hopf point is so close to the fold that steps of 1 pass over both.
forca, cycles = class1(31, 0.005, "continuation.dsmax_po=0.3", "continuation.dsmax=0.1")
compare("canard explosions", length(canards(cycles)), 1; rtol=0)
compare(
    "canard: branch points",
    length(forca_points(forca, "branch_point_of_cycles")),
    0;
    rtol=0,
)
auto_canard = first(auto_points(auto, "UZ"; branch=32))     # the first cycle of period 250
compare("canard explosion: I", only(canards(cycles))["param"], auto_canard["I"]; rtol=1e-5)
