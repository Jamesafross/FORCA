# FitzHugh–Nagumo: two Hopf points, two folds of cycles, and the period of the cycles.
# At epsilon = 0.3: at 0.08 the cycles grow too abruptly for AUTO to place the folds reliably

# 1. AUTO: the labelled points that fitzhugh-nagumo.auto found, saved in reference.toml
auto = auto_reference(@__DIR__)
auto_hopf = auto_points(auto, "HB")
auto_fold = auto_points(auto, "LPC")
auto_mid = only(auto_points(auto, "UZ"; branch=2))      # the cycle at I = 0.875

# 2. Forca
forca = run_forca("fitzhugh-nagumo", "epsilon=0.3", "continuation.param2=\"\"")
hopf = forca_points(forca, "hopf")
# the cycles from the first Hopf point, as in AUTO (Forca also follows them from the second)
fold = filter(q -> q["branch"] == "cycle_H1", forca_points(forca, "fold_of_cycles"))
doublings = forca_points(forca, "period_doubling")      # impossible with two variables
cycles = forca["branches"]["cycle_H1"]

# 3. Compare, in order of I
compare("number of Hopf points", length(hopf), length(auto_hopf); rtol=0)
# 2, not all of AUTO's: its third is where the cycles shrink onto the second Hopf point
compare("number of folds of cycles", length(fold), 2; rtol=0)
compare("number of period doublings", length(doublings), 0; rtol=0)
for i in 1:2
    compare("Hopf $i: I", hopf[i]["param"], auto_hopf[i]["I"]; rtol=1e-6)
    compare("Hopf $i: v", hopf[i]["state"]["v"], auto_hopf[i]["v"]; rtol=1e-5)
    compare("Hopf $i: w", hopf[i]["state"]["w"], auto_hopf[i]["w"]; rtol=1e-5)
    compare("fold of cycles $i: I", fold[i]["param"], auto_fold[i]["I"]; rtol=1e-5)
    compare(
        "fold of cycles $i: max v", fold[i]["max"]["v"], auto_fold[i]["MAX v"]; rtol=1e-3
    )
end
compare(
    "period at I = 0.875", value_at(cycles, "period", 0.875), auto_mid["period"]; rtol=1e-3
)
