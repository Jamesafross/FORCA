# Morris–Lecar: two Hopf points, two folds of cycles, and the period of the cycles.

# 1. AUTO: the labelled points that morris-lecar.auto found, saved in reference.toml
auto = auto_reference(@__DIR__)
auto_hopf = auto_points(auto, "HB")
auto_fold = auto_points(auto, "LPC")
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
    # Forca gives the size of the nearest cycle it computed, not of the one at the fold
    compare(
        "fold of cycles $i: max V",
        fold[i]["max"]["V"],
        auto_fold[i]["MAX V"];
        rtol=1e-3,
        known=true,
    )
end
compare(
    "period at I = 150", value_at(cycles, "period", 150.0), auto_150["period"]; rtol=1e-3
)
