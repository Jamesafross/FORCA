# Wilson–Cowan at Q = -0.5: the rest state folds twice, and only one Hopf point is left.

# 1. AUTO: the labelled points that wilson-cowan.auto found, saved in reference.toml
auto = auto_reference(@__DIR__)
auto_hopf = auto_points(auto, "HB")
auto_fold = auto_points(auto, "LP")

# 2. Forca: the same as `forca continue wilson-cowan Q=-0.5`, in one parameter
forca = run_forca("wilson-cowan", "Q=-0.5", "continuation.param2=\"\"")
hopf = forca_points(forca, "hopf")
fold = sort(forca_points(forca, "fold"); by=q -> -q["param"])      # AUTO's order

# 3. Compare. At a fold the state changes with the square root of the distance in P, so E is
# known less well than P.
compare("number of folds", length(fold), length(auto_fold); rtol=0)
# Forca jumps from the lower to the upper steady state near the first fold: it reports a Hopf
# point at P = 0.94 that is not there, and finds the real one twice
compare("number of Hopf points", length(hopf), length(auto_hopf); rtol=0, known=true)
for i in 1:2
    compare("fold $i: P", fold[i]["param"], auto_fold[i]["P"]; rtol=1e-6)
    compare("fold $i: E", fold[i]["state"]["E"], auto_fold[i]["E"]; rtol=1e-3)
end
# solving for the Hopf point to 14 digits gives P = 1.5826687151, as AUTO does; Forca halves
# its last step a few times, which leaves about 3e-6
compare("Hopf: P", hopf[end]["param"], auto_hopf[1]["P"]; rtol=1e-6, known=true)
compare("Hopf: E", hopf[end]["state"]["E"], auto_hopf[1]["E"]; rtol=1e-5)
