# Cusp normal form, x' = h + rx - x³: folds on the curve 27h² = 4r³, whose two halves meet in
# a cusp at h = r = 0

cfg = load_config(
    joinpath(ROOT, "examples", "params", "cusp.toml");
    overrides=[
        "continuation.vary=h,r", "continuation.range=[-2,2]", "continuation.range2=[-1,2]"
    ],
    results_root=mktempdir(),
)
map = only(redirect_stdout(() -> run_two_par(cfg), devnull))
fold = only(map.curves)
h, r = [q.p[1] for q in fold.points], [q.p[2] for q in fold.points]
@test fold.type == :fold
@test minimum(h) < -1 && maximum(h) > 1                 # both halves, through the cusp
@test 27 .* h .^ 2 ≈ 4 .* r .^ 3 atol = 1e-6
cusp = only(q for q in map.points if q.label == "CP")
@test all(abs.(cusp.p) .< 1e-3)
