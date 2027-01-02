# Next-generation neural mass, Figure 5 of Coombes & Byrne (arXiv 1607.06251): the isola of limit
# cycles. Both programs start from a cycle simulated at etaI = 25 and go round once, AUTO in the
# synchrony Z of the two populations, Forca in their firing rate and mean voltage.

# In a `let`, because the names that the other tests use are still there.
let
    # 1. AUTO: the labelled points that neural-mass.auto found, saved in reference.toml
    auto = auto_reference(@__DIR__)
    auto_fold = sort(auto_points(auto, "LPC"); by=q -> q["etaI"])
    auto_unstable, auto_stable = auto_points(auto, "UZ")       # at etaI = 25, on the way round

    # 2. Forca: the same as `forca continue cycle neural-mass --from set`
    file = Forca.CLI.find_params("neural-mass")
    cfg = load_config(file; overrides=["continuation.from=set"], results_root=mktempdir())
    forca = results_dict(redirect_stdout(() -> run_continue(cfg, :cycle), devnull))
    isola = forca["branches"]["cycle_C1"]
    fold = forca_points(forca, "fold_of_cycles")

    # 3. Compare
    compare("the branch is closed", isola["closed"], 1; rtol=0)
    compare(
        "number of bifurcations",
        count(q -> q["branch"] == "cycle_C1", values(forca["points"])),
        2;
        rtol=0,
    )
    compare("number of folds of cycles", length(fold), length(auto_fold); rtol=0)
    for i in 1:2
        compare(
            "fold of cycles $i: etaI", fold[i]["param"], auto_fold[i]["etaI"]; rtol=1e-5
        )
    end
    # the stable and the unstable cycle at etaI = 25: the branch passes it twice
    p, stable = isola["param"], isola["stable"]
    passes = findall(
        i -> (p[i] - 25) * (p[i + 1] - 25) <= 0 && p[i] != 25, 1:(length(p) - 1)
    )
    share = [(25 - p[i]) / (p[i + 1] - p[i]) for i in passes]
    at_25 = [
        (stable[i], (1 - s) * isola["period"][i] + s * isola["period"][i + 1]) for
        (i, s) in zip(passes, share)
    ]
    compare("passes of etaI = 25", length(at_25), 2; rtol=0)
    period(which) = only(T for (is_stable, T) in at_25 if is_stable == which)
    compare("stable cycle: period", period(true), auto_stable["period"]; rtol=1e-3)
    compare("unstable cycle: period", period(false), auto_unstable["period"]; rtol=1e-3)
end
