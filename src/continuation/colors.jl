# colors.jl
# The colours of the bifurcation diagrams: the sets that `colors` in `diagram` chooses from.

# Lines are a pair, stable and unstable. `patterns` are the branches of a PDE, in their order.
# app/diagram.py has a copy (test/continuation/continuation.jl checks that they agree).
# Marked points keep off the colours of the lines that they lie on.
const DIAGRAM_COLORS = Dict(
    # stable: steady states red, cycles green; unstable: steady states black, cycles blue
    "xpp" => (;
        steady=("#dd2c2c", "#000000"),
        cycle=("#00a62b", "#2f5fe0"),
        doubled=("#00a62b", "#2f5fe0"),
        pattern="#e0822d",
        wave="#7a4fb5",
        patterns=["#2f5fe0", "#e0822d", "#7a4fb5", "#00a62b", "#c2188f"],
        points=Dict(
            "hopf" => "#c2188f",
            "fold" => "#e6a700",
            "bp" => "#6b6b6b",
            "turing" => "#a8480a",
            "turing_hopf" => "#5b2d91",
            "short_wave" => "#9a9a9a",
            "local" => "#795548",
            "fold_po" => "#e6a700",
            "pd" => "#00a3a3",
            "ns" => "#795548",
            "snic" => "#c2188f",
            "homoclinic" => "#c2188f",
        ),
    ),
    # steady states black and cycles red; only the line shows what is stable
    "forca" => (;
        steady=("#000000", "#000000"),
        cycle=("#d1495b", "#d1495b"),
        doubled=("#e0822d", "#e0822d"),
        pattern="#2a78d6",
        wave="#7a4fb5",
        patterns=["#ff0000", "#0000ff", "#800080", "#ffa500", "#008000"],
        points=Dict(
            "hopf" => "#ff0000",
            "fold" => "#008000",
            "bp" => "#ffa500",
            "turing" => "#0000ff",
            "turing_hopf" => "#800080",
            "short_wave" => "#808080",
            "local" => "#a52a2a",
            "fold_po" => "#008000",
            "pd" => "#e0822d",
            "ns" => "#a52a2a",
            "snic" => "#d1495b",
            "homoclinic" => "#d1495b",
        ),
    ),
    # the colours of Okabe and Ito, which also differ for the colour-blind
    "colour-blind" => (;
        steady=("#000000", "#767676"),
        cycle=("#0072b2", "#d55e00"),
        doubled=("#0072b2", "#d55e00"),
        pattern="#009e73",
        wave="#cc79a7",
        patterns=["#0072b2", "#d55e00", "#009e73", "#cc79a7", "#56b4e9"],
        points=Dict(
            "hopf" => "#e69f00",
            "fold" => "#56b4e9",
            "bp" => "#767676",
            "turing" => "#006b4e",
            "turing_hopf" => "#a3447a",
            "short_wave" => "#9a9a9a",
            "local" => "#767676",
            "fold_po" => "#56b4e9",
            "pd" => "#e69f00",
            "ns" => "#767676",
            "snic" => "#e69f00",
            "homoclinic" => "#e69f00",
        ),
    ),
)

# The set of colours that `colors` in `diagram` names
function diagram_colors(cfg::AbstractDict)
    name = string(get(_section(cfg, "diagram"), "colors", "xpp"))
    haskey(DIAGRAM_COLORS, name) || error(
        "diagram.colors must be \"xpp\", \"forca\" or \"colour-blind\", got \"$name\""
    )
    return DIAGRAM_COLORS[name]
end

# The colour of a marked point, by the name or the type of its bifurcation
function point_color(colors, kind)
    return get(colors.points, kind in (:real, "real") ? "bp" : String(kind), "#000000")
end
