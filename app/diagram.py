"""Interactive XPP/AUTO-style bifurcation diagrams (Plotly), drawn from the CSV files of `forca continue`.

Same conventions as Forca's own diagram.png:
  steady states: stable thick solid, unstable thin dashed
  limit cycles: max and min over the orbit (or amplitude), stable filled
  circles, unstable open circles
  static patterns (continue pattern / all) and travelling waves (continue wave): max and min, stable solid, unstable dotted
  special points: HB, LP, BP; LPC, PD, NS on cycles; T1, H1, F1 … of `continue all`
  2-parameter panel: LP (fold) and HB (Hopf) curves, curves from codim-2
  points, codim-2 points BT, CP, GH, ZH, HH

Three kinds of results folder:
  continue steady-state: equilibria.csv, special_points.csv, periodic_orbits.csv,
      orbit_points.csv (+ codim2_curves.csv, codim2_points.csv with param2)
  continue all / pattern / cycle: steady.csv, points.csv, pattern_<point>.csv,
      cycle_<point>.csv
  continue two-par: curves.csv, points.csv, regions.csv, set.csv (read by read_two_par)
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go

# The sets of colours to choose from, each pair stable and unstable: a copy of DIAGRAM_COLORS in src/continuation/colors.jl
# (test/continuation/continuation.jl checks that they agree)
DIAGRAM_COLORS = {
    "xpp": {
        "steady": ["#dd2c2c", "#000000"], "cycle": ["#00a62b", "#2f5fe0"], "pattern": "#e0822d", "wave": "#7a4fb5",
        "points": {"hopf": "#c2188f", "fold": "#e6a700", "bp": "#6b6b6b", "turing": "#a8480a", "turing_hopf": "#5b2d91",
                   "short_wave": "#9a9a9a", "local": "#795548", "fold_po": "#e6a700", "pd": "#00a3a3", "ns": "#795548", "snic": "#c2188f", "homoclinic": "#c2188f"},
    },
    "forca": {
        "steady": ["#000000", "#000000"], "cycle": ["#d1495b", "#d1495b"], "pattern": "#2a78d6", "wave": "#7a4fb5",
        "points": {"hopf": "#ff0000", "fold": "#008000", "bp": "#ffa500", "turing": "#0000ff", "turing_hopf": "#800080",
                   "short_wave": "#808080", "local": "#a52a2a", "fold_po": "#008000", "pd": "#e0822d", "ns": "#a52a2a", "snic": "#d1495b", "homoclinic": "#d1495b"},
    },
    "colour-blind": {
        "steady": ["#000000", "#767676"], "cycle": ["#0072b2", "#d55e00"], "pattern": "#009e73", "wave": "#cc79a7",
        "points": {"hopf": "#e69f00", "fold": "#56b4e9", "bp": "#767676", "turing": "#006b4e", "turing_hopf": "#a3447a",
                   "short_wave": "#9a9a9a", "local": "#767676", "fold_po": "#56b4e9", "pd": "#e69f00", "ns": "#767676", "snic": "#e69f00", "homoclinic": "#e69f00"},
    },
}
POINT_LABELS = {"hopf": "HB", "fold": "LP", "bp": "BP", "fold_po": "LPC", "pd": "PD", "ns": "NS", "snic": "SNIC", "homoclinic": "HOM",
                "bt": "BT", "cusp": "CP", "gh": "GH", "zh": "ZH", "hh": "HH"}
CURVE_STYLE = {"fold": ("solid", "LP (fold)"), "hopf": ("solid", "HB (Hopf)"),
               "switched": ("dash", "from codim-2 point")}
STABLE_TOL = 1e-6   # growth rates below this count as stable (sliding a pattern has growth ~0)


def _csv(path: Path):
    try:
        return pd.read_csv(path)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return None


@dataclass
class Diagram:
    """The tables of one continuation results folder."""

    folder: Path
    kind: str                      # "steady-state" or "branches"
    param1: str
    param2: str | None
    variables: list[str]           # what the vertical axis can show
    steady: pd.DataFrame           # branch, param1, variables…, stable
    points: list[tuple[str, str, float, dict]] = field(default_factory=list)  # (label, kind, x, {var: y})
    cycles: list[pd.DataFrame] = field(default_factory=list)                  # param1, v_max, v_min, period, stable
    cycle_points: list[tuple[str, str, float, dict]] = field(default_factory=list)
    patterns: list[tuple[str, pd.DataFrame]] = field(default_factory=list)    # (point, param1, v_min, v_max, stable)
    waves: list[tuple[str, pd.DataFrame]] = field(default_factory=list)       # the same, and speed
    line: pd.DataFrame | None = None   # the two ends (rows) if a second parameter moves with param1
    codim2_curves: pd.DataFrame | None = None
    codim2_points: pd.DataFrame | None = None


def read(folder: Path) -> Diagram | None:
    """The diagram of a results folder of `forca continue`, or None if it holds none."""
    folder = Path(folder)
    eq = _csv(folder / "equilibria.csv")
    if eq is not None:
        p1 = eq.columns[1]
        variables = list(eq.columns[2:-1])
        d = Diagram(folder, "steady-state", p1, None, variables, eq.assign(stable=eq["stable"].astype(bool)))
        sp = _csv(folder / "special_points.csv")
        if sp is not None:
            d.points = [(label(t), t, x, {v: r[v] for v in variables}) for t, x, (_, r) in zip(sp["type"], sp[p1], sp.iterrows())]
        po = _csv(folder / "periodic_orbits.csv")
        if po is not None and len(po):
            d.cycles = [g.assign(stable=g["stable"].astype(bool)) for _, g in po.groupby("orbit", sort=False)]
        op = _csv(folder / "orbit_points.csv")
        if op is not None:
            d.cycle_points = [(label("fold_po" if t == "fold" else t), "fold_po" if t == "fold" else t, x,
                               {v: (r[f"{v}_max"], r[f"{v}_min"]) for v in variables})
                              for t, x, (_, r) in zip(op["type"], op[p1], op.iterrows())]
        c2 = _csv(folder / "codim2_curves.csv")
        if c2 is not None:
            d.param2, d.codim2_curves, d.codim2_points = c2.columns[3], c2, _csv(folder / "codim2_points.csv")
        return d

    st = _csv(folder / "steady.csv")
    if st is None:
        return None
    p1 = st.columns[1]
    variables = list(st.columns[2:-1])
    d = Diagram(folder, "branches", p1, None, variables, st.assign(stable=st["growth"] < STABLE_TOL))
    d.line = _csv(folder / "line.csv")
    pts = _csv(folder / "points.csv")
    if pts is not None:
        d.points = [(str(r["point"]), str(r["type"]), r[p1], {v: r[v] for v in variables if v in r}) for _, r in pts.iterrows()]
    for f in sorted(folder.glob("cycle_*.csv")):
        c = _csv(f)
        if c is not None and len(c):
            d.cycles.append(c.rename(columns={c.columns[0]: p1}).assign(stable=c["stable"].astype(bool)))
    cp = _csv(folder / "limit_cycle_points.csv")
    if cp is not None:
        d.cycle_points = [(label("fold_po" if t == "fold" else t), "fold_po" if t == "fold" else t, x,
                           {v: (r[f"{v}_max"], r[f"{v}_min"]) for v in variables})
                          for t, x, (_, r) in zip(cp["type"], cp[p1], cp.iterrows())]
    for f in sorted(folder.glob("pattern_*.csv")):
        pt = _csv(f)
        if pt is not None and len(pt):
            growth = pt["pattern_growth"].reset_index(drop=True)     # known at some of the points; the others take the nearest
            known = growth.index[growth.notna()].to_numpy()
            if not len(known):
                continue
            pt["pattern_growth"] = [growth[known[abs(known - i).argmin()]] for i in range(len(pt))]
            d.patterns.append((f.stem[len("pattern_"):], pt.rename(columns={pt.columns[0]: p1}).assign(stable=pt["pattern_growth"] < STABLE_TOL)))
    for f in sorted(folder.glob("wave_*.csv")):
        if f.stem.startswith(("wave_profile_", "wave_changes_")):
            continue
        w = _csv(f)
        if w is not None and len(w):
            d.waves.append((f.stem[len("wave_"):], w.rename(columns={w.columns[0]: p1}).assign(stable=w["stable"].astype(bool))))
    return d


def label(kind: str) -> str:
    return POINT_LABELS.get(kind, kind.upper())


def _layout(fig, xlabel, ylabel, title):
    fig.update_layout(
        title=title, template="simple_white", height=520, margin=dict(l=60, r=20, t=50, b=50),
        xaxis_title=xlabel, yaxis_title=ylabel, legend=dict(orientation="h", y=-0.18), hovermode="closest",
    )
    fig.update_xaxes(mirror=True, showline=True)
    fig.update_yaxes(mirror=True, showline=True)
    return fig


def _runs(stable):
    """(start, stop) of the runs of equal stability, each extended by one point so the lines join up."""
    i, n = 0, len(stable)
    while i < n:
        j = i
        while j + 1 < n and stable[j + 1] == stable[i]:
            j += 1
        yield i, min(j + 1, n - 1), bool(stable[i])
        i = j + 1


def _line(fig, x, y, name, color, width, dash, shown, hover):
    fig.add_trace(go.Scatter(x=x, y=y, mode="lines", name=name, legendgroup=name, showlegend=name not in shown,
                             line=dict(color=color, width=width, dash=dash), hovertemplate=hover + f"<extra>{name}</extra>"))
    shown.add(name)


def one_parameter(d: Diagram, y: str, orbits: str = "maxmin", labels: bool = True, colors: str = "xpp") -> go.Figure:
    """The 1-parameter diagram of variable `y`; orbits = "maxmin", "amplitude" or "none"; `colors` of DIAGRAM_COLORS."""
    look = DIAGRAM_COLORS[colors]
    p1 = d.param1
    hover = f"{p1}=%{{x:.5g}}<br>{y}=%{{y:.5g}}"
    fig, shown = go.Figure(), set()
    for _, br in d.steady.groupby("branch", sort=False):
        x, v, st = br[p1].to_numpy(), br[y].to_numpy(), br["stable"].to_numpy()
        for a, b, stable in _runs(st):
            _line(fig, x[a:b + 1], v[a:b + 1], "stable steady state" if stable else "unstable steady state",
                  look["steady"][0 if stable else 1], 3 if stable else 1.2, "solid" if stable else "dash", shown, hover)

    if orbits != "none":
        for c in d.cycles:
            if f"{y}_max" not in c:
                continue
            ys = ([(c[f"{y}_max"], "max"), (c[f"{y}_min"], "min")] if orbits == "maxmin"
                  else [(c[f"{y}_max"] - c[f"{y}_min"], "max − min")])
            for stable, color in zip((True, False), look["cycle"]):
                mask = c["stable"] == stable
                if not mask.any():
                    continue
                name = "stable limit cycle" if stable else "unstable limit cycle"
                for vals, what in ys:
                    fig.add_trace(go.Scatter(
                        x=c.loc[mask, p1], y=vals[mask], mode="markers", name=name, legendgroup=name,
                        showlegend=name not in shown,
                        marker=dict(size=5, color=color if stable else "white", line=dict(color=color, width=1.2)),
                        customdata=c.loc[mask, "period"],
                        hovertemplate=f"{p1}=%{{x:.5g}}<br>{y} {what}=%{{y:.5g}}<br>period=%{{customdata:.5g}}<extra>{name}</extra>"))
                    shown.add(name)
        for point, pt, name, color in [(*q, "pattern", look["pattern"]) for q in d.patterns] + [(*q, "travelling wave", look["wave"]) for q in d.waves]:
            if f"{y}_max" not in pt:
                continue
            x = pt[p1].to_numpy()
            sides = ([pt[f"{y}_max"].to_numpy(), pt[f"{y}_min"].to_numpy()] if orbits == "maxmin"
                     else [(pt[f"{y}_max"] - pt[f"{y}_min"]).to_numpy()])
            for a, b, stable in _runs(pt["stable"].to_numpy()):
                for v in sides:
                    _line(fig, x[a:b + 1], v[a:b + 1], f"stable {name}" if stable else f"unstable {name}",
                          color, 2.5 if stable else 1.2, "solid" if stable else "dot", shown,
                          f"{point}: " + hover)

    pts = [(lab, kind, x, vals[y]) for lab, kind, x, vals in d.points if y in vals]
    if orbits != "none":
        for lab, kind, x, vals in d.cycle_points:
            if y in vals:
                hi, lo = vals[y]
                pts.append((lab, kind, x, hi if orbits == "maxmin" else hi - lo))
    _add_points(fig, pts, labels, p1, y, look["points"])
    ylab = f"{y}   (cycles and patterns: max − min)" if orbits == "amplitude" else y
    xlab = p1
    if d.line is not None and len(d.line) == 2:
        p2 = d.line.columns[1]
        (x1, y1), (x2, y2) = d.line.to_numpy()
        slope = (y2 - y1) / (x2 - x1)
        y0 = y1 - slope * x1
        xlab = f"{p1}   (with {p2} = {y0:.4g} {'+' if slope >= 0 else '−'} {abs(slope):.4g} × {p1})"
        for t in fig.data:       # the hover text gives both parameters
            t.hovertext = [f"{p2}={y0 + slope * float(x):.5g}" for x in t.x]
            t.hovertemplate = re.sub(r"(%\{x:[^}]*\})", r"\1<br>%{hovertext}", t.hovertemplate, count=1)
    return _layout(fig, xlab, ylab, "Bifurcation diagram")


def two_parameter(d: Diagram, labels: bool = True, colors: str = "xpp") -> go.Figure | None:
    """The 2-parameter diagram (fold and Hopf curves), or None without a second parameter."""
    if d.param2 is None:
        return None
    p1, p2 = d.param1, d.param2
    fig, shown = go.Figure(), set()
    c2 = d.codim2_curves
    if c2 is not None and len(c2):
        for (kind, _), cv in c2.groupby(["kind", "curve"], sort=False):
            dash, name = CURVE_STYLE.get(kind, ("dot", kind))
            color = DIAGRAM_COLORS[colors]["points"].get(kind, "purple" if kind == "switched" else "gray")
            _line(fig, cv[p1], cv[p2], name, color, 2, dash, shown, f"{p1}=%{{x:.5g}}<br>{p2}=%{{y:.5g}}")
    cp = d.codim2_points
    pts = [] if cp is None or not len(cp) else [(label(t), t, a, b) for t, a, b in zip(cp["type"], cp[p1], cp[p2])]
    _add_points(fig, pts, labels, p1, p2)
    return _layout(fig, p1, p2, "Two-parameter diagram")


def _add_points(fig, points, labels, xname, yname, colors={}):
    if not points:
        return
    texts, kinds, xs, ys = zip(*points)
    fig.add_trace(go.Scatter(
        x=xs, y=ys, mode="markers+text" if labels else "markers", name="special points",
        text=texts, textposition="top right",
        marker=dict(size=9, color=[colors.get("bp" if k == "real" else k, "black") for k in kinds]),
        hovertemplate=f"%{{text}}<br>{xname}=%{{x:.6g}}<br>{yname}=%{{y:.6g}}<extra></extra>"))


# ---- forca continue two-par -------------------------------------------------

def warnings(folder: Path) -> list[str]:
    """What the run says it may have missed: the lines "Warning: ..." of its summary."""
    summary = folder / "summary.txt"
    lines = summary.read_text(errors="replace").splitlines() if summary.is_file() else []
    return [line.removeprefix("Warning: ") for line in lines if line.startswith("Warning: ")]


TWO_PAR_STYLE = {"turing": ("blue", "solid", "Turing"), "hopf": ("red", "dash", "Hopf"),
                 "turing_hopf": ("purple", "dashdot", "Turing–Hopf"), "fold": ("green", "solid", "saddle-node"),
                 "real": ("orange", "dot", "branch point"), "pattern_fold": ("#2a78d6", "dot", "saddle-node of patterns")}
# One numeral for each region name, the same in every figure: a copy of REGION_NUMERALS in src/continuation/two_par/regions.jl
# (test/two_par.jl checks that they agree). Other names take VIII, IX, ... in alphabetical order.
REGION_NUMERALS = {"Uniform state": "I", "Steady state stable": "I", "Bistability": "II", "Perhaps bistable": "II?", "Turing": "III",
                   "Turing + bulk oscillation": "IV", "Bulk oscillation": "V", "Oscillation (Hopf)": "V",
                   "Waves": "VI", "Steady state unstable": "VII"}
MORE_NUMERALS = ["VIII", "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI", "XVII", "XVIII", "XIX", "XX"]


@dataclass
class TwoPar:
    """The onset curves of a `forca continue two-par` folder."""

    folder: Path
    param1: str
    param2: str
    curves: pd.DataFrame            # dimension, curve, type, param1, param2, k, omega
    points: pd.DataFrame | None     # dimension, label, name, param1, param2, k, omega, curves
    set: tuple[float, float] | None
    regions: pd.DataFrame | None = None   # dimension, param1, param2, region (a grid of cells)
    labels: pd.DataFrame | None = None    # dimension, param1, param2, region, style (across, turned, arrow)


    @property
    def box(self) -> tuple[tuple[float, float], tuple[float, float]]:
        """The ranges of the two parameters."""
        out = []
        for name in (self.param1, self.param2):
            if self.regions is not None and len(self.regions):   # centres of cells: half a cell more on each side
                v = sorted(self.regions[name].unique())
                half = (v[1] - v[0]) / 2 if len(v) > 1 else 0.0
                digits = 9 - math.floor(math.log10(max(half, 1e-300)))        # 0, not -7e-18 or -0
                out.append((round(float(v[0] - half), digits) + 0.0, round(float(v[-1] + half), digits)))
            else:
                out.append((float(self.curves[name].min()), float(self.curves[name].max())))
        return out[0], out[1]


def read_two_par(folder: Path) -> TwoPar | None:
    """The curves of a results folder of `forca continue two-par`, or None if it holds none."""
    folder = Path(folder)
    cv = _csv(folder / "curves.csv")
    if cv is None or "curve" not in cv.columns:
        return None
    s = _csv(folder / "set.csv")
    return TwoPar(folder, cv.columns[3], cv.columns[4], cv, _csv(folder / "points.csv"),
                  None if s is None or not len(s) else (float(s.iloc[0, 0]), float(s.iloc[0, 1])),
                  _csv(folder / "regions.csv"), _csv(folder / "region_labels.csv"))


REGION_COLORS = {"Uniform state": "#eceef2", "Steady state stable": "#eceef2", "Bistability": "#b3dcc0", "Perhaps bistable": "#dfeee2",
                 "Turing": "#f8d982", "Bulk oscillation": "#b9d3f0", "Oscillation (Hopf)": "#b9d3f0",
                 "Turing + bulk oscillation": "#e9a594", "Waves": "#d2bfe8", "Steady state unstable": "#f6cfae",
                 "uniform state gone": "#ffffff", "steady state gone": "#ffffff"}
SPARE_REGION_COLORS = ["#a8dcd6", "#e6b8d6", "#d6dca2", "#c9c9c9", "#f3c49b", "#bfb3d9", "#9fc7e0", "#e3d6a6"]


def _region_fill(name: str, numeral: dict) -> str:
    """The colour of a region; a name without one of its own takes the spare colour of its numeral."""
    if name in REGION_COLORS:
        return REGION_COLORS[name]
    i = MORE_NUMERALS.index(numeral[name]) if numeral[name] in MORE_NUMERALS else 0
    return SPARE_REGION_COLORS[i % len(SPARE_REGION_COLORS)]


def _numerals(regions: pd.DataFrame) -> dict:
    """I, II, … for the regions: the same numeral for a region in every figure."""
    names = list(dict.fromkeys(regions["region"]))
    others = sorted(n for n in names if n not in REGION_NUMERALS)
    out = {n: REGION_NUMERALS[n] for n in names if n in REGION_NUMERALS}
    out.update({n: MORE_NUMERALS[min(i, len(MORE_NUMERALS) - 1)] for i, n in enumerate(others)})
    return out


def _add_regions(fig, rg: pd.DataFrame, p1: str, p2: str, numeral: dict):
    """The coloured regions under the curves: a heat map of region numbers with one colour each."""
    names = list(dict.fromkeys(rg["region"]))
    colors = [_region_fill(n, numeral) for n in names]
    grid = rg.assign(i=rg["region"].map({n: i for i, n in enumerate(names)})).pivot(index=p2, columns=p1, values="i")
    text = grid.apply(lambda col: col.map(lambda i: names[int(i)]))
    k = max(len(names), 1)
    scale = []
    for i, c in enumerate(colors):
        scale += [[i / k, c], [(i + 1) / k, c]]
    fig.add_trace(go.Heatmap(x=grid.columns, y=grid.index, z=grid.to_numpy(), zmin=-0.5, zmax=k - 0.5,
                             colorscale=scale if len(names) > 1 else [[0, colors[0]], [1, colors[0]]], showscale=False,
                             text=text.to_numpy(), hovertemplate=f"%{{text}}<br>{p1}=%{{x:.5g}}<br>{p2}=%{{y:.5g}}<extra></extra>"))
    rank = list(REGION_NUMERALS)
    key = lambda nc: (nc[0] not in REGION_NUMERALS, rank.index(nc[0]) if nc[0] in REGION_NUMERALS else 0, nc[0])
    for n, c in sorted(zip(names, colors), key=key):   # the legend, in the order of the numerals
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=f"{numeral[n]}  {n}", marker=dict(symbol="square", size=12, color=c,
                                                                                           line=dict(color="gray", width=0.5))))


def two_par_dimensions(d: TwoPar) -> list[int]:
    """The number of dimensions of each of `two_par_figures`."""
    return sorted(int(x) for x in d.curves["dimension"].unique())


def add_line(fig: go.Figure, start: tuple[float, float], end: tuple[float, float]) -> go.Figure:
    """The straight line from start to end, with an arrow head, on a two-parameter diagram."""
    fig.add_annotation(x=end[0], y=end[1], ax=start[0], ay=start[1], xref="x", yref="y", axref="x", ayref="y",
                       text="", showarrow=True, arrowhead=2, arrowsize=1.2, arrowwidth=2.5, arrowcolor="black")
    return fig


def drawn_line(selection, box) -> tuple[float, float, float, float] | None:
    """The straight line (x1, y1, x2, y2) between the two ends of a stroke drawn on a chart with the lasso, inside
    `box`, or None if there is no stroke. `selection` is what Streamlit's chart returns."""
    strokes = (selection or {}).get("selection", {}).get("lasso", [])
    if not strokes or len(strokes[-1].get("x", [])) < 2:
        return None
    ends = []
    for i in (0, -1):
        for axis, (lo, hi) in zip("xy", box):
            step = 10.0 ** (math.floor(math.log10(hi - lo)) - 2)      # three digits are enough for a line drawn by hand
            ends.append(min(max(round(round(float(strokes[-1][axis][i]) / step) * step, 12), lo), hi))
    return tuple(ends) if ends[:2] != ends[2:] else None


def two_par_figures(d: TwoPar, labels: bool = True) -> list[go.Figure]:
    """One figure for each number of dimensions in the folder (0: as the model is set; 1 or 2: 1D or 2D)."""
    p1, p2 = d.param1, d.param2
    figs = []
    for dim, cv in d.curves.groupby("dimension", sort=True):
        fig, shown = go.Figure(), set()
        if d.regions is not None and len(d.regions):
            rg = d.regions[d.regions["dimension"] == dim]
            if len(rg):
                _add_regions(fig, rg, p1, p2, _numerals(d.regions))
            if labels and d.labels is not None:
                xmid = (d.regions[p1].min() + d.regions[p1].max()) / 2
                for _, l in d.labels[d.labels["dimension"] == dim].iterrows():
                    arrow = l["style"] == "arrow"
                    fig.add_annotation(x=l[p1], y=l[p2], text=_numerals(d.regions)[l["region"]], showarrow=arrow,
                                       ax=(70 if l[p1] < xmid else -70) if arrow else 0, ay=0, arrowhead=2, arrowcolor="#444",
                                       xanchor=("left" if l[p1] < xmid else "right") if arrow else "center",
                                       font=dict(size=13, color="#333", family="serif"))
        for (curve, kind), c in cv.groupby(["curve", "type"], sort=False):
            color, dash, name = TWO_PAR_STYLE.get(kind, ("gray", "dot", kind))
            extra = "<br>k=%{customdata[0]:.4g}<br>ω=%{customdata[1]:.4g}"
            fig.add_trace(go.Scatter(x=c[p1], y=c[p2], mode="lines", name=name, legendgroup=name, showlegend=name not in shown,
                                     line=dict(color=color, width=2, dash=dash), customdata=c[["k", "omega"]].to_numpy(),
                                     hovertemplate=f"{curve}<br>{p1}=%{{x:.6g}}<br>{p2}=%{{y:.6g}}{extra}<extra>{name}</extra>"))
            shown.add(name)
            if labels:
                mid = c.iloc[len(c) // 2]
                fig.add_annotation(x=mid[p1], y=mid[p2], text=curve, showarrow=False, xanchor="left", yanchor="bottom",
                                   font=dict(color=color, size=11))
        pts = d.points
        if pts is not None and len(pts):
            pts = pts[pts["dimension"] == dim]
            if len(pts):
                fig.add_trace(go.Scatter(
                    x=pts[p1], y=pts[p2], mode="markers+text" if labels else "markers", name="codimension-two points",
                    text=pts["label"], textposition="bottom left", customdata=pts[["name"]].to_numpy(),
                    marker=dict(size=10, color="white", line=dict(color="black", width=1.5)),
                    hovertemplate=f"%{{text}}: %{{customdata[0]}}<br>{p1}=%{{x:.8g}}<br>{p2}=%{{y:.8g}}<extra></extra>"))
        if d.set is not None:
            fig.add_trace(go.Scatter(x=[d.set[0]], y=[d.set[1]], mode="markers", name="the set",
                                     marker=dict(size=9, color="black", line=dict(color="white", width=1)),
                                     hovertemplate=f"the set<br>{p1}=%{{x:.6g}}<br>{p2}=%{{y:.6g}}<extra></extra>"))
        title = {1: "1D", 2: "2D"}.get(int(dim), "")
        figs.append(_layout(fig, p1, p2, title))
    return figs
