"""Forca in the browser: choose a project, a settings file and a parameter set,
move the parameters, run a forca command and look at what it made.

    forca app                      # or: make app
    forca app ~/my-models          # list the settings files of another folder too

Every run is an ordinary `forca` command (shown above the Run button, to copy
into a terminal), run in a Julia that stays loaded, so its results are the same
files in the same place as from the command line.
"""

from __future__ import annotations

import os
import re
import shlex
import tempfile
from pathlib import Path

import streamlit as st

import diagram
import forca_bridge as forca

st.set_page_config(page_title="Forca", layout="wide")

FORCA = forca.FORCA_DIR
EXAMPLES = "Forca examples"
SKIP_DIRS = {"results", "build", "node_modules", "__pycache__", "julia", "maps", "scripts"}
SKIP_FILES = {"Project.toml", "Manifest.toml", "JuliaProject.toml", "pyproject.toml"}
MAX_IMAGES = 12
CONTINUE_MODES = {
    "steady-state": "point model: folds, Hopf points, limit cycles; one or two parameters",
    "all": "name every bifurcation (T1, H1, F1 …) and follow patterns and cycles",
    "pattern": "the static pattern from each Turing onset",
    "cycle": "the limit cycle from each bulk Hopf point",
    "wave": "the travelling wave from a Turing–Hopf point, or from the set: shape, speed, stability (ring only)",
    "two-par": "two parameters: Turing, Hopf, wave and fold curves, and the points where they meet",
}


# ------------------------------------------------------------------ files


def project_dirs() -> dict[str, list[Path]]:
    """Projects as name -> folders of their settings files; the root folder of `forca app FOLDER` first."""
    out = {}
    root = Path(os.environ.get("FORCA_APP_ROOT", FORCA)).resolve()
    if root != FORCA:
        out[f"Folder {root}"] = [root]
    out[EXAMPLES] = [FORCA / "params", *sorted(p for p in (FORCA / "examples").iterdir() if p.is_dir())]
    yours = [Path(p).expanduser().resolve() for p in os.environ.get("FORCA_PROJECTS", "").split(os.pathsep) if p]
    for folder in dict.fromkeys([*yours, FORCA / "projects"]):
        for p in sorted(p for p in folder.glob("*") if p.is_dir()):
            # models with their settings, or params/ as in projects made for Forca 0.1
            own = [d for d in (p, p / "params") if any(is_param_file(f) for f in d.glob("*"))]
            if own:
                out.setdefault(p.name, own)
    return out


def is_param_file(file: Path) -> bool:
    """Whether a file has settings: a model file, a settings file, or a TOML file made for Forca 0.1."""
    f = file.name
    if f.endswith(".toml"):
        return f not in SKIP_FILES and not f.startswith(("bank", "Manifest", "sets_by_regime", "params_used"))
    return f.endswith(".settings.yaml") or is_model_file(file)


def is_model_file(file: Path) -> bool:
    """Whether a file is a model: YAML with equations."""
    if not file.name.endswith(".yaml") or file.name.endswith(".settings.yaml"):
        return False
    try:
        return any(line.startswith("equations:") for line in file.read_text().splitlines())
    except (OSError, UnicodeDecodeError):
        return False


@st.cache_data(ttl=10)
def param_files(folders: tuple[Path, ...], recursive: bool) -> list[str]:
    out = []
    for folder in folders:
        if not recursive:
            out += [str(f) for f in sorted(folder.iterdir()) if is_param_file(f)] if folder.is_dir() else []
            continue
        for dirpath, dirnames, files in os.walk(folder):
            dirnames[:] = sorted(d for d in dirnames if not d.startswith(".") and d not in SKIP_DIRS)
            out += [os.path.join(dirpath, f) for f in sorted(files) if is_param_file(Path(dirpath, f))]
    return out


def model_files(folders: list[Path]) -> list[str]:
    out = []
    for folder in folders:
        for d in (folder.parent / "models", folder / "models", folder):
            if d.is_dir():
                out += [str(p) for p in sorted(d.glob("*.yaml")) if is_model_file(p)]
    return sorted(set(out))


def mtime(path) -> float:
    try:
        return os.path.getmtime(path)
    except OSError:
        return 0.0


@st.cache_data(show_spinner=False)
def describe(params_file: str, model: str | None, set_name: str, stamp):
    return forca.describe(params_file, model, set_name)


@st.cache_data(show_spinner=False)
def bank_sets(params_file: str, stamp):
    return forca.bank_sets(params_file)


@st.cache_data(show_spinner=False)
def settings(params_file: str, stamp):
    return forca.settings(params_file)


def in_file_order(names, file: str) -> list[str]:
    """Names of sample.ranges in the order of the file, for they come from Forca in no order."""
    text = Path(file).read_text()
    text = text[max(text.find("ranges"), 0):]
    place = {n: m.start() if (m := re.search(rf"^\s*{re.escape(n)}\s*[:=]", text, re.M)) else len(text) for n in names}
    return sorted(names, key=place.get)


def short(path) -> str:
    """A path relative to the Forca folder when inside it."""
    try:
        return str(Path(path).resolve().relative_to(FORCA))
    except ValueError:
        return str(path)


def default_range(name: str, value: float, info: forca.ModelInfo) -> tuple[float, float]:
    """Range to move a parameter over: sample.ranges of the settings, or the continuation range, or else around the value."""
    r = info.ranges.get(name) or (info.range1 if name == info.param1 else info.range2 if name == info.param2 else None)
    if r:
        lo, hi = r
    else:
        half = max(2 * abs(value), 1.0)
        lo, hi = value - half, value + half
        if value >= 0:
            lo = max(lo, 0.0)
    return float(min(lo, value)), float(max(hi, value))


def pair(lo: float, hi: float) -> str:
    return f"{forca.fmt(lo)},{forca.fmt(hi)}"


def range_inputs(label: str, default: tuple[float, float], key: str) -> tuple[float, float]:
    c1, c2 = st.columns(2)
    lo = c1.number_input(f"{label} from", value=float(default[0]), format="%.6g", key=key + ":lo")
    hi = c2.number_input("to", value=float(default[1]), format="%.6g", key=key + ":hi")
    return lo, hi


# ------------------------------------------------------------------ sidebar: what to work on

st.sidebar.title("Forca")
projects = project_dirs()
project = st.sidebar.selectbox("Project", list(projects), help="The examples that come with Forca, and your own projects: those in FORCA_PROJECTS and in projects/ of the Forca folder.")
folders = projects[project]
files = param_files(tuple(folders), recursive=project.startswith("Folder "))
if not files:
    st.sidebar.error("No model or settings files (.yaml) here.")
    st.stop()
default_file = str(FORCA / "params" / "default.settings.yaml")
params_file = st.sidebar.selectbox("Model or settings file", files, index=files.index(default_file) if default_file in files else 0,
                                   format_func=lambda p: short(p) if project.startswith("Folder ") else Path(p).name)

with st.spinner("Starting Julia and loading Forca (the first time takes a while)…"):
    bank = bank_sets(params_file, tuple(mtime(f) for f in forca.bank_files(params_file)))
OWN = "(the settings file's values)"
set_choice = OWN
if bank:
    set_choice = st.sidebar.selectbox(
        "Parameter set", [OWN, *[f"bank:{n}" for n in bank]],
        format_func=lambda s: s if s == OWN else f"{s}  ({bank[s[5:]].get('label', '')})",
        help="Saved sets of bank.yaml and bank.local.yaml next to the settings file.")
typed_set = st.sidebar.text_input("Sampled set (optional)", placeholder="turing:1",
                                  help="label:n of the last `forca explore` with this settings file; it replaces the set above.")
set_name = typed_set.strip() or ("" if set_choice == OWN else set_choice)
if set_name.startswith("bank:") and set_name[5:] in bank and bank[set_name[5:]].get("note"):
    with st.sidebar.expander("About this set"):
        st.caption(bank[set_name[5:]]["note"])

FROM_FILE = "(the model of the settings file)"
model_choice = st.sidebar.selectbox("Model", [FROM_FILE, *model_files(folders)], format_func=lambda p: p if p == FROM_FILE else Path(p).name)
model = None if model_choice == FROM_FILE else model_choice

try:
    with st.spinner("Starting Julia and loading Forca (the first time takes a while)…"):
        stamp = (mtime(params_file), mtime(model or ""), *(mtime(b) for b in forca.bank_files(params_file)))
        info = describe(params_file, model, set_name, stamp)
except Exception as err:  # noqa: BLE001  (show Julia's message in the page)
    st.error(f"Could not load this settings file, set or model:\n\n{err}")
    st.stop()

kind = "neural field" if info.field else "PDE" if info.space else "ODE"
st.sidebar.caption(f"Model `{short(info.model_file)}` ({kind})  \nResults go to `{short(info.results_root)}`")

# ------------------------------------------------------------------ header

st.title(info.name)
if info.description:
    st.caption(info.description)
about = Path(params_file).parent
if about.name == "params":   # a project made for Forca 0.1
    about = about.parent
readme = about / "README.md"
if about != FORCA and readme.is_file():
    with st.expander(f"About {about.name}"):
        st.markdown(readme.read_text())

key = f"{params_file}|{model}|{set_name}|"   # widgets start again when any of these change
left, right = st.columns([5, 4], gap="large")

# ------------------------------------------------------------------ parameters

changed: list[str] = []
with left:
    head, reset = st.columns([3, 1])
    head.subheader("Parameters")
    if reset.button("Reset", key=key + "reset", help="Back to the values of the settings file (or set)."):
        for name in info.parameters:
            st.session_state.pop(key + "p:" + name, None)
        st.rerun()
    cols = st.columns(3)
    for i, name in enumerate(info.parameters):
        v0 = info.values[name]
        with cols[i % 3]:
            v = st.number_input(name, value=v0, step=None, format="%.6g", key=key + "p:" + name)
        if abs(v - v0) > 1e-9 * max(1.0, abs(v0)):
            changed.append(f"{name}={forca.fmt(v)}")

# ------------------------------------------------------------------ command

with right:
    st.subheader("Run")
    commands = ["continue", "sim", "check"] + (["onset"] if info.field else []) + ["other"]
    command = st.pills("Command", commands, default="continue", key=key + "cmd") or "continue"
    params = info.parameters
    # the parameter to move: continuation.param1, else the first of sample.ranges in the file
    sampled = in_file_order(settings(params_file, mtime(params_file)).get("sample", {}).get("ranges", {}), params_file)
    p1 = info.param1 if info.param1 in params else next((p for p in sampled if p in params), params[0])
    r1 = info.range1 or default_range(p1, info.values[p1], info)
    args: list[str] = [command]
    options: list[str] = []

    if command == "continue":
        modes = ["steady-state", "all", "pattern", "cycle", "wave", "two-par"] if info.field else ["steady-state", "two-par"]
        mode = st.radio("Mode", modes, horizontal=True, key=key + "cmode") if len(modes) > 1 else modes[0]
        st.caption(CONTINUE_MODES[mode])
        args.append(mode)
    if command == "continue" and mode == "two-par":
        others = [p for p in params if p != p1]
        b = st.selectbox("Second parameter (up)", others, index=others.index(info.param2) if info.param2 in others else 0, key=key + "rb")
        a = st.selectbox("First parameter (along)", [p for p in params if p != b], key=key + "ra")
        lo, hi = range_inputs("Range of " + a, r1 if a == p1 else default_range(a, info.values[a], info), key + "rr:" + a)
        lo2, hi2 = range_inputs("Range of " + b, info.range2 if b == info.param2 and info.range2 else default_range(b, info.values[b], info), key + "rr2:" + b)
        options += ["--vary", f"{a},{b}", "--range", pair(lo, hi), "--range2", pair(lo2, hi2)]
        if info.field and not info.space and st.checkbox("1D and 2D side by side", key=key + "both"):
            options.append("--both")
        if info.field and not st.checkbox("Fold curves of the static patterns (edge of bistability)", value=True, key=key + "pf"):
            options.append("--no-patterns")
    elif command == "continue":
        vary = st.selectbox("Parameter", params, index=params.index(p1), key=key + "vary")
        lo, hi = range_inputs("Range", r1 if vary == p1 else default_range(vary, info.values[vary], info), key + "range:" + vary)
        if vary != info.param1:
            options += ["--vary", vary]
        if vary != info.param1 or (lo, hi) != info.range1:
            options += ["--range", pair(lo, hi)]
        if mode == "steady-state":
            NONE = "(none)"
            p2_options = [NONE, *[p for p in params if p != vary]]
            p2 = st.selectbox("Second parameter: fold and Hopf curves", p2_options,
                              index=p2_options.index(info.param2) if info.param2 in p2_options else 0, key=key + "p2")
            if p2 == NONE:
                if info.param2 and info.param2 != vary:
                    options += ["--param2="]
            else:
                lo2, hi2 = range_inputs("Second range", info.range2 if p2 == info.param2 and info.range2
                                        else default_range(p2, info.values[p2], info), key + "range2:" + p2)
                if p2 != info.param2:
                    options += ["--param2", p2]
                if p2 != info.param2 or (lo2, hi2) != info.range2:
                    options += ["--range2", pair(lo2, hi2)]
            if not st.checkbox("Limit cycles from Hopf points", value=True, key=key + "po"):
                options.append("--no-periodic-orbits")
        else:
            start_from = st.text_input("Only from these points", placeholder="T1 or H1,T2", key=key + "from")
            if start_from.strip():
                options += ["--from", start_from.strip()]
            if mode != "wave" and st.checkbox("In 2D", key=key + "2d"):
                options.append("--2d")

    elif command == "onset":
        vary_onset = st.multiselect("Parameters to move, one at a time", params, key=key + "ov",
                                    help="Leave empty for every parameter of [sample.ranges].")
        if vary_onset:
            options += ["--vary", ",".join(vary_onset)]

    elif command == "sim":
        modes = ["point"] + (["space"] if info.field or info.space else [])
        names = {"point": "point model", "space": "in space"}
        mode = st.radio("Simulate", modes, horizontal=True, format_func=names.get, key=key + "smode",
                        index=len(modes) - 1 if info.space else 0)
        args.append(mode)
        t_end = st.text_input("Length of the run (t_end)", placeholder="the settings file's", key=key + "tend")
        if t_end.strip():
            options += ["--t-end", t_end.strip()]
        if mode == "space" and info.field and st.checkbox("In 2D", key=key + "s2d"):
            options.append("--2d")
        if mode == "space" and st.checkbox("Animation (GIF)", key=key + "gif"):
            options.append("--gif")

    elif command == "other":
        typed = st.text_input("forca …", placeholder="explore sample --n 200", key=key + "other",
                              help="Any forca command; the settings file, set and parameters above are added.")
        args = shlex.split(typed) if typed.strip() else []

    extra = st.text_input("More options", placeholder="--max-steps 500", key=key + "extra",
                          help=f"Any option of the command, as on the command line (`forca {command} --help` lists them).")
    takes_set = command in ("continue", "onset") or (command == "sim" and mode == "space" and info.field)
    if set_name and takes_set:
        args.append(set_name)
    elif set_name and args:     # the set's model and values, as parameters (changed ones follow and win)
        args += ["-m", info.model_file] + [f"{n}={forca.fmt(v)}" for n, v in info.values.items()]
    args += ["-p", params_file] + (["-m", model] if model else []) + changed + options + shlex.split(extra)
    shown = ["forca", *[short(a) if a in (params_file, model, info.model_file) else a for a in args]]
    st.code(shlex.join(shown), language="bash", wrap_lines=True)

    run_clicked = st.button("Run", type="primary", width="stretch", disabled=args[0] == "-p")
    log_box = st.empty()

    with st.expander("Save these values as a bank set"):
        bank_name = st.text_input("Name", key=key + "bname", placeholder="my-set")
        note = st.text_input("Note", key=key + "bnote")
        if st.button("Save", key=key + "bsave", disabled=not bank_name.strip()):
            values = [f"{n}={forca.fmt(st.session_state[key + 'p:' + n])}" for n in params]
            save = ["bank", "add", bank_name.strip(), "-p", params_file, "-m", info.model_file, *values] + (["--note", note] if note else [])
            res = forca.run_command(save, tempfile.mktemp(suffix=".log"))
            (st.success if res.ok else st.error)(f"Saved \"{bank_name}\" in bank.local.yaml next to the settings file" if res.ok else res.message)
            describe.clear()


def tail(path: str, n: int = 30) -> str:
    try:
        text = Path(path).read_text(errors="replace")
    except OSError:
        return ""
    lines = [line.split("\r")[-1] for line in text.splitlines()]   # progress bars redraw with \r
    return "\n".join(lines[-n:])


def run_forca(args: list[str], shown: list[str], log_box):
    """Run `forca <args>`, showing what it prints; the page then shows its results."""
    log = tempfile.mktemp(prefix="forca-app-", suffix=".log")
    res = forca.run_command(args, log, on_wait=lambda: log_box.code(tail(log) or "Starting…", language="text"))
    log_box.empty()
    st.session_state["last_run"] = {"args": shown, "ok": res.ok, "message": res.message, "log": tail(log, 400),
                                    "seconds": res.seconds, "files": [str(f) for f in res.new_files]}
    if res.new_files:
        st.session_state["folder"] = str(next((f.parent for f in res.new_files if f.suffix not in (".yaml", ".toml")), res.new_files[0].parent))


if run_clicked:
    run_forca(args, shown, log_box)

# ------------------------------------------------------------------ results

st.divider()
last = st.session_state.get("last_run")
if last:
    if last["ok"]:
        st.success(f"`{shlex.join(last['args'])}` finished in {last['seconds']:.0f} s, {len(last['files'])} files written.")
    else:
        st.error(f"`{shlex.join(last['args'])}` failed:\n\n{last['message']}")
    with st.expander("What it printed", expanded=not last["ok"]):
        st.code(last["log"] or "(nothing)", language="text")

root = Path(info.results_root)
stem = Path(params_file).stem.removesuffix(".settings").removesuffix(".model")      # results/<settings file>[__<options>]/<command>/
folders_found = [f for f in (forca.result_folders(root) if root.is_dir() else [])
                 if f.relative_to(root).parts[0].split("__")[0] == stem]
if not folders_found:
    st.info("No results yet for this settings file: press **Run**.")
    st.stop()
current = st.session_state.get("folder")
index = folders_found.index(Path(current)) if current and Path(current) in folders_found else 0
folder = st.selectbox("Results", folders_found, index=index, format_func=lambda p: str(p.relative_to(root)),
                      help=f"Folders under {short(root)}, newest first.")
st.caption(f"`{folder}`")

for w in diagram.warnings(folder):
    st.warning(w)
d = diagram.read(folder)
tp = diagram.read_two_par(folder) if d is None else None


def line_command(tp: diagram.TwoPar, dimension: int, ends: tuple[float, float, float, float]) -> list[str]:
    """`forca continue all` along the line `ends` (x1, y1, x2, y2), with the parameters of the two-parameter run."""
    (x1, y1, x2, y2), ((xlo, xhi), (ylo, yhi)) = ends, tp.box
    names, line = [tp.param1, tp.param2], [x1, y1, x2, y2]
    if abs(x2 - x1) / (xhi - xlo) < abs(y2 - y1) / (yhi - ylo):     # the one that moves most goes along the axis
        names, line = names[::-1], [y1, x1, y2, x2]
    used, now = forca.saved_settings(tp.folder), settings(params_file, mtime(params_file))
    args = ["continue", "all"] + ([set_name] if set_name else []) + ["-p", params_file]
    used_model = used.get("model", info.model_file)
    if model or Path(used_model).resolve() != Path(info.model_file).resolve():
        args += ["-m", used_model]
    args += [f"{n}={forca.fmt(v)}" for n, v in used.get("parameters", {}).items() if float(v) != info.values.get(n)]
    args += [f"field.{k}={v}" for k, v in used.get("field", {}).items() if k != "dimension" and v != now.get("field", {}).get(k)]
    args += ["--vary", ",".join(names), "--line=" + ",".join(forca.fmt(v) for v in line)]
    return args + ([f"--{dimension}d"] if dimension else [])


if tp is not None and info.space:      # --line does not work with PDE models yet
    labels = st.checkbox("Labels", value=True)
    for fig in diagram.two_par_figures(tp, labels):
        st.plotly_chart(fig, width="stretch")
elif tp is not None:
    labels = st.checkbox("Labels", value=True)
    figs, dims, box = diagram.two_par_figures(tp, labels), diagram.two_par_dimensions(tp), tp.box
    ends = [f"line:{folder}:{e}" for e in ("x1", "y1", "x2", "y2")]
    middle = tp.set or tuple((lo + hi) / 2 for lo, hi in box)
    along = {"Horizontal": (box[0][0], middle[1], box[0][1], middle[1]), "Vertical": (middle[0], box[1][0], middle[0], box[1][1])}

    def set_line(values, dimension=None):
        for k, v in zip(ends, values):
            st.session_state[k] = float(v)
        if dimension is not None:
            st.session_state[f"line:{folder}:dim"] = dimension

    def on_draw(chart, dimension):
        line = diagram.drawn_line(st.session_state.get(chart), box)
        if line:
            set_line(line, dimension)

    if any(k not in st.session_state for k in ends):
        set_line(along["Horizontal"])
    x1, y1, x2, y2 = (st.session_state[k] for k in ends)
    for col, fig, dim in zip(st.columns(len(figs)) if len(figs) > 1 else [st.container()], figs, dims):
        if (x1, y1) != (x2, y2):
            diagram.add_line(fig, (x1, y1), (x2, y2))
        fig.update_layout(dragmode="lasso")
        chart = f"chart:{folder}:{dim}"
        col.plotly_chart(fig, width="stretch", key=chart, selection_mode="lasso", on_select=lambda c=chart, n=dim: on_draw(c, n))

    st.subheader("Bifurcation diagram along a line")
    st.caption(f"Drag across the diagram from where the line starts to where it ends (only the two ends count), or type them here. "
               f"{tp.param1} and {tp.param2} then move together along it, as one parameter.")
    c = st.columns([2, 2, 2, 2, 1.3, 1.3], vertical_alignment="bottom")
    for col, k, text in zip(c, ends, (f"{tp.param1} from", f"{tp.param2} from", f"{tp.param1} to", f"{tp.param2} to")):
        col.number_input(text, key=k, format="%.6g", step=None)
    for col, (name, values) in zip(c[4:], along.items()):
        col.button(name, on_click=set_line, args=(values,), width="stretch", help="Through the set, from one side of the diagram to the other.")
    dim = dims[0]
    if len(dims) > 1:
        dim = st.radio("Space", dims, horizontal=True, key=f"line:{folder}:dim", format_func={1: "1D", 2: "2D"}.get)
    line_args = line_command(tp, dim, (x1, y1, x2, y2))
    line_shown = ["forca", *[short(a) if os.path.isabs(a) else a for a in line_args]]
    st.code(shlex.join(line_shown), language="bash", wrap_lines=True)
    line_run = st.button("Continue along this line", type="primary", disabled=(x1, y1) == (x2, y2))
    line_log = st.empty()
    if line_run:
        run_forca(line_args, line_shown, line_log)
        st.rerun()
if d is not None:
    look = settings(params_file, mtime(params_file)).get("diagram", {})
    c1, c2, c3, c4 = st.columns([2, 2, 1.2, 0.8])
    y = c1.selectbox("Vertical axis", d.variables, key=f"y:{folder}",
                     index=d.variables.index(look["y"]) if look.get("y") in d.variables else 0)
    orbit_mode = c2.radio("Cycles and patterns", ["maxmin", "amplitude", "none"], horizontal=True,
                          format_func={"maxmin": "max and min", "amplitude": "amplitude", "none": "hide"}.get)
    schemes = list(diagram.DIAGRAM_COLORS)
    colors = c3.selectbox("Colours", schemes, index=schemes.index(look["colors"]) if look.get("colors") in schemes else 0,
                          format_func={"xpp": "XPP", "forca": "Forca", "colour-blind": "colour-blind safe"}.get)
    labels = c4.checkbox("Labels", value=True)
    fig1, fig2 = diagram.one_parameter(d, y, orbit_mode, labels, colors), diagram.two_parameter(d, labels, colors)
    if look.get("xlims") and d.kind == "steady-state":
        fig1.update_xaxes(range=look["xlims"])
    if look.get("ylims") and y == look.get("y", d.variables[0]):
        fig1.update_yaxes(range=look["ylims"])
    if fig2 is None:
        st.plotly_chart(fig1, width="stretch")
    else:
        g1, g2 = st.columns(2)
        g1.plotly_chart(fig1, width="stretch")
        g2.plotly_chart(fig2, width="stretch")

files = sorted(folder.iterdir())
texts = [f for f in files if f.suffix == ".txt"]
images = [f for f in files if f.suffix in (".png", ".gif", ".svg", ".jpg")]
if d is not None or tp is not None:   # Forca's own drawing of the diagram above
    images = [f for f in images if f.stem != "diagram"]
tables = [f for f in files if f.suffix == ".csv"]
for f in texts:
    with st.expander(f.name, expanded=f.name == "summary.txt"):
        st.text(f.read_text(errors="replace"))
if images:
    cols = st.columns(2)
    for i, f in enumerate(images[:MAX_IMAGES]):
        cols[i % 2].image(str(f), caption=f.name, width="stretch")
    if len(images) > MAX_IMAGES:
        st.caption(f"… and {len(images) - MAX_IMAGES} more pictures in the folder.")
if tables:
    with st.expander(f"Tables ({len(tables)})"):
        table = st.selectbox("Table", tables, format_func=lambda p: p.name)
        st.dataframe(diagram._csv(table), width="stretch")
others = [f for f in files if f not in texts + images + tables and f.is_file()]
for f in others:
    if f.suffix in (".pdf", ".json"):
        st.download_button(f"Download {f.name}", f.read_bytes(), file_name=f.name)
