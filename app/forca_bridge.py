"""Bridge between the Streamlit app and Forca.jl, through juliacall.

The app runs the same commands as the `forca` command line: it builds the
arguments (`["continue", "all", "bank:name", "-p", "file.yaml", "--vary", "b"]`),
Forca's own argument parser (Forca.CLI) reads them, and `Forca.main` runs them
in a Julia that stays loaded between runs.

Julia is started once per app process, in one dedicated worker thread, and
every call into Julia runs on that thread: Julia must not be entered from
several Python threads, and Streamlit runs each page refresh on a new one.

Nothing here knows about Streamlit, so it can be used from plain Python:

    import forca_bridge as forca
    info = forca.describe("examples/rabbits-foxes/rabbits-foxes.yaml")
    run = forca.run_command(["continue", "-p", info.params_file], "/tmp/log.txt")
    print(run.results, run.new_files)
"""

from __future__ import annotations

import atexit
import json
import os
import shutil
import time
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

FORCA_DIR = Path(__file__).resolve().parent.parent
JULIA_PROJECT = Path(__file__).resolve().parent / "julia"

_julia_thread = ThreadPoolExecutor(max_workers=1, thread_name_prefix="julia")
_julia = None

# Julia helpers, defined once after `using Forca`.
_JULIA_HELPERS = r"""
using Logging

function forca_app_describe(path::String, overrides::Vector{String}, set::String)
    cfg = Forca.load_config(path; overrides)
    isempty(set) || Forca.use_set!(cfg, set)
    m = cfg["_model"]
    p = Forca.model_params(cfg)
    names = String.(Forca.user_parameters(m))
    cont = get(cfg, "continuation", Dict{String,Any}())
    pair(v) = v isa AbstractVector && length(v) == 2 ? Float64.(collect(v)) : Float64[]
    ranges = Dict{String,Vector{Float64}}()
    for section in ("sample", "sim_sample")
        for (k, v) in get(get(cfg, section, Dict{String,Any}()), "ranges", Dict{String,Any}())
            haskey(ranges, k) || (ranges[String(k)] = pair(v))
        end
    end
    return (
        name = m.name, description = m.description, model_file = m.file,
        parameters = names, values = [Float64(getproperty(p, Symbol(n))) for n in names],
        ranges = ranges,
        variables = String.(Forca.variable_names(m)), record = String.(m.record),
        field = !isempty(m.inputs), space = !isnothing(m.space),
        param1 = String(get(cont, "param1", "")), range1 = pair(get(cont, "range1", nothing)),
        param2 = String(get(cont, "param2", "")), range2 = pair(get(cont, "range2", nothing)),
        results_root = Forca.CLI.results_root(abspath(path)),
    )
end

# The settings in a file, and the saved sets next to it, as JSON: Forca reads its files itself,
# so the app knows nothing of their format. JSON has no infinity: it goes as text.
forca_app_json(x) = x
forca_app_json(x::AbstractFloat) = isfinite(x) ? x : string(x)
forca_app_json(x::AbstractVector) = forca_app_json.(x)
forca_app_json(x::AbstractDict) = Dict(string(k) => forca_app_json(v) for (k, v) in x)

forca_app_settings(path::String) =
    Forca.JSON.json(forca_app_json(Forca.read_settings_file(path)))

function forca_app_bank(path::String)
    cfg = Forca.read_settings_file(path)
    cfg["_source"] = abspath(path)
    sets = Dict(name => set for (name, (set, _)) in Forca._all_bank_entries(cfg))
    return Forca.JSON.json(forca_app_json(sets))
end

# Run a forca command line; everything it prints goes to `log`.
# Returns (ok, error message, results folder).
function forca_app_run(args::Vector{String}, log::String)
    run = try
        Forca.CLI.parse_args(args; state = Dict{String,Any}())
    catch e
        e isa Forca.CLI.UsageError && return (false, e.msg, "")
        rethrow()
    end
    ok, msg = true, ""
    open(log, "w") do io
        redirect_stdout(io) do
            redirect_stderr(io) do
                with_logger(ConsoleLogger(io)) do
                    try
                        Forca.main(Forca.CLI.main_args(run); results_root = run.results)
                    catch e
                        ok = false
                        msg = e isa ErrorException ? Forca.CLI.forca_message(e.msg) : sprint(showerror, e)
                    end
                end
            end
        end
    end
    return (ok, msg, run.results)
end
"""


def _start_julia():
    """Start Julia with the app's Julia environment and load Forca (on the Julia thread)."""
    global _julia
    if _julia is not None:
        return _julia
    # app/julia holds Forca, Plots and PythonCall (`make app-setup`); the Julia on
    # the PATH, or the one $JULIA names, runs it.
    os.environ.setdefault("PYTHON_JULIAPKG_PROJECT", str(JULIA_PROJECT))
    os.environ.setdefault("PYTHON_JULIACALL_HANDLE_SIGNALS", "yes")
    os.environ.setdefault("PYTHON_JULIACALL_THREADS", "auto")
    julia = shutil.which(os.environ.get("JULIA", "julia"))
    if julia and "PYTHON_JULIAPKG_EXE" not in os.environ:
        os.environ["PYTHON_JULIAPKG_EXE"] = julia
    from juliacall import Main as jl  # noqa: PLC0415  (the import starts Julia)

    # Julia was started on this worker thread, so juliacall's own exit hook
    # (run from the main thread) would wait for ever: leave at once instead.
    atexit.register(os._exit, 0)
    jl.seval("using Forca")
    jl.seval("Forca.load_plots_when_needed()")  # Plots loads with the first figure, as for `forca`
    jl.seval(_JULIA_HELPERS)
    _julia = jl
    return jl


def _on_julia_thread(fn, *args) -> Future:
    return _julia_thread.submit(fn, *args)


def start():
    """Start Julia and load Forca (slow the first time: tens of seconds)."""
    _on_julia_thread(_start_julia).result()


# ------------------------------------------------------------------ describe


@dataclass
class ModelInfo:
    """What the app needs to know about a settings file (and set) and its model."""

    params_file: str
    name: str
    description: str
    model_file: str
    parameters: list[str]
    values: dict[str, float]
    ranges: dict[str, tuple[float, float]]
    variables: list[str]
    record: list[str]
    field: bool            # a neural field (inputs through kernels): patterns, onsets, regions
    space: bool            # a PDE (diffusion on a grid)
    param1: str
    range1: tuple[float, float] | None
    param2: str
    range2: tuple[float, float] | None
    results_root: str


def _range(v):
    v = [float(x) for x in v]
    return (v[0], v[1]) if len(v) == 2 else None


def describe(params_file: str, model: str | None = None, set_name: str = "") -> ModelInfo:
    """The model and parameter values of a settings file, with another model file and a parameter set if given."""

    def work():
        jl = _start_julia()
        ov = [f"model={Path(model).resolve()}"] if model else []
        d = jl.forca_app_describe(str(params_file), jl.Vector[jl.String](ov), set_name)
        names = [str(x) for x in d.parameters]
        return ModelInfo(
            params_file=str(Path(params_file).resolve()),
            name=str(d.name), description=str(d.description), model_file=str(d.model_file),
            parameters=names, values=dict(zip(names, [float(x) for x in d.values])),
            ranges={str(k): _range(v) for k, v in d.ranges.items() if len(v) == 2},
            variables=[str(x) for x in d.variables], record=[str(x) for x in d.record],
            field=bool(d.field), space=bool(d.space),
            param1=str(d.param1), range1=_range(d.range1), param2=str(d.param2), range2=_range(d.range2),
            results_root=str(d.results_root),
        )

    return _on_julia_thread(work).result()


# ------------------------------------------------------------------ run


@dataclass
class RunResult:
    ok: bool
    message: str           # the error, if not ok
    results: Path | None   # results root of the run
    new_files: list[Path]  # files the run wrote, newest first
    seconds: float


def run_command(args: list[str], log_file: str, on_wait=None) -> RunResult:
    """Run `forca <args>`; its output goes to log_file. on_wait() is called about once a second while it runs."""
    t0 = time.time()

    def work():
        jl = _start_julia()
        return jl.forca_app_run(jl.Vector[jl.String]([str(a) for a in args]), str(log_file))

    future = _on_julia_thread(work)
    while not future.done():
        if on_wait:
            on_wait()
        time.sleep(1.0)
    ok, msg, root = future.result()
    root = Path(str(root)) if str(root) else None
    return RunResult(bool(ok), str(msg), root, new_files(root, t0) if root else [], time.time() - t0)


def new_files(root: Path, since: float) -> list[Path]:
    """Files under root written since `since` (a run's output), newest first."""
    out = []
    for dirpath, _, files in os.walk(root):
        for f in files:
            p = Path(dirpath) / f
            try:
                if p.stat().st_mtime >= since - 1:
                    out.append(p)
            except OSError:
                pass
    return sorted(out, key=lambda p: p.stat().st_mtime, reverse=True)


def result_folders(root: Path) -> list[Path]:
    """Folders under root that hold results, newest first."""
    folders = {}
    for dirpath, _, files in os.walk(root):
        shown = [f for f in files if not f.endswith((".yaml", ".toml"))]
        if shown:
            folders[Path(dirpath)] = max((Path(dirpath) / f).stat().st_mtime for f in shown)
    return sorted(folders, key=folders.get, reverse=True)


# ------------------------------------------------------------------ files


def bank_files(params_file: str) -> list[Path]:
    """The files that can hold the saved sets of a settings file, yours and the shared ones, by the names of
    this Forca and of earlier ones (`load_bank` in src/explore/bank.jl)."""
    folder = Path(params_file).resolve().parent
    old = [folder / "params"]
    if folder.parent == FORCA_DIR / "examples":
        project = FORCA_DIR / "projects" / f"example-{folder.name}"
        old = [project, project / "params"]
    names = ("bank.local.yaml", "bank.local.toml", "bank.yaml", "bank.toml")
    return [d / name for d in (folder, *old) for name in names]


def bank_sets(params_file: str) -> dict[str, dict]:
    """Saved parameter sets next to a settings file, name -> set; {} if they cannot be read."""
    if not any(f.is_file() for f in bank_files(params_file)):
        return {}
    return _read_with_forca("forca_app_bank", params_file)


def settings(path: str) -> dict:
    """The settings in a model or settings file, section -> {name: value}; {} if they cannot be read."""
    return _read_with_forca("forca_app_settings", path) if Path(path).is_file() else {}


def saved_settings(folder: Path) -> dict:
    """All the settings of the run whose results are in `folder`."""
    file = folder / "params_used.yaml"
    return settings(str(file if file.is_file() else folder / "params_used.toml"))


def _read_with_forca(function: str, path: str) -> dict:
    def work():
        return str(getattr(_start_julia(), function)(str(path)))

    try:
        return json.loads(_on_julia_thread(work).result())
    except Exception:  # noqa: BLE001  (an error in the file: `describe` shows what it is)
        return {}


def fmt(v: float) -> str:
    """A number as the command line takes it, short and always a float (so 3 -> 3.0)."""
    s = f"{float(v):.6g}"
    if s in ("inf", "-inf"):
        return s
    return s if any(c in s for c in ".en") else s + ".0"
