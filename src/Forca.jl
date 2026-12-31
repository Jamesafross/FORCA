"""
    Forca

A modern XPP/AUTO equivalent in Julia: define a model in a YAML file and get
automatic bifurcation exploration on top of BifurcationKit.jl.

- [`load_model`](@ref): read and compile a YAML model (exact Jacobians via Symbolics)
- [`load_config`](@ref): read the shared TOML parameter file that drives every command
- [`find_steady_states`](@ref): all steady states, without a starting guess
- [`explore`](@ref) / [`run_continuation`](@ref): 1- and 2-parameter continuation
  (folds, Hopfs, codim-2 points, periodic orbits)
- [`field_matrix`](@ref), [`dispersion`](@ref), [`run_field`](@ref): field
  instabilities (bulk Hopf, Turing, Turing–Hopf) with delays as extra linear states
- [`locate_events`](@ref), [`run_sensitivity`](@ref), [`run_sample`](@ref),
  [`run_sweep`](@ref): fast scans of parameter space
- [`run_sim_sample`](@ref): simulate many random parameter sets and classify
  what the field does at the end (steady, Hopf, Turing, Turing–Hopf)
- [`run_onset`](@ref): the exact bifurcations around one parameter set
- [`run_continue`](@ref): name every bifurcation along a parameter; follow the static
  patterns, limit cycles and travelling waves from them
- [`run_two_par`](@ref): onset curves of the uniform state in two parameters, with
  codimension-two points
- [`run_pipeline`](@ref): select → events → simulate just past each bifurcation
- [`simulate`](@ref), [`simulate_field`](@ref): time simulation with the same parameters
- delay differential equations: write `x(t - tau)` in an equation; exact
  stability from the characteristic equation ([`delay_eigen`](@ref)),
  simulation with DelayDiffEq.jl, continuation of equilibria, folds and
  Hopf points with BifurcationKit
- reaction–diffusion PDEs: a `space` section puts the model on a grid
  ([`grid_model`](@ref)); [`explore_space`](@ref) follows Turing patterns,
  [`simulate_space`](@ref) integrates them

Plots are drawn when Plots.jl is loaded (`using Plots`); results are always
written as CSV files.
"""
module Forca

using LinearAlgebra, Printf, Random, TOML
using OrderedCollections: OrderedDict
using YAML: YAML
using JSON: JSON
using Symbolics: Symbolics
using Symbolics: Num
using BifurcationKit
import BifurcationKit: set
using Accessors: PropertyLens, setproperties, ConstructionBase
const BK = BifurcationKit
import OrdinaryDiffEqTsit5 as ODE
import DelayDiffEq as DDE
using ForwardDiff: ForwardDiff
using SparseArrays
using Logging: NullLogger, with_logger
using FFTW: FFTW
using SIMD: Vec, VecRange, vload, vstore

"Folder with the example models and parameter files shipped with Forca."
const EXAMPLES_DIR = joinpath(dirname(@__DIR__), "examples")

"""
Folders searched for a model given by name: examples/models, then the models/ of every
project ([`Forca.CLI.project_dirs`](@ref)).
"""
function model_dirs()
    return [
        joinpath(EXAMPLES_DIR, "models");
        filter(isdir, joinpath.(CLI.project_dirs(), "models"))
    ]
end

# Plotting is provided by the Plots extension (ext/ForcaPlotsExt.jl).
const PLOTTER = Ref{Any}(nothing)

"""
    load_plots_when_needed()

Have the first figure load Plots, instead of `using Plots` at the start: a
command that draws nothing never waits for it, and one that does only waits
once its results are computed. Used by the command line (make and forca).
"""
function load_plots_when_needed()
    PLOTTER[] = function (kind, data, path)
        # draw without a display
        ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")
        # stays so if Plots is not installed: results are still written as CSV
        PLOTTER[] = nothing
        # the extension sets PLOTTER, and later figures call it directly
        Core.eval(Main, :(using Plots))
        return Base.invokelatest(PLOTTER[], kind, data, path)
    end
    return nothing
end

"""
    save_plot(kind, data, path)

Draw a figure of `kind` (e.g. `:diagram`, `:timeseries`) and save it to `path`,
if Plots.jl is loaded; otherwise do nothing. Returns the path, or `nothing` if
nothing was drawn (a drawing error is a warning: the results are saved anyway).
"""
function save_plot(kind, data, path)
    f = PLOTTER[]
    isnothing(f) && return nothing
    try
        # invokelatest: Plots may have been loaded since the command started
        # (load_plots_when_needed)
        Base.invokelatest(f, kind, data, path)
        return path
    catch err
        @warn "Could not draw $kind" exception = err
        return nothing
    end
end

# In the order the files need each other; README.md in this folder says what is in each folder.

# models and parameter files
include("models/kernels.jl")
include("pde/outline.jl")
include("models/model_file.jl")
include("models/config.jl")
include("continuation/line.jl")

# steady states and their stability
include("delays/delay_spectrum.jl")
include("stability/steady_states.jl")
include("delays/delays.jl")
include("stability/field.jl")
include("stability/field_2d.jl")
include("stability/modes.jl")
include("stability/events.jl")

# continuation of the point model
include("continuation/cycles.jl")
include("continuation/continuation.jl")
include("continuation/diagram.jl")

# PDEs on a grid
include("simulation/progress.jl")
include("pde/space.jl")
include("pde/releases.jl")
include("pde/space_continuation.jl")

# simulation: a point, a ring, a sheet
include("simulation/simulate.jl")
include("simulation/edges.jl")
include("simulation/grid.jl")
include("simulation/simulate_field.jl")
include("simulation/sheet_transforms.jl")
include("simulation/simulate_sheet.jl")
include("simulation/sheet_history.jl")
include("simulation/sheet_steps.jl")
include("simulation/compare.jl")

# exploring parameter space
include("explore/scans.jl")
include("explore/sim_sample.jl")
include("explore/static_sets.jl")
include("explore/pipeline.jl")
include("explore/bank.jl")

# continuation of patterns, waves and onset curves
include("continuation/onset.jl")
include("continuation/patterns.jl")
include("continuation/waves.jl")
include("continuation/branches.jl")
include("continuation/two_par.jl")
include("continuation/results.jl")

# the command line
include("commandline/commands.jl")
include("commandline/cli.jl")

include("precompile.jl")

export load_model,
    Model,
    StateVariable,
    FieldInput,
    set_kernel!,
    n_variables,
    variable_names,
    variable_index,
    user_parameters,
    rhs!,
    rhs,
    jacobian,
    load_config,
    config_for_model,
    apply_overrides!,
    model_params,
    param_lens,
    set_param,
    results_dir,
    write_param_file,
    SteadyStateSettings,
    find_steady_states,
    newton,
    latin_hypercube,
    leading_eigenvalue,
    leading_mode,
    KERNELS,
    kernel_transfer,
    kernel_weight,
    realize,
    sheet_transfer,
    sheet_symbol,
    set_field_dimension!,
    field_dimension,
    FieldSettings,
    field_settings,
    field_matrix,
    dispersion,
    Probe,
    unstable_modes,
    is_flat,
    is_unselective,
    mass_probe,
    field_probe,
    Level,
    mass_level,
    field_level,
    regime,
    Event,
    locate_events,
    relocate_event,
    write_events,
    read_events,
    ContinuationSettings,
    explore,
    summarize,
    save_continuation,
    run_continuation,
    results_dict,
    save_results,
    load_results,
    read_diagram,
    DiagramSettings,
    diagram_data,
    draw_diagram,
    run_diagram,
    simulate,
    lyapunov_exponent,
    initial_state,
    describe_states,
    run_simulation,
    RingGrid,
    field_rhs,
    simulate_field,
    SheetGrid,
    sheet_rhs,
    simulate_sheet,
    SheetRun,
    wave_directions,
    measured_growth,
    classify_field_run,
    run_field_simulation,
    compare_field,
    run_compare,
    find_regime_sets,
    pick_regime_set,
    bank_file,
    shared_bank_file,
    bank_import!,
    load_bank,
    save_bank,
    bank_add!,
    bank_entry,
    current_set_name,
    use_bank_entry!,
    list_bank,
    draw_sets,
    labelled_state,
    plot_field_run,
    read_field_run,
    run_field_replot,
    field_onset_map,
    run_field,
    sensitivity,
    run_sensitivity,
    sample_regimes,
    group_by_regime,
    save_regime_sets,
    load_regime_sets,
    run_sample,
    run_regroup,
    keeps_label,
    run_sweep,
    classify_dynamics,
    linear_label,
    sample_dynamics,
    simulate_sets,
    run_sim_sample,
    StaticCheck,
    check_static,
    pattern_change,
    find_static_sets,
    run_static,
    Onset,
    mode_peaks,
    ranked_peaks,
    spectra,
    find_onsets,
    use_set!,
    load_set,
    run_onset,
    HalfWave,
    pattern_residual,
    PatternPoint,
    PatternBranch,
    follow_pattern,
    follow_patterns,
    pattern_growths,
    stripe_growth,
    without_delays,
    pattern_stability!,
    bistable_ranges,
    SteadyBranch,
    steady_branches,
    NamedPoint,
    named_points,
    bulk_model,
    CycleEvent,
    CycleBranch,
    floquet_multipliers,
    cycles_from_hopf,
    period_doubling,
    cycles_from_doubling,
    named_cycles,
    cycle_end,
    follow_cycle,
    BranchMap,
    continue_all,
    ParameterLine,
    LinkedParameters,
    second_value,
    continuation_line,
    continuation_parameter,
    run_continue,
    WaveGrid,
    WaveSplit,
    WaveLinear,
    WavePoint,
    WaveChange,
    WaveBranch,
    wave_residual,
    wave_profile,
    follow_wave,
    follow_waves!,
    simulated_wave,
    local_growth,
    wave_growth,
    wave_stability!,
    wave_is_stable,
    ring_growths,
    ripple_growths,
    wave_eigenvalues,
    OnsetWalk,
    TwoParMap,
    OnsetCurve,
    CurvePoint,
    Codim2Point,
    two_parameter_curves,
    run_two_par,
    pipeline_sets,
    run_select,
    run_events,
    run_simpast,
    run_pipeline,
    run_check,
    list_models,
    main,
    model_dirs,
    has_delays,
    delay_values,
    DelayParts,
    DelaySpectrumSettings,
    delay_eigen,
    delay_eigvals,
    characteristic_matrix,
    stability_eigen,
    delay_system,
    simulate_dde,
    DelayEig,
    dde_fold_curve,
    dde_hopf_curve,
    dde_codim2_points,
    dde_orbit_sweep,
    field_system,
    field_eigen,
    field_mode,
    SpaceSpec,
    SpaceGrid,
    space_grid,
    Region,
    read_region,
    grid_image,
    GridModel,
    grid_model,
    grid_rhs!,
    grid_rhs,
    grid_jacobian,
    grid_delay_system,
    grid_newton,
    grid_steady_states,
    grid_modes,
    grid_spectrum,
    grid_values,
    homogeneous_grid_state,
    domain_length,
    grid_coordinates,
    n_unknowns,
    SpaceSettings,
    explore_space,
    summarize_space,
    run_space_continuation,
    simulate_space,
    run_space_simulation,
    Release,
    SpaceRunSettings,
    point_sizes

end
