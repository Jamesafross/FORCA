# The browser app

A small app that runs in your browser on your own computer. Choose a project,
a settings file and a parameter set, type in parameter values, run a
`forca` command with one button, and look at what it made: an interactive
bifurcation diagram, the pictures and animations, the summary and the tables.

Every run is an ordinary `forca` command. The app shows it above the Run
button, so you can copy it into a terminal, and its results are the same files
in the same place as from the command line.

```@raw html
<video class="forca-video" controls muted playsinline preload="none" poster="../assets/app/run_poster.png"
  aria-label="Recording of the app: c3 is set to 14, Run is pressed, and the bifurcation diagram appears">
  <source src="../assets/app/run.mp4" type="video/mp4">
</video>
```

Fifteen seconds with the Wilson–Cowan example: set `c3` to 14, press Run, and read values off the diagram.

## Install and launch

It needs Python 3.10 or later as well as Julia. From anywhere, once `forca` is
installed (`make install`):

```
forca app-setup                # first time only: Python packages + the app's Julia environment
forca app                      # opens http://localhost:8501 in your browser
forca app ~/my-models          # also list the settings files of another folder
```

or from the Forca folder, `make app-setup` and `make app [ROOT=~/my-models]`.

`app-setup` creates a Python virtual environment in `app/.venv` and installs
the packages of `app/requirements.txt` (Streamlit, juliacall, pandas, Plotly)
there, so your system Python is left alone (on Ubuntu/Debian this needs
`sudo apt install python3-venv` once). It also builds a Julia environment in
`app/julia` with Forca, Plots and PythonCall. Run it again after an update of
Forca that changes its packages.

Julia starts once, when the page first loads (that takes a little while), and
stays loaded, so later runs start straight away. Stop the app with Ctrl-C in
the terminal.

## A first diagram

1. Start the app with `forca app`. Leave **Project** at *Forca examples* and choose `wilson-cowan.yaml` as the
   **Settings file**. The model's parameters appear, with the values of that file.
2. `continue` is already chosen under **Command**, with the parameter `P`, its range, and `Q` as the second parameter.
   The box above the button shows the command that will run.
3. Press **Run**. The first run takes about two minutes, most of it compiling; the next one takes seconds.

![The controls: project and settings file on the left, one box for each parameter in the middle, and the command with its options and the Run button on the right](assets/app/controls.png)

The diagram appears below the controls. Zoom, pan, or hold the pointer over a line to read its values:

![The result: the bifurcation diagram in P with its limit cycles, and the fold and Hopf curves in P and Q](assets/app/wilson_cowan.png)

Now set `c3` to 14, press **Run** again, and compare the two under **Results**. The rest of this page goes through
the app part by part.

## Choosing what to work on (left sidebar)

- **Project**: the examples that come with Forca (`examples/`
  and `params/default.settings.yaml`), or one of [your own](@ref "Your own projects"). The README next to a settings file is
  under *About …* at the top of the page. With `forca app FOLDER`, that
  folder comes first.
- **Model or settings file**: one of the project's [models with their settings](parameters.md), or a settings
  file with another study of one.
- **Parameter set**: the file's own values, or a saved set of the bank
  (`bank.yaml` and your `bank.local.yaml` next to the settings file; see
  [`forca bank`](command.md)). Its note is under *About this set*.
- **Sampled set**: a set of the last `forca explore` with this file, such as
  `turing:1`; it replaces the bank set.
- **Model**: another model file of the project, instead of the one the
  settings file names.

The sidebar also says what kind of model it is (ODE, PDE or neural field) and
where its results go.

## Parameters

One box for each model parameter, starting at the value of the settings file
(or set): type in a new value. Every value you change is passed on as
`name=value`. *Reset* puts them all back. To start from other values, choose
another settings file or set in the sidebar.

*Save these values as a bank set* saves the values as a set of your
`bank.local.yaml` (as `forca bank add`), so you can come back to them, from the
app or with `forca sim bank:NAME`.

## Running a command

| command | what you choose |
|---|---|
| `continue` | the mode: `steady-state` (folds, Hopf points, limit cycles of the point model, with an optional second parameter for fold and Hopf curves), and for neural fields `all` (name every bifurcation T1, H1, F1 … and follow what can be), `pattern`, `cycle` and `wave`; and for every model `two-par` (onset curves in two parameters and where they meet, for neural fields with 1D and 2D side by side); the parameter and its range; for neural fields, 2D instead of 1D |
| `sim` | at a single point (the point model) or in space (a neural field or a PDE); the length of the run; an animation |
| `check` | nothing: steady states and their stability |
| `onset` | neural fields: the parameters to move, one at a time |
| `other` | any other forca command, typed as on the command line (`explore sample --n 200`) |

*More options* takes any other option of the command, as on the command line
(`--max-steps 500`); `forca <command> --help` lists them. While a command runs,
the last lines it prints are shown under the button; all of it is under *What
it printed* afterwards. A mistake in the options is reported with Forca's own
message, before anything runs.

## Simulations

For `sim`, tick *Animation (GIF)* to watch the solution change in time. This is the
[coat pattern example](@ref project_coat_patterns) with `b = 1.45`, on the grid:

![A finished simulation of the coat pattern model: the animation, and pictures of four moments](assets/app/coat_patterns.png)

## Results

*Results* lists the result folders of the settings file, newest first; after
a run it shows the folder that run wrote. For a continuation the diagram is
drawn interactively (zoom, pan, hover for values), in the XPP/AUTO style of
Forca's own `diagram.png`:

- steady states: stable thick solid in red, unstable thin dashed in black
- limit cycles: maximum and minimum over the orbit (or the amplitude), stable
  filled green circles, unstable open blue circles, the period on hover
- static patterns (`continue all` and `pattern`) and travelling waves (`continue wave`): maximum and minimum, stable
  solid, unstable dotted
- *Colours* switches between those of XPP, the black and red of Forca, and a colour-blind-safe set
- labelled points: HB, LP, BP, LPC, PD, NS, or T1, H1, F1 … of `continue all`
- with a second parameter, the two-parameter diagram beside it: fold (LP) and
  Hopf (HB) curves and the codim-2 points BT, CP, GH, ZH, HH
- `continue two-par`: the onset curves (Turing, Hopf, waves, folds, folds of static patterns), the
  coloured regions between them and the points where they meet, one panel for 1D and one for 2D; hover
  for the wavenumber and frequency

Under a `two-par` diagram (not for PDE models), *Bifurcation diagram along a line* moves both parameters together along
[any straight line](@ref along_a_line): drag across the diagram from one end to the other, type the two ends, or press *Horizontal* or
*Vertical* for a line through the set, then *Continue along this line*. That runs `forca continue all --line` with the
parameters of the two-parameter diagram and shows the new diagram.

![A two-parameter diagram of a neural field with its coloured regions, an arrow drawn across it, and the command that follows this line](assets/app/two_parameters.png)

This is `bank:hysteresis` of `examples/neural-field`, from [Tutorial 9](@ref tutorial_sweep). The map took about
three minutes.

The vertical axis and its limits start from the `diagram` section of the
settings file. Below come the text files (`summary.txt` opened), the pictures
and animations of the folder, its tables, and buttons that download the PDF figure
and `results.json`, [the whole diagram in one file](@ref using_results).

## From Python

The app's calls into Julia are in `app/forca_bridge.py`, which works without
the app:

```python
import forca_bridge as forca
info = forca.describe("examples/rabbits-foxes/rabbits-foxes.yaml")
run = forca.run_command(["continue", "-p", info.params_file, "m=0.3"], "/tmp/forca.log")
print(run.ok, run.new_files)
```

and `app/diagram.py` draws the diagram of any results folder of
`forca continue` with Plotly (`diagram.one_parameter(diagram.read(folder), "F")`).
