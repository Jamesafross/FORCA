# Forca: every command runs scripts/run.jl; `make help` lists commands and modes.
#
#   PARAMS=file.yaml     the shared settings file (default params/default.settings.yaml)
#   MODEL=name|path      a model: an example name (make models) or a .yaml file
#   SET="k=v k2=v2"      override parameters (b=2.5) or settings (continuation.range1=[1.0,3.0])
#   MODE=...             mode of sim / explore / bank;  STAGE=... stage of pipeline
#   DIR=                 make test-part: the folders of test/ to run
#   NAME=                make test-exact / test-auto / auto-reference: one model of test/exact or test/auto
#   NAME=, FROM=, NOTE=  make bank MODE=add: the set's name, the sampled set to save (label:n), a note
#   FROM=, VARY=         make onset / continue: the set (label:n or bank:name) and the parameter(s) to move (a,b or all)
#   THREADS=auto         Julia threads (sampling runs in parallel)
#   ROOT=folder          make app: the folder whose model and settings files the app lists
PARAMS ?= params/default.settings.yaml
MODEL ?=
SET ?=
MODE ?=
STAGE ?=
DIR ?=
NAME ?=
FROM ?=
NOTE ?=
FILE ?=
THREADS ?= auto
VARY ?=
ARGS = $(PARAMS) $(if $(MODEL),model=$(MODEL)) $(SET)
JULIA ?= julia
# make app: python3 only creates the virtual environment app/.venv, which holds the app's packages
PYTHON3 ?= python3
VENV ?= $(CURDIR)/app/.venv
PYTHON = $(VENV)/bin/python
ROOT ?= .
RUN = $(JULIA) --project=cli -t $(THREADS) scripts/run.jl

# After a change Julia compiles Forca for some minutes. For the longest part it would use half of
# the processors: give it four
export JULIA_IMAGE_THREADS ?= 4

# make install: the folder on your PATH that gets the forca command
BIN ?= $(HOME)/.local/bin

.PHONY: help setup install test test-part test-exact test-auto auto-setup auto-reference format types hooks docs check continue diagram instabilities field onset sim explore pipeline bank models app app-setup clean

help:       ## list commands and modes
	@$(RUN) help

setup:      ## install packages (first time only)
	$(JULIA) --project=cli -e 'using Pkg; Pkg.develop(path="."); Pkg.add("Plots"); Pkg.instantiate(); Pkg.precompile()'
	$(JULIA) --project=docs -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'

install:    ## put the forca command on your PATH (a link in ~/.local/bin; BIN=folder for another)
	@mkdir -p "$(BIN)" && ln -sf "$(CURDIR)/bin/forca" "$(BIN)/forca" && echo "Installed $(BIN)/forca"
	@case ":$$PATH:" in *":$(BIN):"*) echo "Try:  forca help";; \
	  *) echo "$(BIN) is not on your PATH yet: add this line to ~/.bashrc (or ~/.zshrc) and open a new terminal:"; \
	     echo "  export PATH=\"$(BIN):\$$PATH\"";; esac

test:       ## run the test suite
	$(JULIA) --project=. -e 'using Pkg; Pkg.test()'

test-part:  ## only some folders of test/: DIR="pde delays"
	$(JULIA) --project=cli test/runtests.jl $(DIR)

test-exact: ## only the comparisons with exact solutions (test/exact): NAME=cusp for one
	$(JULIA) --project=cli test/exact/run.jl $(NAME)

test-auto:  ## only the comparisons with AUTO-07p (part of make test), see test/auto/README.md: NAME=morris-lecar for one
	$(JULIA) --project=cli test/auto/run.jl $(NAME)

auto-setup: ## download and compile AUTO-07p, for make auto-reference (first time only; needs gfortran)
	test/auto/setup_auto.sh

auto-reference: ## run AUTO-07p and save its numbers for the tests: NAME=morris-lecar for one
	$(JULIA) --project=cli test/auto/save_reference.jl $(NAME)

hooks:      ## check the format of the Julia files in every git commit (once per clone)
	git config core.hooksPath .githooks

format:     ## format the Julia code (Blue style, see .JuliaFormatter.toml); CI checks it
	$(JULIA) --project=@forca-format -e 'using Pkg; Pkg.add(name="JuliaFormatter", version="2.15.0"); using JuliaFormatter; format(".")'

types:      ## check the types with JET, without running the code (5 minutes); CI checks it
	$(JULIA) --project=@forca-types -e 'using Pkg; Pkg.develop(path="."); Pkg.add(name="JET", version="0.13")'
	$(JULIA) --project=@forca-types test/check_types.jl

docs:       ## build the documentation site in docs/build
	$(JULIA) --project=docs docs/make.jl

check:      ## steady states and their stability (instant)
	$(RUN) check $(ARGS)

continue:   ## follow steady states and what branches off them: MODE=steady-state|pattern|cycle|wave|all|two-par  FROM=turing:1 | bank:name  VARY=a (two-par: a,b)
	$(RUN) continue $(MODE) $(ARGS) $(if $(FROM),continuation.set=$(FROM)) $(if $(VARY),continuation.vary=$(VARY))

diagram:    ## redraw the XPP-style bifurcation diagram of the last `continue` (same PARAMS/SET)
	$(RUN) diagram $(ARGS)

instabilities: ## where the uniform state loses stability, at every wavelength (Hopf / Turing / Turing–Hopf), and onset map
	$(RUN) instabilities $(ARGS)

field: instabilities   # its old name

onset:      ## exact bifurcations around one set: FROM=turing_hopf:3 | bank:name  VARY=a (default: every sampled parameter)
	$(RUN) onset $(ARGS) $(if $(FROM),onset.set=$(FROM)) $(if $(VARY),onset.vary=$(VARY))

sim:        ## MODE=point (default) | space | replot | compare
	$(RUN) sim $(MODE) $(ARGS)

explore:    ## MODE=sample (default) | static | regroup | simulate | sweep | sensitivity
	$(RUN) explore $(MODE) $(ARGS)

pipeline:   ## all stages, or STAGE=select | events | simpast
	$(RUN) pipeline $(STAGE) $(ARGS)

bank:       ## MODE=list (default) | add NAME=… [FROM=turing:1] [NOTE="…"] | import FILE=…: saved parameter sets
	$(RUN) bank $(MODE) $(ARGS) $(if $(NAME),bank.name=$(NAME)) $(if $(FROM),bank.from=$(FROM)) $(if $(NOTE),"bank.note=$(NOTE)") $(if $(FILE),bank.import=$(FILE))

models:     ## list the example models
	@$(RUN) models

app-setup:  ## install the browser app (first time only): Python packages and its Julia environment
	test -x $(PYTHON) || $(PYTHON3) -m venv $(VENV) || { echo "Could not create a virtual environment: on Ubuntu/Debian run  sudo apt install python3-venv  and try again"; exit 1; }
	$(PYTHON) -m pip install --upgrade pip
	$(PYTHON) -m pip install -r app/requirements.txt
	$(JULIA) --project=app/julia -e 'using Pkg; Pkg.develop(path="."); Pkg.add("Plots"); Pkg.instantiate()'
	cd app && JULIA=$(JULIA) $(PYTHON) -c 'import forca_bridge; forca_bridge.start(); print("The app is ready: make app, or forca app")'

app:        ## the browser app: choose a project, file and set, move parameters, run forca commands, see the results
	@test -x $(PYTHON) || { echo "Run  make app-setup  first"; exit 1; }
	FORCA_APP_ROOT="$(abspath $(ROOT))" JULIA=$(JULIA) $(PYTHON) -m streamlit run app/forca_app.py --browser.gatherUsageStats false --client.toolbarMode minimal

clean:      ## delete all results
	rm -rf results
