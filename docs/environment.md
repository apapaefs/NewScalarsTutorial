# Load the tutorial environment before starting

**This step is important: repeat it in every new terminal or SSH session.**
Installing packages once does not select that Python environment in later
sessions. All commands on this page go in your **terminal**, not in MadGraph
or at a Python `>>>` prompt.

Choose the section for your lesson:

- [Herwig and jet lessons on Timur](#herwig-and-jet-lessons-on-timur), including cut optimization.
- [Python-only lessons](#python-only-lessons): LHE analysis, four leptons, Higgs decays and coupling contours.
- [First-time setup](#first-time-setup), if you do not have a `.venv` directory yet.

The examples assume your repository is at `~/NewScalarsTutorial`. Change the
`cd` path if you saved it elsewhere. Run the remaining commands from the
directory containing `README.md` and `requirements-jets.txt`.

## Herwig and jet lessons on Timur

Use this sequence for the jet and cut-optimization tutorials. If `.venv` does
not exist yet, complete [first-time setup](#first-time-setup) first.

```bash
cd ~/NewScalarsTutorial
module load herwig
export PATH="$PWD/.venv/bin:$PATH"
hash -r
python -c "import sys; print(sys.executable)"
python -c "import numpy, matplotlib, six, uproot; print('Jet analysis environment OK')"
Herwig --version
```

**Check before continuing:** the Python path should contain
`NewScalarsTutorial/.venv/bin/`, the import check should print
`Jet analysis environment OK`, and Herwig should print its version.
If the import check fails, follow the [missing-package fix below](#missing-uproot-or-another-package).

`module load herwig` loads Timur's prepared Herwig installation. The `PATH`
line then selects your tutorial Python while keeping Herwig available;
`hash -r` clears cached command locations. Use this sequence instead of sourcing
a second activation script after loading Herwig. The
[instructor setup notes](jets_setup.md) cover installations on other machines.

## Python-only lessons

For the earlier LHE exercises and the coupling-contour exercise, activate the
tutorial Python environment:

```bash
cd ~/NewScalarsTutorial
source .venv/bin/activate
python -c "import sys; print(sys.executable)"
python -c "import numpy, matplotlib, six; print('Python analysis environment OK')"
```

Check that the path contains `NewScalarsTutorial/.venv/bin/` and that the
imports succeed. You do not need Herwig to analyse the supplied LHE files or
plot the coupling contours. When moving to a jet lesson, use the Timur
sequence above in a fresh terminal.

**Use `python` in the tutorial commands after loading the environment.**
Typing `python3.9` or `python3.12` explicitly can select a different interpreter
from the one where you installed the packages. The printed Python path is the
check that matters; the Timur `PATH` method need not add `(.venv)` to your prompt.

## First-time setup

Create the environment once, on the machine where you will run the tutorials.
If you already have a working `.venv`, keep it and skip the creation command.
From `NewScalarsTutorial`:

```bash
cd ~/NewScalarsTutorial
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-jets.txt
```

`requirements-jets.txt` includes the basic analysis packages **and Uproot**,
which reads the HwSim ROOT files. Installing only `requirements.txt`, as in
the first lesson, does not install Uproot.

The Python analyses also support Python 3.9. If that is the available version
on Timur, use `python3.9 -m venv .venv` for the creation command. The MadGraph
generation instructions were tested with Python 3.12. A virtual environment
on your laptop does not set up one on Timur: create it on each machine where
you work. Then return to the loading instructions for your lesson above.

## Missing Uproot or another package

An error such as `ModuleNotFoundError: No module named 'uproot'` means that
the Python interpreter you ran cannot find that package. Either it was not
installed there, or you selected a different Python interpreter.

Load the environment as above, then run:

```bash
python -m pip install -r requirements-jets.txt
python -c "import sys, numpy, matplotlib, six, uproot; print(sys.executable); print('All analysis packages available')"
```

Use `python -m pip` so installation and analysis use the **same interpreter**.
You normally install the packages once per environment; repeat this step if
packages are missing or the course requirements have changed.

If the printed path still points outside `.venv`, use `.venv/bin/python`
explicitly in place of `python` for both commands. Once the check passes,
rerun the failed analysis using that same interpreter, with all its original
filenames and options. For example, begin the optimization command with
`python jetanalyzer/optimize_bb4l.py` after the environment has been selected.
