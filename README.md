# IPSP Lab 5: Programmable Photonics

This repository contains the material for Laboratory 5 of the Integrated Photonics Systems and Projects (IPSP) course. The notebook defines a programmable Mach–Zehnder unit cell (PUC), connects seven PUCs in a fixed two-square waveguide mesh, and programs the same hardware as a tunable splitter/router and as a ring resonator.

## Requirements

- Git
- Python 3.12 (the required version is recorded in [`.python-version`](./.python-version))
- [`uv`](https://docs.astral.sh/uv/getting-started/installation/), for creating the environment and installing the project dependencies
- Jupyter support, either through Visual Studio Code with the Jupyter extension or JupyterLab

Use a terminal available on your operating system (PowerShell on Windows, Terminal on macOS, or a shell on Linux).

## Get started

Clone the repository and enter its directory:

```bash
git clone https://github.com/cccanvas-upv/ipsp-lab5.git
cd ipsp-lab5
```

Install the project dependencies from the lock file:

```bash
uv sync
```

`uv` creates a local `.venv` environment and installs the pinned dependency set from [`uv.lock`](./uv.lock). If Python 3.12 is not already installed, `uv` can install it when needed; otherwise, install Python 3.12 first and run `uv sync` again.

The repository follows the setup of [Laboratory 3](https://github.com/cccanvas-upv/ipsp-lab3) and [Laboratory 4](https://github.com/cccanvas-upv/ipsp-lab4), but has its own environment and Git history. The optical model only needs NumPy and Matplotlib; FEMWELL, GDSfactory, SAX and the earlier repositories are not required. The supplied model module is installed into the project environment by `uv sync`.

## Open the notebook

### Visual Studio Code

1. Open the cloned `ipsp-lab5` folder in Visual Studio Code.
2. Install the Microsoft **Jupyter** extension if it is not already installed.
3. Open [`50_Programmable_Photonics.ipynb`](./50_Programmable_Photonics.ipynb).
4. Select the project environment as the notebook kernel. It should appear as `.venv` or `Python 3.12`.
5. Run the cells from top to bottom and complete the exercises where indicated.

### JupyterLab

From the repository directory, launch JupyterLab using the project environment:

```bash
uv run --with jupyterlab jupyter lab
```

Then open [`50_Programmable_Photonics.ipynb`](./50_Programmable_Photonics.ipynb) in the browser tab that opens.

## Laboratory activities

- **LO1. Programmable Unit Cell:** derive the MZI transfer matrix and relate its two arm phases to bar/cross states, variable power coupling and common phase.
- **LO2. Waveguide Mesh and Routing:** inspect the fixed seven-PUC mesh, program a tunable splitter, reroute its output and compensate unequal path losses.
- **LO3. Programmable Ring Resonator:** close a four-BUL round trip, compare the full mesh response with an analytical check, and study FSR, critical coupling, phase tuning and opening the loop.

The notebook contains executable starting examples, figures and answer cells. Students change the programming parameters and explain the resulting optical responses. The optional connection to Lab 4 heater calibration is conceptual and does not load files from that repository. Suggested duration: 2.5–3 hours.

## Model checks

Run the physical checks using the project environment:

```bash
uv run python -m unittest discover -s tests -p test_physics.py -v
```

The checks cover the MZI construction, lossless power conservation, reciprocity, splitter routing, lossy feedback, critical coupling, phase tuning and opening the ring. They use Python's built-in `unittest` module.

For notebook validation or re-execution tooling, install the optional dependencies with `uv sync --extra validation`. These add `nbformat` and `nbclient`; they are not needed to run the optical model.

## Repository contents

- [`50_Programmable_Photonics.ipynb`](./50_Programmable_Photonics.ipynb) — student notebook, including example outputs and figures.
- [`programmable_photonics.py`](./programmable_photonics.py) — compact PUC models, square-mesh connectivity, reciprocal feedback solver and schematic plotting.
- [`tests/test_physics.py`](./tests/test_physics.py) — physical consistency checks.
- [`TEACHING_GUIDE.md`](./TEACHING_GUIDE.md) — Spanish teaching notes, suggested timing and reference answers.
- [`pyproject.toml`](./pyproject.toml) and [`uv.lock`](./uv.lock) — project metadata and reproducible dependency definitions.
- [`.python-version`](./.python-version) — Python version used for the laboratory.
- [`.gitignore`](./.gitignore) — excludes generated Python files, virtual environments and notebook checkpoints.
