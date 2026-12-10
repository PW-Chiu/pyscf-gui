# PySCF GUI

English | [中文](README.md)

An **unofficial** Windows desktop GUI for [PySCF](https://github.com/pyscf/pyscf). Build PySCF input files with checkboxes and a periodic table, get them checked automatically, look at the structure in 3D, and press Run.

> This project is not affiliated with or endorsed by the PySCF developers. It only calls the PySCF installed on your computer.

![Main window](docs/images/main_window.png)

## Features

- **Drop a file and run**: drag an `.inp` input file (an ordinary PySCF Python script) into the window and press **Run**. The output is shown live and saved as a `.out` file, either next to the input file or in a folder you choose.
- **Write inputs with checkboxes** (New file):
  - Methods: HF, DFT, MP2, CCSD, CCSD(T), CASSCF; references R / U / RO
  - Results to print or save: eV / kcal/mol / cm⁻¹, orbital energies, Mulliken charges, dipole moment, CASSCF natural occupations, xyz / molden / chk
  - **Single structure** or **scan** (up to 3 variables; one csv row per point, optional xyz trajectory)
  - **Geometry optimization** (energy minimization): one tick for a single structure finds the lowest-energy structure with the chosen method (HF, DFT, MP2, CCSD, CASSCF) before computing the results; uses [geomeTRIC](https://github.com/leeping/geomeTRIC)
- **Pick a molecule from the periodic table**: click elements to list candidate molecules (42 built-in molecules, or a PubChem search). Coordinates, charge and spin are filled in automatically.
- **Paste coordinates**: paste coordinates copied from Avogadro or other programs. Cartesian and Z-matrix formats both work.
- **Scan bonds and angles**: once a molecule is chosen, pick the bond length or angle to scan from a menu.
- **Automatic checks**: when you stop typing, the input is checked for syntax errors and undefined names, and the molecule is built once (electron count vs. spin, basis set). Errors point to the line.
- **3D preview**: ball-and-stick model on a black background; drag to rotate.
- **Progress bar**: 0 - 100%, with the time used and the estimated finish time (clock) at the bottom left. Scans count points; single points and optimizations are estimated from the convergence printed each cycle.
- **Results plot**: energy curve of a scan (a contour plot of the potential energy surface for 2 variables) or the energy of every optimization step. Click a point to see its structure, play the animation (an optimization goes step by step from the starting structure), save as PNG / GIF. Updates live while the calculation runs.
- **English / Chinese interface**: switch at any time with the Language menu in the button row; the choice is remembered. On the first start the Windows display language decides.
- **App guide** (F1) and **Molecule guide**, each in English and Chinese. Input files made by New file have Chinese comments.

| New file | Periodic table | Paste coordinates |
|---|---|---|
| ![New file](docs/images/new_file.png) | ![Periodic table](docs/images/periodic_table.png) | ![Paste coordinates](docs/images/paste_coordinates.png) |

## Install

Requires Windows and Python 3.10 or newer. Developed and tested on Windows 10, Python 3.10 and PySCF 2.15.1.

```powershell
git clone https://github.com/PW-Chiu/pyscf-gui.git
cd pyscf-gui
python -m venv venv
venv\Scripts\activate
pip install -r requirements.txt
```

## Run

```powershell
venv\Scripts\python.exe pyscf_gui.py
```

For a desktop shortcut, use the target `venv\Scripts\pythonw.exe pyscf_gui.py` (`pythonw.exe` opens no console window).

The Python used for calculations is found automatically: the `venv` next to `pyscf_gui.py`, the Python running the GUI, then Pythons on PATH. The first one with PySCF installed is used.

## Usage

1. Press **New file**, choose the molecule (periodic table, pasted coordinates, or the water example), the method and the results, then press **Create**.
2. Look at the check results (bottom left) and the 3D preview (right).
3. Choose the output folder and press **Run**.

For details, press **App guide** (or F1) in the app; for how to write molecules and scans, press **Molecule guide**.

## Files

| File | Contents |
|---|---|
| `pyscf_gui.py` | Main program (window, running calculations, New file dialog) |
| `input_builder.py` | Writes input files from the chosen options |
| `check_input.py` | Checks input files (syntax, pyflakes, builds the molecule once) |
| `molecule_view.py` | 3D molecule preview |
| `molecule_library.py` | Elements, built-in molecules, PubChem search, reading pasted coordinates |
| `molecule_picker.py` | Periodic table window and paste-coordinates window |
| `result_viewer.py` | Results plot: energy curves, energy surfaces, structure animations |
| `progress.py` | Estimates the calculation progress and the finish time |
| `i18n.py` | Interface language switching and Chinese translations |
| `app_guide.en.txt` / `app_guide.txt` | App guide (English / Chinese) |
| `molecule_guide.en.txt` / `molecule_guide.txt` | How to write molecules and scans (English / Chinese) |
| `examples/` | Example inputs (`h2o_error.inp` contains deliberate errors to show the checks) |

## Citing PySCF

The calculations are done by PySCF. If you publish results, please cite PySCF:

- Q. Sun *et al.*, "Recent developments in the PySCF program package", *J. Chem. Phys.* **153**, 024109 (2020).
- Q. Sun *et al.*, "PySCF: the Python-based simulations of chemistry framework", *WIREs Comput. Mol. Sci.* **8**, e1340 (2018).

If you use geometry optimization, please also cite geomeTRIC:

- L.-P. Wang and C. Song, "Geometry optimization made simple with translation and rotation coordinates", *J. Chem. Phys.* **144**, 214108 (2016).

Structures from PubChem come from [PubChem](https://pubchem.ncbi.nlm.nih.gov/) (NCBI).

## License

[MIT License](LICENSE). PySCF itself is licensed under the Apache License 2.0; this project contains no PySCF code.
