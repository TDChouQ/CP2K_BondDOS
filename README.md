# CP2K BondDOS

[中文说明](https://github.com/TDChouQ/CP2K_BondDOS/blob/main/README.zh-CN.md) · [Tutorial](https://github.com/TDChouQ/CP2K_BondDOS/blob/main/docs/en/tutorial.md) · [Methods](https://github.com/TDChouQ/CP2K_BondDOS/blob/main/docs/en/methods.md) · [Examples](https://github.com/TDChouQ/CP2K_BondDOS/blob/main/examples/bonding/README.md) · [Download](https://github.com/TDChouQ/CP2K_BondDOS/releases)

CP2K BondDOS analyzes chemical bonding from finished CP2K calculations: COHP, COOP and COBI between any two atoms, density of states, charges and band structures. It works directly with the matrices written by CP2K (2026.2 or later), for k-point calculations and for Γ-point calculations with OT. It has a window for Windows and a command line for all systems, both in English and Chinese.

![Bands of antiferromagnetic NiO colored by the Ni–O COHP](https://raw.githubusercontent.com/TDChouQ/CP2K_BondDOS/main/docs/images/gui_bands_en.png)

| Function | What it gives |
|---|---|
| COHP, COOP, COBI | curves and integrals for single bonds, all bonds in a distance range, or orbital pairs |
| Minimal basis | projection on one function per valence orbital, as in LOBSTER; the ICOBI of 8 materials agrees with LOBSTER within 0.09 ([table](https://github.com/TDChouQ/CP2K_BondDOS/blob/main/docs/en/methods.md)) |
| Coordination | polyhedron, bond strength, distortion and effective coordination number of every atom; p- and d-band centers |
| Comparison | the same kind of bond in several calculations side by side, with a warning when their settings differ |
| Bands | band structure from the k mesh of the bonding calculation, colored by orbital or by the COHP of a bond |
| DOS and charges | PDOS of any atom or group without splitting the KIND, band centers, Mulliken and Löwdin charges, magnetic moments |
| Export | CSV, LOBSTER files (read by pymatgen and LobsterPy), text for Origin, figures, a results summary and a methods paragraph |
| Scripts and AI agents | every command has `--json` output ([description](https://github.com/TDChouQ/CP2K_BondDOS/blob/main/docs/en/ai_cli.md)) |

## Install

| System | How |
|---|---|
| Windows, window | download `CP2K_BondDOS.exe` from the [release page](https://github.com/TDChouQ/CP2K_BondDOS/releases) and start it |
| Windows, command line | download `cp2k-bonddos.exe` |
| Linux, command line | download `cp2k-bonddos-linux-x86_64`, then `chmod +x` |
| Any system with Python 3.10+ | `pip install "cp2k-bonddos[bands]"` |

With `[gui]` instead of `[bands]`, pip also installs the window; start it with `cp2k-bonddos` without arguments.
The command line prints Chinese by default. Use `--lang en` or set `BONDDOS_LANG=en`. The window has a language button at the lower left.

## Use

1. Add three things to the CP2K input of a single-point calculation: `&KPOINTS`, enough empty orbitals (`ADDED_MOS`) with diagonalization, and the output of `&MO_KP` and `&KS_CSR_WRITE`. `cp2k-bonddos template` prints them; details are in [CP2K input](https://github.com/TDChouQ/CP2K_BondDOS/blob/main/docs/en/cp2k_input.md).
2. Run CP2K. BondDOS does not run it for you.
3. Drop the folder into the window, or use the command line:

```bash
cp2k-bonddos inspect run/                                  # what is there, and do the checks pass
cp2k-bonddos cohp run/ --auto 1.8 2.2 --basis minimal --plot
cp2k-bonddos env run/ --basis minimal                      # coordination polyhedra
cp2k-bonddos bands run/ --plot                             # band structure
cp2k-bonddos compare pristine/ doped/ --basis minimal      # several calculations
cp2k-bonddos pdos run/ --group "Ni: Ni" --group "O: 3,4" --plot pdos.png
```

To try it without CP2K, download the [example data](https://github.com/TDChouQ/CP2K_BondDOS/blob/main/examples/bonding/README.md).

## Read before you compare numbers

* −ICOHP in the window, CSV and JSON is the sum of both directions A→B and B→A, twice the value of LOBSTER. The `*.lobster` files use the definition of LOBSTER. ICOBI needs no conversion.
* The window uses the minimal basis by default. The default of the command line is still `ao`, the basis set of CP2K itself. Its ICOHP is good for trends within one set of settings, not for comparison with LOBSTER; with TZVP or larger basis sets use `--basis minimal`.
* With `--basis minimal`, ICOBI can be compared with LOBSTER values. ICOHP is 1.06 to 1.68 times that of LOBSTER, so compare the order of bond strengths only.
* Check the convergence with the k mesh. The program warns when the mesh is too coarse for a bond or for the bands.

## Tests

`python -m pytest tests -q` runs 177 tests. They include CP2K 2026.2 output of Si and MnO, for which k-point results agree with Γ-point supercells to 10⁻⁷ eV, and synthetic models with known results. The bands agree with those printed by CP2K within 0.013 eV for silicon and 0.031 eV for NiO (occupied bands, 4×4×4 mesh).

## Build

`build_windows.bat` makes the window program, `build_linux.sh` the single-file command-line program. Both need Python 3.10 or later.

## License

[MIT](https://github.com/TDChouQ/CP2K_BondDOS/blob/main/LICENSE). The coefficients in `bonddos/data/minimal_basis.json.gz` were computed from the MOLOPT basis set files distributed with [CP2K](https://github.com/cp2k/cp2k).

Changes: [CHANGELOG](https://github.com/TDChouQ/CP2K_BondDOS/blob/main/CHANGELOG.md) (Chinese). Questions and errors: [issues](https://github.com/TDChouQ/CP2K_BondDOS/issues).
