# AI CLI Reference (JSON Interface)

CP2K BondDOS provides a headless, config-free command-line JSON interface for direct use by AI agents such as Claude Code or Codex and by automation scripts.

> **Important**: This program **does not run CP2K**. It only post-processes completed CP2K output files (`.mokp` + KS `.csr`, Γ-point folders without `&KPOINTS`, or `.dos`/`.pdos`).

## 1. Installation

If you only need the command-line tool (no PySide6 required):

```bash
pip install -r requirements-cli.txt
# or install the `cp2k-bonddos` entry point from the repository
pip install .
```

After installing, run `cp2k-bonddos ...`; without installing, run `python main.py ...` from the repository root (used in the examples below).

If you do not want to install Python, download the single-file executable from the [release page](https://github.com/TDChouQ/CP2K_BondDOS/releases): `cp2k-bonddos.exe` on Windows, or `cp2k-bonddos-linux-x86_64` on Linux.

> `CP2K_BondDOS.exe` on the release page is the GUI application; it has no console output and **cannot** be called by AI agents.

Messages default to Chinese; pass `--lang en` (anywhere on the command line) or set `BONDDOS_LANG=en` for English. JSON keys, error codes, and numeric values do not depend on the language.

An AI agent can read the self-description at any time:

```bash
python main.py describe
```

`describe` always outputs strict JSON with or without `--json`, generated directly from the argument parser (all subcommands, arguments, types, defaults, choices, error codes, exit codes, sign conventions, bond syntax, and recommended workflow).

## 2. Standard 4-Step Workflow

1. **`inspect PATH --json`**: detects the calculation mode (`kpoint` / `gamma` / `dos_only` / `none`), system metadata, consistency checks, available analyses (with CP2K input hints for anything missing), and `suggested_commands` (JSON argument arrays without the program name; prepend `cp2k-bonddos` when running them).
2. **`bonds PATH --dmin 0.5 --dmax 3.5 --json`**: reads only the structure (no matrices) and lists neighbor pairs, lattice translations `R`, and groups binned by element pair and 0.01 Å bond length. `multiplicity` is the number of distinct bonds in the cell, **not the coordination number**.
3. **`cohp` / `pdos` / `charges` / `env` / `compare` / `bands`**: runs bonding, atomic PDOS, charge, coordination, comparison, or band analysis without writing `cohp.in`. To compare numerically with LOBSTER or the literature, add `--basis minimal` to `cohp`, `env`, and `compare` (default is `ao`).
4. **Read results**: read the `data` field of the JSON on stdout (summary, group statistics, and truncated first N entries) and the full CSV, LOBSTER, and `*_report.json` files listed in `files`.

## 3. Complete Example (Real MnO Calculation)

The outputs below come from running against `tests/fixtures/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear` in this repository (wrapped and excerpted for readability with all numeric values unchanged; absolute paths are written as `/path/to/...`, whereas actual output contains full paths on your machine).

### Step 1: `inspect`

```bash
python main.py inspect tests/fixtures/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear --json
```

Key fields from the output:

```json
{
  "ok": true,
  "schema": "bonddos.cli/1",
  "version": "2.0.1",
  "command": "inspect",
  "data": {
    "mode": "kpoint",
    "files": {
      "counts": {"dos": 0, "pdos": 0, "mokp": 1, "csr": 54, "out": 0}
    },
    "system": {
      "formula": "Mn1 O1",
      "atoms": 2,
      "elements": {"Mn": [1], "O": [2]},
      "nao": 14,
      "nmo": 14,
      "nkp": 27,
      "nspins": 2,
      "mesh": "3×3×3",
      "full_mesh": true,
      "vbm_eV": 12.82594759826525,
      "cbm_eV": 12.265288965509043,
      "gap_eV": -0.5606586327562066,
      "partial_occupation": true,
      "electrons": 21.00000000000362,
      "energy_zero_eV": 13.62476096953513,
      "has_H": true,
      "has_S": true,
      "h_source": "KS_CSR_WRITE",
      "is_gamma_only": false
    },
    "checks_passed": true,
    "available": {
      "cohp": {"available": true, "reason": null, "cp2k_hint": null},
      "coop": {"available": true, "reason": null, "cp2k_hint": null},
      "cobi": {"available": true, "reason": null, "cp2k_hint": null},
      "pdos": {"available": true, "reason": null, "cp2k_hint": null},
      "charges": {"available": true, "reason": null, "cp2k_hint": null},
      "dos": {
        "available": false,
        "reason": "No .dos or .pdos files found in the directory",
        "cp2k_hint": "Add a &DOS section under &DFT/&PRINT"
      }
    },
    "suggested_commands": [
      ["bonds", "/path/to/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear", "--dmin", "1.89", "--dmax", "2.78", "--json"],
      ["cohp", "/path/to/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear", "--auto", "1.89", "2.78", "--json"],
      ["pdos", "/path/to/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear", "--json"],
      ["charges", "/path/to/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear", "--json"]
    ]
  },
  "files": []
}
```

### Step 2: `bonds`

```bash
python main.py bonds tests/fixtures/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear --dmin 1.5 --dmax 2.5 --json
```

Output:

```json
{"ok": true, "schema": "bonddos.cli/1", "version": "2.0.1", "command": "bonds", "data": {"path": "/path/to/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear", "mode": "kpoint", "formula": "Mn1 O1", "n_atoms": 2, "dmin": 1.5, "dmax": 2.5, "periodic": "XYZ", "n_bonds": 6, "bonds": [{"index": 1, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-2 1 0]", "R": [-2, 1, 0], "length_A": 2.222500000000001}, {"index": 2, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-2 2 -1]", "R": [-2, 2, -1], "length_A": 2.2225}, {"index": 3, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-2 2 0]", "R": [-2, 2, 0], "length_A": 2.2224999999999993}, {"index": 4, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-1 1 -1]", "R": [-1, 1, -1], "length_A": 2.222500000000001}, {"index": 5, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-1 1 0]", "R": [-1, 1, 0], "length_A": 2.2225}, {"index": 6, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-1 2 -1]", "R": [-1, 2, -1], "length_A": 2.2224999999999993}], "shells": [{"pair": "Mn-O", "elements": ["Mn", "O"], "length_bin_A": 2.22, "length_A_mean": 2.2225, "length_A_min": 2.2224999999999993, "length_A_max": 2.222500000000001, "multiplicity": 6, "sample_bond": {"a": 1, "b": 2, "R": [-2, 1, 0]}}]}, "files": [], "warnings": []}
```

### Step 3: `cohp` and `charges`

```bash
python main.py cohp tests/fixtures/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear --auto 1.8 2.6 --no-files --limit 3 --json
```

Key output fields (`n_bonds=6`, `truncated=true`, `limit=3`):

- `energy_zero_eV`: `13.62476096953513`
- `settings.cohp_gauge_effective`: `"ecov"`
- `checks_passed`: `true`
- `groups[0]` (aggregate of the 6 equivalent Mn–O bonds):
  - `pair`: `"Mn-O"`, `length_bin_A`: `2.22`, `mode`: `"IMAGE"`, `count`: `6`, `computed_count`: `6`, `excluded_count`: `0`
  - `minus_ICOHP_eV`: `{"mean": 0.45342907291085416, "min": 0.45342907024780443, "max": 0.4534290743991125}`
  - `integrals.COOP.total.mean`: `0.0764792820846427`
  - `integrals.COBI.total.mean`: `0.24280559848136232`
- Removing `--no-files` writes all CSV files, LOBSTER files, and `*_report.json` to `./bonddos_out` by default; even when `--limit` truncates `data.bonds` in JSON, `*_bonds.csv` still contains all 6 bonds.

```bash
python main.py charges tests/fixtures/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear --json
```

Output (`atoms` and `totals`):

```json
{
  "atoms": [
    {"atom": 1, "element": "Mn", "z_eff": 15.0, "mulliken_pop": 14.107452031467158, "mulliken_charge": 0.8925479685328419, "lowdin_pop": 14.166389182046204, "lowdin_charge": 0.8336108179537955, "mulliken_moment": 4.584437239483498, "lowdin_moment": 4.547250854676028},
    {"atom": 2, "element": "O", "z_eff": 6.0, "mulliken_pop": 6.892547968536459, "mulliken_charge": -0.8925479685364586, "lowdin_pop": 6.833610817957416, "lowdin_charge": -0.8336108179574158, "mulliken_moment": 0.4155627605105052, "lowdin_moment": 0.45274914531797483}
  ],
  "totals": {
    "z_eff_sum": 21.0,
    "mulliken_pop_sum": 21.000000000003617,
    "mulliken_charge_sum": -3.61666252501891e-12,
    "lowdin_pop_sum": 21.00000000000362,
    "lowdin_charge_sum": -3.6202152386977104e-12,
    "mulliken_moment_sum": 4.999999999994003,
    "lowdin_moment_sum": 4.999999999994003
  }
}
```

> Point `--out` to a dedicated output folder. The program refuses to overwrite files it read as input, but older results and any other files sharing the same names (for example, `POSCAR`) in that folder will be overwritten.

## 4. JSON Envelope Format

With `--json`, every subcommand writes **exactly one strict JSON document** to stdout (`NaN`/`Infinity` become `null`, and non-UTF-8 pipes automatically use `ensure_ascii=True`).

Success:

```json
{
  "ok": true,
  "schema": "bonddos.cli/1",
  "version": "2.0.1",
  "command": "cohp",
  "data": {},
  "files": [{"path": "...", "kind": "bonds_csv", "description": "..."}],
  "warnings": []
}
```

Failure:

```json
{
  "ok": false,
  "schema": "bonddos.cli/1",
  "version": "2.0.1",
  "command": "cohp",
  "error": {"code": "usage", "message": "...", "hint": "..."},
  "warnings": []
}
```

## 5. Error Codes and Exit Codes

Error codes (closed list):

| Error code | Meaning |
|---|---|
| `usage` | Invalid CLI arguments or invocation (including argparse errors and mixing a config file with CLI arguments) |
| `file_not_found` | Specified file or folder does not exist |
| `no_input_found` | No usable `.mokp` or complete Γ-point output files found in the directory |
| `ambiguous_input` | Multiple candidate inputs found (e.g., multiple `.mokp` files or KS sets); specify explicitly |
| `missing_data` | Missing matrix or field required for the analysis (e.g., S(k) or H(k)) |
| `invalid_value` | Invalid parameter value, or output path matches an input file |
| `internal` | Unexpected internal error (`message` includes exception type; stderr prints a traceback only with `--debug`) |

Exit codes:

| Exit code | Meaning |
|---|---|
| `0` | Success |
| `1` | Runtime failure (`ok=false`; see `error`) |
| `2` | Usage error (`ok=false, code=usage`), or failed data consistency checks (`ok=true, data.checks_passed=false`, for `--check` / `gamma-check`) |

Whenever any consistency check fails, the command sets `data.checks_passed = false` and warns in `warnings` that the computed numbers are unreliable.

## 6. Sign and Status Conventions

- **COHP**: raw COHP is negative for bonding and positive for antibonding; `minus_ICOHP_eV` (`= -ICOHP`) is positive for bonding, in eV. The AO representation defaults to `ecov` (covalent bond energy gauge, shift invariant).
- **COOP**: positive for bonding, negative for antibonding, in electrons (e).
- **COBI**: positive bond order (Wiberg-type in Löwdin, Mayer-type in AO).
- **Definition difference from LOBSTER**: COHP and COOP in JSON and CSV sum both directions, A→B and B→A, so they equal twice LOBSTER's definition; `*.lobster` files are already divided by 2. COBI needs no conversion. After conversion, ICOBI from `--basis minimal` can be compared with LOBSTER (within 0.09 across 8 materials); ICOHP should be compared only by ordering.
- **Charges and magnetic moments**: charge = `Z_eff - total population`; UKS magnetic moment = `up - down`.
- **Minimal basis**: `--basis minimal` has no COOP. `data.minimal_basis.spilling` from `cohp` reports the fraction of electrons missed (spilling) and warns above 0.05. If the basis set is unrecognized, the command returns an error; use `--basis ao` instead.
- **Bands**: when the estimated error returned by `bands` exceeds 0.05 eV, energies between mesh points are unreliable and you should use a denser k mesh.
- **Band gap**: when `partial_occupation` is `true` or `gap_eV` is negative, the system has partial occupation (metal or smearing) and `gap_eV` must not be interpreted as a band gap. The MnO example above is one such case.
- **Bond status**:
  - `ok`: normal.
  - `nyquist`: `|R|` equals half the k-mesh size, so R and −R are aliased.
  - `gamma`: only 1 k point along that direction, so periodic images are summed together.
  - `aliased` / `nonperiodic`: not computed; integrals are `null` in JSON (never `0`) and excluded from `groups` averages.

## 7. Snippet for CLAUDE.md / AGENTS.md

```markdown
## CP2K BondDOS Post-Processing Tool
- This tool does not run CP2K; it only post-processes completed CP2K outputs.
- Before calling it, run `cp2k-bonddos describe` (or `python main.py describe`) for all commands and conventions.
- Always pass `--json` and inspect the exit code, `ok`, and `data.checks_passed`:
  1. `inspect <path> --json` to detect mode, checks, and `suggested_commands`
  2. `bonds <path> --dmin 0.5 --dmax 3.5 --json` to inspect bond lengths (`multiplicity` is not the coordination number)
  3. `cohp <path> --auto <dmin> <dmax> --basis minimal --json` / `pdos <path> --json` / `charges <path> --json`;
     coordination: `env <path> --basis minimal --json`, comparison: `compare <path1> <path2> --basis minimal --json`, bands: `bands <path> --json`
  4. Read summaries and group averages from `data`; read full CSV files listed in `files` for complete rows (unaffected by `--limit`)
- `suggested_commands` omits the program name; prepend `cp2k-bonddos` when running them.
- Integrals for `aliased` / `nonperiodic` bonds are `null`; do not treat them as `0`.
- Point `--out` to a separate output folder, not the raw CP2K data folder.
- If `data.checks_passed` is `false`, tell the user first that data checks failed and values are unreliable.
```
