# AI 调用说明（命令行 JSON 接口）

CP2K BondDOS 提供无界面、无配置文件的命令行 JSON 接口，供 Claude Code、Codex 等 AI 代理或自动化脚本直接调用。

> **重要说明**：本程序**不运行 CP2K**，只对已算完的 CP2K 输出文件做后处理（`.mokp` + KS `.csr`、无 `&KPOINTS` 的 Γ 点文件夹，或 `.dos`/`.pdos`）。

## 一、安装

只需要命令行功能时（不需要 PySide6）：

```bash
pip install -r requirements-cli.txt
# 或从仓库安装命令行入口 `cp2k-bonddos`
pip install .
```

安装后可直接运行 `cp2k-bonddos ...`；未安装时在仓库根目录运行 `python main.py ...`（以下示例使用 `python main.py`）。

不想装 Python 时，直接用[发布页](https://github.com/TDChouQ/CP2K_BondDOS/releases)的单文件程序：Windows 用 `cp2k-bonddos.exe`，Linux 用 `cp2k-bonddos-linux-x86_64`。

> 发布页的 `CP2K_BondDOS.exe` 是图形界面程序，没有控制台输出，**不能**给 AI 调用。

默认输出中文提示；加 `--lang en`（位置不限）或设置 `BONDDOS_LANG=en` 换成英文。JSON 的键名、错误码和数值与语言无关。

随时可让 AI 先读自描述信息：

```bash
python main.py describe
```

`describe` 无论是否加 `--json` 都输出严格 JSON，内容直接由命令行解析器生成（所有子命令、参数、类型、默认值、可选值、错误码、退出码、符号约定、键写法与推荐流程）。

## 二、4 步标准工作流

1. **`inspect PATH --json`**：探测目录或 `.mokp` 的计算模式（`kpoint` / `gamma` / `dos_only` / `none`）、体系信息、一致性检查结果、哪些分析可用（及缺失时 CP2K 输入要补什么）以及 `suggested_commands`（JSON 参数数组，不含程序名，执行时在最前面加上 `cp2k-bonddos`）。
2. **`bonds PATH --dmin 0.5 --dmax 3.5 --json`**：只读结构不做矩阵计算，列出近邻原子对、晶格平移 `R`，并按“元素对 + 0.01 Å 键长”分组。组内的 `multiplicity` 是晶胞内不重复的键数，**不是配位数**。
3. **`cohp` / `pdos` / `charges` / `env` / `compare` / `bands`**：按需执行成键、原子 PDOS、电荷、配位环境、多算例比较或能带分析，无需手写 `cohp.in`。要和 LOBSTER 或文献的数值比较时，给 `cohp`、`env`、`compare` 加 `--basis minimal`（默认是 `ao`）。
4. **读取结果**：读 stdout 返回 JSON 的 `data` 字段（摘要/分组统计/截断前 N 条）以及 `files` 中列出的完整 CSV、LOBSTER 文件和 `*_report.json`。

## 三、完整示例（真实 MnO 算例）

以下输出均来自仓库自带的 `tests/fixtures/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear` 实跑结果（为了版面做了换行和节选，数值未改；绝对路径统一写成 `/path/to/...`，实际输出是你机器上的完整路径）。

### 第 1 步：`inspect`

```bash
python main.py inspect tests/fixtures/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear --json
```

实跑输出（节选关键字段）：

```json
{
  "ok": true,
  "schema": "bonddos.cli/1",
  "version": "2.0.0",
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
        "reason": "目录中没有 .dos 或 .pdos 文件",
        "cp2k_hint": "在 &DFT/&PRINT 中添加 &DOS 段"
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

### 第 2 步：`bonds`

```bash
python main.py bonds tests/fixtures/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear --dmin 1.5 --dmax 2.5 --json
```

实跑输出：

```json
{"ok": true, "schema": "bonddos.cli/1", "version": "2.0.0", "command": "bonds", "data": {"path": "/path/to/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear", "mode": "kpoint", "formula": "Mn1 O1", "n_atoms": 2, "dmin": 1.5, "dmax": 2.5, "periodic": "XYZ", "n_bonds": 6, "bonds": [{"index": 1, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-2 1 0]", "R": [-2, 1, 0], "length_A": 2.222500000000001}, {"index": 2, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-2 2 -1]", "R": [-2, 2, -1], "length_A": 2.2225}, {"index": 3, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-2 2 0]", "R": [-2, 2, 0], "length_A": 2.2224999999999993}, {"index": 4, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-1 1 -1]", "R": [-1, 1, -1], "length_A": 2.222500000000001}, {"index": 5, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-1 1 0]", "R": [-1, 1, 0], "length_A": 2.2225}, {"index": 6, "a": 1, "b": 2, "elements": ["Mn", "O"], "label": "Mn1–O2 [-1 2 -1]", "R": [-1, 2, -1], "length_A": 2.2224999999999993}], "shells": [{"pair": "Mn-O", "elements": ["Mn", "O"], "length_bin_A": 2.22, "length_A_mean": 2.2225, "length_A_min": 2.2224999999999993, "length_A_max": 2.222500000000001, "multiplicity": 6, "sample_bond": {"a": 1, "b": 2, "R": [-2, 1, 0]}}]}, "files": [], "warnings": []}
```

### 第 3 步：`cohp` 与 `charges`

```bash
python main.py cohp tests/fixtures/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear --auto 1.8 2.6 --no-files --limit 3 --json
```

实跑关键字段（`n_bonds=6`、`truncated=true`、`limit=3`）：

- `energy_zero_eV`: `13.62476096953513`
- `settings.cohp_gauge_effective`: `"ecov"`
- `checks_passed`: `true`
- `groups[0]`（6 根等价 Mn–O 键聚合）：
  - `pair`: `"Mn-O"`, `length_bin_A`: `2.22`, `mode`: `"IMAGE"`, `count`: `6`, `computed_count`: `6`, `excluded_count`: `0`
  - `minus_ICOHP_eV`: `{"mean": 0.45342907291085416, "min": 0.45342907024780443, "max": 0.4534290743991125}`
  - `integrals.COOP.total.mean`: `0.0764792820846427`
  - `integrals.COBI.total.mean`: `0.24280559848136232`
- 去掉 `--no-files` 时默认把全部 CSV、LOBSTER 文件和 `*_report.json` 写入 `./bonddos_out`；即使 `--limit` 截断了 JSON 里的 `data.bonds`，`*_bonds.csv` 仍包含全部 6 根键。

```bash
python main.py charges tests/fixtures/real_cp2k_2026.2/MnO_fm_uks_3x3x3_smear --json
```

实跑输出（`atoms` 与 `totals`）：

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

> `--out` 请指向单独的结果文件夹。程序会拒绝覆盖它读入的文件，但同名的旧结果和文件夹里其他同名文件（例如 `POSCAR`）会被覆盖。

## 四、JSON 信封格式

所有子命令加 `--json` 后，stdout **只输出一个严格 JSON 文档**（`NaN`/`Infinity` 自动转为 `null`，非 UTF-8 管道自动使用 `ensure_ascii=True`）。

成功：

```json
{
  "ok": true,
  "schema": "bonddos.cli/1",
  "version": "2.0.0",
  "command": "cohp",
  "data": {},
  "files": [{"path": "...", "kind": "bonds_csv", "description": "..."}],
  "warnings": []
}
```

失败：

```json
{
  "ok": false,
  "schema": "bonddos.cli/1",
  "version": "2.0.0",
  "command": "cohp",
  "error": {"code": "usage", "message": "...", "hint": "..."},
  "warnings": []
}
```

## 五、错误码与退出码

错误码（封闭列表）：

| 错误码 | 含义 |
|---|---|
| `usage` | 命令行参数或调用方式有误（含 argparse 报错、配置文件与命令行参数混用） |
| `file_not_found` | 指定的文件或文件夹不存在 |
| `no_input_found` | 目录中没有可用的 `.mokp` 或完整的 Γ 点输出文件 |
| `ambiguous_input` | 存在多个候选输入（如多个 `.mokp` 或多组 KS 文件），需显式指定 |
| `missing_data` | 缺少计算所需的矩阵或字段（例如 S(k) 或 H(k)） |
| `invalid_value` | 参数取值非法，或输出路径与输入文件相同 |
| `internal` | 未预期的内部错误（`message` 含异常类型；加 `--debug` 才在 stderr 打印 traceback） |

退出码：

| 退出码 | 含义 |
|---|---|
| `0` | 成功 |
| `1` | 运行失败（`ok=false`，见 `error`） |
| `2` | 用法错误（`ok=false, code=usage`），或数据一致性检查未通过（`ok=true, data.checks_passed=false`，适用于 `--check` / `gamma-check`） |

任何命令只要一致性检查未通过，都会设置 `data.checks_passed = false` 并在 `warnings` 中提示数值不可靠。

## 六、符号与状态约定

- **COHP**：原始 COHP 负值成键、正值反键；`minus_ICOHP_eV`（`= -ICOHP`）正值成键，单位 eV。AO 表象默认使用 `ecov`（共价键能规范，平移不变）。
- **COOP**：正值成键、负值反键，单位 e。
- **COBI**：正值成键键级（Löwdin 为 Wiberg 型，AO 为 Mayer 型）。
- **和 LOBSTER 的定义差别**：JSON 和 CSV 里的 COHP、COOP 是 A→B 与 B→A 两个方向之和，等于 LOBSTER 定义的 2 倍；`*.lobster` 文件已除以 2。COBI 不需要换算。换算后，`--basis minimal` 的 ICOBI 可以和 LOBSTER 比较（8 种材料差别不超过 0.09）；ICOHP 只能比强弱顺序。
- **电荷与磁矩**：电荷 = `Z_eff - 总布居`；UKS 磁矩 = `up - down`。
- **最小基组**：`--basis minimal` 没有 COOP；`cohp` 返回的 `data.minimal_basis.spilling` 是漏掉的电子比例，超过 0.05 会有警告。认不出基组时返回错误，改用 `--basis ao`。
- **能带**：`bands` 返回的误差估计大于 0.05 eV 时，网格点之间的能量不可靠，应加密 k 网格。
- **带隙**：`partial_occupation` 为 `true` 或 `gap_eV` 为负时，体系有部分占据（金属或用了展宽），`gap_eV` 不能当作带隙。上面 MnO 例子就是这种情况。
- **键状态**：
  - `ok`：正常。
  - `nyquist`：`|R|` 等于 k 网格尺寸一半，R 与 −R 混叠。
  - `gamma`：该方向只有 1 个 k 点，镜像叠加。
  - `aliased` / `nonperiodic`：未计算，JSON 中积分为 `null`（绝不是 `0`），且不计入 `groups` 均值。

## 七、可粘贴到 CLAUDE.md / AGENTS.md 的提示块

```markdown
## CP2K BondDOS 后处理工具
- 本工具不运行 CP2K，只对已完成的 CP2K 输出做后处理。
- 调用前可运行 `cp2k-bonddos describe`（或 `python main.py describe`）获取全部命令与约定。
- 所有命令一律加 `--json` 调用，并按退出码与 `ok`、`data.checks_passed` 判断结果：
  1. `inspect <路径> --json` 探测模式、检查结果和 `suggested_commands`
  2. `bonds <路径> --dmin 0.5 --dmax 3.5 --json` 查看有哪些键长（`multiplicity` 不是配位数）
  3. `cohp <路径> --auto <dmin> <dmax> --basis minimal --json` / `pdos <路径> --json` / `charges <路径> --json`；
     配位环境 `env <路径> --basis minimal --json`，多算例比较 `compare <路径1> <路径2> --basis minimal --json`，能带 `bands <路径> --json`
  4. 从 `data` 读取摘要与分组均值；需要明细时读取 `files` 中的 CSV（不受 `--limit` 截断）
- `suggested_commands` 不含程序名，执行时在最前面加 `cp2k-bonddos`。
- `aliased` / `nonperiodic` 键的积分是 `null`，不要当成 `0`。
- `--out` 指向单独的结果文件夹，不要指向 CP2K 原始数据文件夹。
- 若 `data.checks_passed` 为 `false`，先向用户说明数据检查未通过、数值不可靠。
```
