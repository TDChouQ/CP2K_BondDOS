# CP2K BondDOS

[English](README.md) · [使用教程](docs/使用教程.md) · [方法说明](docs/方法说明.md) · [示例](examples/bonding/README.zh-CN.md) · [下载](https://github.com/TDChouQ/CP2K_BondDOS/releases)

CP2K BondDOS 用 CP2K 算完的结果分析成键：任意两个原子之间的 COHP、COOP、COBI，以及态密度、电荷和能带。它直接读 CP2K（2026.2 及以后）输出的矩阵，支持 k 点计算，也支持用 OT 的 Γ 点计算。Windows 上有图形界面，所有系统都能用命令行，中英文都有。

![反铁磁 NiO 的能带，按 Ni–O 键的 COHP 上色](docs/images/gui_bands.png)

| 功能 | 给出什么 |
|---|---|
| COHP、COOP、COBI | 某一根键、某个键长范围内的全部键，或某对轨道的曲线和积分 |
| 最小基组 | 像 LOBSTER 那样，每个价轨道只用一个函数；8 种材料的 ICOBI 与 LOBSTER 差别不超过 0.09（[对照表](docs/方法说明.md)） |
| 配位环境 | 每个原子的多面体、键强、畸变和有效配位数；p 带、d 带中心 |
| 多算例比较 | 几个算例的同类键并排比较，计算设置不同时提醒 |
| 投影能带 | 由成键计算的 k 网格直接得到能带，按轨道成分或某种键的 COHP 上色 |
| 态密度与电荷 | 任意原子或原子组的 PDOS（不用拆分 KIND）、能带中心、Mulliken 和 Löwdin 电荷、磁矩 |
| 导出 | CSV、LOBSTER 格式（pymatgen、LobsterPy 可读）、Origin 文本、图片、结果小结和方法段落 |
| 脚本和 AI 调用 | 所有命令都能输出 JSON（[说明](docs/AI调用说明.md)） |

## 安装

| 系统 | 怎么装 |
|---|---|
| Windows 图形界面 | 从[发布页](https://github.com/TDChouQ/CP2K_BondDOS/releases)下载 `CP2K_BondDOS.exe`，双击运行 |
| Windows 命令行 | 下载 `cp2k-bonddos.exe` |
| Linux 命令行 | 下载 `cp2k-bonddos-linux-x86_64`，再 `chmod +x` |
| 有 Python 3.10+ 的任何系统 | `pip install "cp2k-bonddos[bands] @ git+https://github.com/TDChouQ/CP2K_BondDOS"` |

把 `[bands]` 换成 `[gui]` 会同时安装图形界面，不带参数运行 `cp2k-bonddos` 即可打开。
命令行默认输出中文，加 `--lang en` 或设置 `BONDDOS_LANG=en` 换成英文；界面左下角有语言按钮。

## 怎么用

1. 在 CP2K 单点能输入里加三处：`&KPOINTS`；对角化和足够的空轨道（`ADDED_MOS`）；`&MO_KP` 和 `&KS_CSR_WRITE` 两个输出。`cp2k-bonddos template` 会打印这几段，逐项说明见 [CP2K 输入设置](docs/CP2K输入设置.md)。
2. 运行 CP2K。本软件不运行 CP2K。
3. 把算例文件夹拖进窗口，或者用命令行：

```bash
cp2k-bonddos inspect run/                                  # 有哪些数据，检查是否通过
cp2k-bonddos cohp run/ --auto 1.8 2.2 --basis minimal --plot
cp2k-bonddos env run/ --basis minimal                      # 配位多面体
cp2k-bonddos bands run/ --plot                             # 能带
cp2k-bonddos compare pristine/ doped/ --basis minimal      # 多算例比较
cp2k-bonddos pdos run/ --group "Ni: Ni" --group "O: 3,4" --plot pdos.png
```

没有 CP2K 也可以先下载[示例数据](examples/bonding/README.zh-CN.md)试用。不写 `&KPOINTS` 的 Γ 点计算（含 OT）见使用教程第 12 节。

## 比较数值之前先看

* 界面、CSV 和 JSON 里的 −ICOHP 是 A→B 和 B→A 两个方向之和，是 LOBSTER 的 2 倍；`*.lobster` 文件已换成 LOBSTER 的定义。ICOBI 不用换算。
* 界面默认用最小基组。命令行默认的表象仍是 `ao`，直接用 CP2K 的基组，ICOHP 适合在同一套设置下比较趋势，不适合和 LOBSTER 比；TZVP 及更大的基组请用 `--basis minimal`。
* 用 `--basis minimal` 时，ICOBI 可以和 LOBSTER 的数值比较。ICOHP 是 LOBSTER 的 1.06～1.68 倍，只比强弱顺序。
* k 网格要做收敛测试。网格对某根键或能带太疏时，软件会提醒。

## 测试

`python -m pytest tests -q` 运行 177 项测试，包括 CP2K 2026.2 的硅和 MnO 真实输出（k 点结果与 Γ 点超胞一致到 10⁻⁷ eV），以及有准确答案的合成模型。占据能带与 CP2K 自己输出的能带相比，硅最大差 0.013 eV，NiO 最大差 0.031 eV（4×4×4 网格）。

## 自己打包

`build_windows.bat` 生成图形界面程序，`build_linux.sh` 生成单文件命令行程序，都需要 Python 3.10 或更高版本。国内 pip 慢时，可先运行 `pip config set global.index-url https://pypi.tuna.tsinghua.edu.cn/simple`。

## 许可证

[MIT](LICENSE)：可以自由使用、修改和分发，保留版权声明即可。`bonddos/data/minimal_basis.json.gz` 里的系数由 [CP2K](https://github.com/cp2k/cp2k) 自带的 MOLOPT 基组文件计算得到。

更新记录见 [CHANGELOG](CHANGELOG.md)，问题请提到 [issues](https://github.com/TDChouQ/CP2K_BondDOS/issues)。
