# 更新记录

## v1.6.1（2026-12-28）

修复
- **`.lobster` 文件里的 COHP 和 COOP 偏大一倍**：本软件的 COHP、COOP 是 A→B 和 B→A 两个方向之和，LOBSTER 只算一个方向，之前导出时没有换算。现在 `COHPCAR`、`ICOHPLIST`、`COOPCAR`、`ICOOPLIST` 按 LOBSTER 的定义写出，数值是以前的一半；COBI、电荷和 DOS 文件不变。
  - 界面、CSV 和 JSON 的数值和以前一样，已有结论不受影响。
  - 用 v1.6.0 及以前导出的上述四个文件和 LOBSTER 比过数值的，请重新导出。

改进
- 读取 KS 和重叠矩阵文件的内存大幅降低：2000 个轨道的 Γ 点矩阵，读取时的内存峰值从 1.6 GB 降到 75 MB，结果不变。
- `.mokp` 文件的格式版本比支持的（2.1）新时会提示没有测试过；文件里有自旋轨道耦合数据时，会提示结果只用了不含自旋轨道耦合的轨道。
- 「方法说明」新增和 LOBSTER 的定义差别，以及五种键的数值对照；结果表的表头、`describe` 和 `*_report.json` 也写明了定义。

## v1.6.0（2026-12-25）

> 1.5.0 没有单独发布，它的检查更新功能并入本版。

界面重新设计
- 统一的浅色外观：左侧栏分「分析 / 帮助」两组并带图标，每页有标题和一句说明，内容放在白色卡片里；去掉了老式立体边框、标签灰底和被截断的数字、下拉框文字。
- 图的「字号、线宽、纵轴范围、标题」移到图右上角的「图形样式」，「尺寸、DPI、保存」移到旁边的「导出图片」；「填充、能量竖排、图例、网格、E_F 线」仍在图下方。
- COHP 页的「开始计算」和「导出」固定在左侧底部，不用再向下滚动才能找到。
- 结构页的「成键阈值」和「金属–金属键」移到右侧「结构数据」。
- 软件内的说明文档重新排版，标题、代码块和表格更易读。
- 窗口最小宽度从约 1330 降到约 1270 像素，1280 宽的屏幕可以完整显示。

新增
- **图形界面检查更新**：
  - 主窗口打开几秒后在后台检查是否有新版本，每天最多自动检查一次；如果窗口在后台，托盘会弹一次提醒；
  - 有新版本时在主窗口顶部显示提示条（不会自动下载或替换 exe）：可点「下载新版本」在浏览器打开下载页/文件、「更新内容」查看说明、「跳过此版本」或本次关闭；
  - 左侧版本号下方新增「检查更新」按钮（下拉菜单含「立即检查」和「启动时自动检查」开关），托盘右键菜单也加了「检查更新」。
- 隐私与关闭方式：程序只访问 GitHub 的发布信息（`api.github.com/repos/TDChouQ/CP2K_BondDOS/releases/latest`，失败时回退到 `github.com/TDChouQ/CP2K_BondDOS/releases/latest`），不发送任何用户信息或机器信息；可在「检查更新」下拉菜单里取消勾选「启动时自动检查」，或设置环境变量 `BONDDOS_NO_UPDATE_CHECK=1` 关闭。

修复
- 在其他页读取数据后切到结构页，结构图只占画布中间一小块；现在会按实际窗口大小重新适配，自己缩放或平移过的视角不受影响。

## v1.4.0（2026-12-23）

新增
- **可供 AI 和脚本直接调用的命令行**（说明见 `docs/AI调用说明.md`）。程序仍然只处理 CP2K 算完的输出，不运行 CP2K：
  - 所有子命令支持 `--json`：标准输出只有一个 JSON 文档，出错时给出固定的错误码和处理建议；
  - `inspect`：识别文件夹里是 k 点、Γ 点还是只有 DOS 数据，给出体系信息、检查结果、能算哪些分析、缺什么；
  - `bonds`：只读结构，列出近邻键和键长分组；
  - `charges`：Mulliken / Löwdin 电荷和磁矩；
  - `describe`：以 JSON 列出全部命令、参数、错误码和符号约定。
- `cohp` 可以直接给文件夹或 `.mokp`，用 `--bond`、`--auto` 等参数指定键，不必写 `cohp.in`；原来的配置文件用法不变。Γ 点体系自动搜索的键按 PAIR 计算，与图形界面一致。
- `pdos` 自动识别 Γ 点文件夹；`dos`、`merge_pdos`、`band_center` 可以给文件夹或通配符（Windows 命令行不会自己展开）。
- 输出路径与读入的文件相同时拒绝执行。
- 分析接口集中在 `bonddos/api.py`，也可以在 Python 里直接导入使用。

修复
- 中文 Windows 上把 `cohp` 的输出重定向或交给其他程序读取时，因 GBK 编码不含 `−` 等字符而报错退出。

## v1.3.2（2026-12-04）

新增
- 启动加载画面，分两层：
  - 双击 exe 立刻显示静态启动图，盖住单文件程序的解压时间（PyInstaller Splash，`assets/splash.png`）；
  - Python 启动后换成带动画的加载窗口（`bonddos/gui/splash.py`）。numpy、matplotlib 和各分析页在后台线程导入，窗口上显示当前进度，主窗口建好后自动关闭。
- 右下角托盘图标：
  - 单击显示或最小化主窗口；
  - 右键菜单有「显示主窗口 / 运行日志 / 退出」；
  - 读取或计算等后台任务超过 3 秒，结束时如果窗口不在前台，弹出完成或出错提醒。
- 图标文件补上 20 和 40 像素两档，Windows 在 125% / 150% 缩放下的托盘和任务栏图标更清晰。图标图案不变。

文档
- 使用教程第 7 节：补上启动与托盘说明。导航页数改为八页，原来漏了「Γ 点模式」页。

## v1.3.1（2026-11-29）

文档
- `docs/使用教程.md` 第 12 节「Γ 点模式」扩写成完整教程：两条路怎么选、CP2K 输入要加的三段、算完有哪些文件、图形界面逐步操作（配两张截图）、命令行与 `cohp.in` 写法、三组实测算例的验证结果、注意事项与常见问题。

修复
- 没装 PySide6 的环境（只装命令行依赖）跑测试时，Γ 点模式的界面测试报错而不是跳过。软件功能不受影响。

## v1.3.0（2026-11-29）

新增
- **独立 Γ 点模式（不写 `&KPOINTS`，支持 OT 与对角化）**：
  - 新增纯 NumPy 模块 `bonddos/gamma.py`（无 Qt / 无 SciPy）：自动识别算例文件夹内的 `*-S_SPIN_1*.csr`、`*-KS_SPIN_*.csr`、`*.MOLog`（多文件时自动取最终文件）、结构文件（`.inp`/`.restart`/`.xyz`）及可选 `.out`，自行求解 $HC = SC\varepsilon$ 并按 `.out`/`.inp`（或手动覆盖）电子数与 Fermi–Dirac 温度计算占据数，构造与 `SCHEME GAMMA` 等价的内部数据结构，全面复用 COHP（PAIR 模式）、PDOS、电荷/磁矩、LOBSTER 导出与结构页。
  - 新增独立导航页 **「Γ 点模式（无 k 点）」**（`bonddos/gui/gamma_page.py`），支持文件缺失标红提示、电子数/空轨道截断设置、计算一致性校验（含与 `.out`/`.MOLog` 本征值及费米能对比）以及与 COHP/PDOS/结构页的一键联动；共用 `LoaderBar` 与原有 k 点 `.mokp` 流程保持完全不变。
  - 新增命令行支持：`gamma-check <文件夹>`、`pdos <文件夹> --gamma`、`template --gamma`，以及 `cohp.in` 的 `GAMMA_DIR = ...`；新增 `examples/cp2k_input/gamma_ot.inp` 与 `bonddos_print_gamma.inc`。

## v1.2.1（2026-11-29）

修复
- 图形界面画原子 / 轨道分辨 PDOS 时，超过 8 条曲线后其余曲线都变成灰色（例如两个原子组按 s/p/d/f 分解）。配色扩到 14 种，超过 14 条才用灰色。
- 「结构 / 选原子」页的「成键阈值」输入框太窄，数字显示不全。

## v1.2.0（2026-11-29）

新增
- **通用数据读取入口（`bonddos/gui/loader.py`）**：在「k 点成键 COHP」「电荷与原子 PDOS」「结构 / 选原子」三页顶部提供同步的 `LoaderBar`，支持在任一页只读取 `.mokp`（KS 文件夹留空即可完成 PDOS、电荷、结构点选以及无需 H(k) 的 COOP/COBI）。
- **结构可视化与鼠标点选原子（「结构 / 选原子」页）**：基于 QPainter 的软件 3D 球棍模型（原子球默认半径 0.34 × 共价半径，可用滑块调；无新依赖、无需 OpenGL），支持 `.mokp`、`.xyz`（含扩展 XYZ）与 CP2K `.inp` / `.restart`（含 `SCALED` 与 `&TOPOLOGY COORD_FILE_NAME`）；自动检验外来结构与已加载 `.mokp` 原子顺序是否一致。
- **成键与可读性改进**：默认不连金属–金属键（提供「金属–金属键」开关与 0.90–1.40 成键阈值），仅保留至少一端在原胞内的键；支持深度变暗提示（depth cueing）、白色描边标签与镜像原子撇号标记（如 `Mn1'`）、按原子数自动切换标签密度、同时输出 `1-4,9` 与 CP2K `LIST 1..4 9` 写法。
- **点选联动 COHP / PDOS**：鼠标点选原子显示编号、距离、键角与二面角，可一键「→ 加为 COHP 键」（自动生成 `a b` 或 `a b R1 R2 R3`，去重）和「→ 加为 PDOS 原子组」；在 COHP 结果表选中一根键时同步在结构图中高亮（页面不可见时零开销）。
- 新增纯数学模块 `bonddos/structure.py`（无 Qt 依赖，不影响无界面命令行版）和轻量结构读取函数 `read_mokp_structure()`。

## v1.1.1（2026-11-28）

修复（制作宣传图时发现）
- 分解到 px、dxy… 这一级画图时，图例过长把坐标区挤成一条线。
- `dos --plot`：图例压在曲线上；超过 8 条曲线后颜色都变成灰色。现在 α/β 同一条曲线共用颜色和一个图例条目。
- 图形界面里自旋极化体系的 PDOS 图例每条曲线重复两遍；图例超过 6 项时改放到坐标区右侧。

新增
- `pdos --plot-channels total,d`：图中只画指定通道（前缀匹配，`d` 包括 dxy…dx2-y2），CSV 和统计不受影响。
- 自动构建的 Linux 程序改名为 `cp2k-bonddos-linux-x86_64`，在 Ubuntu 22.04 上构建（兼容 glibc 2.35 及以上）。

## v1.1.0（2026-11-28）

用 WSL 下的 CP2K 2026.2 做了真实算例端到端测试后的修正与改进。

跨平台 / 无界面版

- **Linux、macOS 无界面命令行版**：`pip install git+https://github.com/TDChouQ/CP2K_BondDOS` 得到命令 `cp2k-bonddos`（只依赖 numpy、matplotlib）；`build_linux.sh` 生成单文件可执行程序（约 35 MB）；没有 PySide6 时不带参数运行会打印帮助而不是报错。
- 新命令 `pdos`：由 `.mokp` 算任意原子/原子组的 PDOS、能带中心（d 带中心等）和电荷，原来只有图形界面能做。
- `cohp --plot` 直接输出 −COHP/COOP/COBI 曲线图；`dos --scale`；`--version`。
- GitHub Actions（`.github/workflows/build.yml`）：每次推送在 Linux/Windows/macOS 上跑测试，并自动构建 Linux 命令行程序和 Windows exe；推送 `v*` 标签时把两个文件附到对应的 Release。
- 新增 `docs/使用教程.md`（从 CP2K 输入到结果解读的完整流程，数字均来自附带的 MnO 例子）。

修复

- 读取 `.mokp` 时，Fortran 输出的三位指数（如 Fermi 展宽占据数 `2.91755220991368-102`，没有字母 E）导致读取失败：用了 `&SMEAR` 且导出了高能空轨道的计算无法载入。
- `numpy < 2.0` 下 `np.trapezoid` 不存在，`dos` / `band_center` 命令和曲线统计直接报错（requirements 声明支持 numpy ≥ 1.24）。
- 费米能估计：费米能落在带隙里时线性插值可偏差 1 eV 以上，改为 Fermi–Dirac 拟合（与 CP2K 输出一致到 10⁻⁵ eV）；UKS 两个自旋分别估计，固定磁矩计算（两个费米能）给出提示。
- `DOSCAR.lobster`、`GROSSPOP.lobster` 原来不能被 pymatgen 读取，已修正格式；全部 9 种 LOBSTER 文件现在用 pymatgen 2026.10 和 LobsterPy 0.6.1 实测可读（自旋极化与非极化），LobsterPy 的自动成键分析可直接使用。
- `ENERGY_ZERO ABSOLUTE` 时 CP2K 在总 DOS 文件头里把费米能写成 0，原来会被当真；现在改从同一次计算的 PDOS 文件取。
- NMO = NAO 时不再因“最高导出轨道仍有占据”误报。
- `.gitignore` 的 `!tests/fixtures/*` 不覆盖子目录，补充 `!tests/fixtures/**`。

新增

- **AO-COHP 默认改为共价键能规范**：`COHP_GAUGE = ECOV | EREF | RAW`（界面：“AO-COHP 规范”）。原始 AO-COHP 依赖周期体系的势能零点，异核键连符号都可能出错（FM-MnO 的 Mn–O：RAW +1.02 eV，ECOV −1.34 eV）。**同一数据的 ICOHP 数值因此与 v1.0.0 不同**；要复现 v1.0.0 设 `COHP_GAUGE = RAW`。详见方法说明 2.6。
- **CP2K 输入说明**：新增 `docs/CP2K输入设置.md`（界面新增“CP2K 输入设置”页）、命令 `template`、`examples/cp2k_input/`（`bonddos_print.inc` 和两个可直接运行的完整输入）。每个关键字是否必须、不写的后果都用 CP2K 2026.2 实测。
- 输入不全时的处理：找不到 `.mokp`、KS 文件没有 k 点编号（缺 `&KPOINTS`）、实空间 KS 矩阵时给出对应的修改提示；`AO_EXPORT_TYPE GTO_BASIS` 且 NMO = NAO 时由 S = (CC†)⁻¹ 重建 S(k)；上三角 KS 矩阵自动识别。
- 固定磁矩计算的 `.dos/.pdos`：CP2K 的展宽曲线统一以较高的费米能为零点，两个自旋现在统一使用它（原来原始文件与曲线文件的 β 通道零点相差两费米能之差）。
- 界面里 Löwdin 表象不再标注“类 LOBSTER”（MOLOPT 基组下 ICOHP 数值偏大，只宜定性）。
- 时间反演约化的 k 网格（CP2K 默认 `FULL_GRID F`、`SYMMETRY F`）自动展开为完整网格，IMAGE 模式可直接使用。
- 偶数 MP 网格（不含 Γ）给出对称性破缺提示；命令行输出 k 网格相关警告。
- 命令行输出重定向到文件时不再刷进度条。
- 测试：新增 `tests/test_v101.py` 和两个真实 CP2K 2026.2 回归样例（石墨烯、铁磁 MnO），参考值来自等价 Γ 点超胞。
- PDOS 实测：由 `.mokp` 算的原子 PDOS 与 CP2K 自带的 k 点 PDOS 曲线逐点一致（10⁻⁹，闭壳层差一个自旋简并因子 2）；`&DOS` 的各种设置（`COMPONENTS`、`&LDOS`、三种展宽、四种能量零点、两种单位、`MP_GRID`、`APPEND`、OT、UKS、Γ 点原始文件）都用真实输出测过，结论见 `docs/CP2K输入设置.md`。
- 一个文件夹里有多组 KS 文件（结构优化每步一组）时，按 HC = SCε 自动选出与 `.mokp` 匹配的一组。
- 另用真实算例确认：DFT+U、实波函数 Γ 点（`WAVEFUNCTIONS REAL`）、`UPPER_TRIANGULAR T`、MO_KP 默认 `NDIGITS 9`、`GAMMA_CENTERED T` 偶数网格都能正确读入；

## v1.0.0（2026-11-22）

第一版。

- 态密度：读取 CP2K 2026.2 `&DOS` 输出的 `.dos/.pdos`（Γ 点逐轨道、`_curve` 曲线、k 点 PDOS、自旋极化），合并、重新展宽、IDOS，能带中心/宽度/偏度/峰度/填充率/上边缘。
- k 点成键：基于 `&MO_KP` + `&KS_CSR_WRITE` 的 COHP/COOP/COBI，AO 与 Löwdin 两种表象，周期镜像（IMAGE）与原子对合计（PAIR），轨道分解，自动键搜索。
- 电荷与布居：Mulliken/Löwdin 电荷、磁矩、轨道布居，原子/轨道分辨的 k 点 PDOS。
- 导出：CSV、JSON 报告，LOBSTER 格式文件（COHPCAR、ICOHPLIST、COOPCAR、ICOOPLIST、COBICAR、ICOBILIST、CHARGE、GROSSPOP、DOSCAR）与 POSCAR。
- 数据检查：S 正定性、归一化、广义本征方程、电子数、k 网格混叠指标、周期镜像相位约定检查。
- Windows 图形界面（PySide6）与跨平台命令行；一键打包脚本。
