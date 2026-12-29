# 成键分析示例

[English](README.md)

8 种小晶胞的晶体，每个都有 CP2K 输入文件、本软件要用的 CP2K 输出，以及参考结果。

| 例子 | 看什么 | 键 | 键长 (Å) | −ICOHP，最小基组 (eV) | −ICOHP，LOBSTER (eV) | ICOBI，最小基组 | ICOBI，LOBSTER |
|---|---|---|---|---|---|---|---|
| `silicon` | 共价键；由 k 网格画能带 | Si–Si | 2.351 | 12.26 | 9.15 | 0.933 | 0.944 |
| `diamond` | 强共价键 | C–C | 1.547 | 22.49 | 19.17 | 0.955 | 0.956 |
| `GaN` | 极性共价键，Ga 3d 算作价电子 | Ga–N | 1.968 | 12.57 | 10.09 | 0.734 | 0.654 |
| `MgO` | 离子键：ICOBI 很小 | Mg–O | 2.120 | 2.19 | 1.83 | 0.118 | 0.105 |
| `aluminium` | 带展宽的简单金属 | Al–Al | 2.857 | 3.32 | 2.84 | 0.223 | 0.226 |
| `iron` | 铁磁金属，第一、第二近邻 | Fe–Fe | 2.451 | 2.46 | 1.46 | 0.280 | 0.196 |
|  |  | Fe–Fe | 2.830 | 0.68 | 0.51 | 0.085 | 0.057 |
| `NiO` | 反铁磁 +U，两个自旋通道 | Ni–O | 2.085 | 3.06 | 2.57 | 0.213 | 0.158 |
| `LiCoO2` | 电池正极，配位多面体，+U | Co–O | 1.921 | 5.33 | 4.43 | 0.413 | 0.385 |
|  |  | Li–O | 2.093 | 1.76 | 1.65 | 0.075 | 0.078 |

−ICOHP 是 A→B 和 B→A 两个方向之和，和界面、CSV、JSON 一致；LOBSTER 的数值（LOBSTER 5.1.1 + VASP）已乘 2，换成同一定义。全部数字在 `reference.json` 里，也包括直接用 CP2K 原基组（`ao`）的结果。

## 不跑 CP2K，直接重复结果

从[发布页](https://github.com/TDChouQ/CP2K_BondDOS/releases)下载 `bonding-examples.zip`（silicon、diamond、GaN、MgO、aluminium、LiCoO2）和 `bonding-examples-magnetic.zip`（iron、NiO），解压到同一个文件夹，例如 `data`，然后运行

```bash
python examples/bonding/check.py data             # 全部例子；只查一个就写 data/silicon
```

它会把每个数和参考值并排列出。全部一致时退出码为 0（−ICOHP 允许差 0.005 eV，ICOBI 允许差 0.001）。

这些文件夹也可以拖进软件窗口，或者用命令行分析：

```bash
cp2k-bonddos cohp data/silicon --auto 2.0 2.6 --basis minimal --plot
cp2k-bonddos bands data/silicon --plot
cp2k-bonddos env data/LiCoO2 --basis minimal
cp2k-bonddos compare data/MgO data/NiO data/LiCoO2 --auto 1.8 2.2 --basis minimal
```

## 自己跑 CP2K

每个文件夹里有一个 `cp2k.inp`，适用于 CP2K 2026.2（PBE，DZVP-MOLOPT-SR-GTH，单点能）。基组和赝势用 CP2K 自带的数据文件。每个例子放在同名的单独文件夹里跑，算完对上一级文件夹运行 `check.py`。CP2K 版本或基组不同，最后几位会变，差一点是正常的。

```bash
mkdir -p data/silicon && cp examples/bonding/silicon/cp2k.inp data/silicon && cd data/silicon
mpirun -np 4 cp2k.psmp -i cp2k.inp -o cp2k.out
```

这里的 k 网格是为了算得快而选的。要把这类数字写进论文，请先做 k 网格收敛测试。
