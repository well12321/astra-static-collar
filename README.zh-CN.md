# Astra · 环面真空边界下静态标量—张量解的有限深度延拓

[English](README.md) · [中文论文](Astra_ZH.pdf) · [English paper](Astra_EN.pdf) · [复算记录](reproduction.json)

**研究预印本 03，版本 1.0。** 人工智能参与了推导、代码、计算和写作。论文未经同行评审，各项论证仍需独立核查。本文没有报告实验或工程建造。

## 非球形物质薄层能向内延伸多远？

从一个与严格平坦外区相接的环面出发，在每一点沿空间内法线前进。我们要求整圈都保持光滑，法线坐标既不重叠也不退化。把走过的固有距离除以初始管半径，就得到可以在两个模型之间比较的无量纲厚度。

在本文选取的两条静态分支上，最早出问题的位置都在**环面外弯**，也就是离旋转轴最远的那一圈。此处的物理曲率不变量趋于无穷，钟速比仍为正。下表的区间以论文推导和配套计算机辅助估计成立为前提。

| 分支 | 整圈共同正则厚度的上确界所在区间 | 普通物质场 |
|---|---|---|
| ℓ = 1 | (0.90559314, 0.90559320) | 在约 0.901040 处先达到 Y = 1 |
| ℓ = 0.90 | (0.90068611, 0.90068617) | 在共同正则层中始终有 ℓY < 0.947 |

第二组分开了两种限制。即使物质场值处在完整静态解所要求的条件性上限以下，几何仍然可能出现奇性。两组的普通物质满足主能量条件。由平均曲率比较，完全位于各自正则层内的闭合极小曲面均被排除。

本文固定了环面边界、作用量、真空处非光滑的势和内侧非零解析分支。计算没有得到第二个渐近平坦端，也没有构造出可穿越虫洞。这些数值无关建造进度。其他边界形状、其他理论、所有耦合自由度的稳定性与现实可行性仍待检验。

## 阅读论文

| 版本 | 排版稿 | 可离线阅读的 MathML 网页 |
|---|---|---|
| 中文详稿 | [75 页 PDF](Astra_ZH.pdf) | [中文 HTML](Astra_ZH.html) |
| 英文精编稿 | [52 页 PDF](Astra_EN.pdf) | [English HTML](Astra_EN.html) |

两种文字的 202 个编号公式和 21 条参考文献相互对应，页码独立。HTML 请下载后用支持 MathML 的浏览器打开。A 节给出定义和结论，B、C 节说明模型与边界，D 至 H 节推导误差、长度与几何判据，I、J 节讨论唯一性、传播及降低正则性后的接续，K 节汇总核查与局限。

## 从仓库复算

在仓库根目录使用新的 Python 3.12 虚拟环境，保留断言。请勿使用 `-O` 或设置 `PYTHONOPTIMIZE`。依赖版本与实际运行记录对应。

```bash
python -m pip install -r requirements.txt
python -B restore.py
python -B replay.py integrity
python -B replay.py quick --out quick_run
python -B replay.py all --jobs 4 --out full_run
```

1. [restore.py](restore.py) 逐项校验四个多项式包和一个结果包，生成 `predictors/` 与 `results/`。同名同内容的文件可以保留，遇到不同内容会停止。请保留全部五个压缩包。
2. [replay.py](replay.py) 的 `integrity` 模式只核对 1,193 项文件指纹。`quick` 执行交叉核对。`all` 重新执行区间估计、几何测试和参数扫描。每次运行请用新的输出目录。
3. Windows、Python 3.12.14、四个工作进程下的一次完整复算耗时 2,292.72 秒。比对的 **642 份区间记录逐字节一致**，计数不包含运行时间、日志和浮点交叉检查。请核对 [本次报告](reproduction.json) 与新输出 `report.json` 中的 `compared` 和 `different`，程序退出码不单独保证逐字节相同。
4. 区间验证从有限多项式重新算起，归档结果用于事后比对。同一实现的重复运行无法排除推导或代码中的共同错误。

## 建议复核的环节

| 环节 | 代码入口 | 输出目录内的主要结果 |
|---|---|---|
| 作用量约化与主符号 | [equations.py](equations.py)、[direct_action.py](direct_action.py)、[symbol.py](symbol.py) | `checks/` |
| 外层估计和换坐标 | [validate.py](validate.py)、[fold_verify.py](fold_verify.py)、[fold_tip.py](fold_tip.py) | `fold/limit.json`、`foldother/limit.json` |
| 整圈覆盖及法线 | [sectors.py](sectors.py)、[panorama.py](panorama.py) | `ring/whole.json`、`ringother/whole.json` |
| 极小曲面及物质 | [foliation.py](foliation.py)、[matter_energy.py](matter_energy.py) | 相应目录的 `foliation.json`、`matter_energy.json` |
| 参数变化 | [cases.py](cases.py)、[survey.py](survey.py) | `checks/survey2.csv` 及各组文件 |

只验证一个分支可以使用 `base` 或 `contrast`。`checks` 在 `quick` 基础上增加原作用量差分。`survey` 是浮点试算，扫描的角向截断没有区间保证。其他选项见 `python -B replay.py --help`。

欢迎独立复核式（B33）、式（G4）、式（I35）以及 J 节的边界项。报告可复现的问题时，请注明语种、公式号、运行模式和依赖版本。

## 引用建议

Astra 研究项目．《环面真空边界下静态标量—张量解的有限深度延拓》．理论研究预印本 03，版本 1.0．[代码与数据](https://github.com/well12321/astra-static-collar)。复算工作请同时注明实际使用的提交号。

