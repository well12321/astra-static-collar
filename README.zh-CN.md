# Astra · 虫洞理论与可复算研究

[English](README.md) &nbsp;·&nbsp; [中文论文](astra-08/Astra-08-ZH.pdf) &nbsp;·&nbsp; [English manuscript](astra-08/Astra-08-EN.pdf) &nbsp;·&nbsp; [下载 Astra 08 完整归档](astra-08/Astra-08-JHEP.zip)

**Astra 08 《双边界虫洞模型中的因果真空反馈与通行时间共振》**

送进一小份能量，会改变后来一束光的通行时间吗？我们固定外部时钟上的发射时刻，计算接收时刻如何变化。在约化的 Jackiw–Teitelboim 喉部模型中，沿透明通道传播的反馈需要时间。平衡背景依赖负卡西米尔能。手稿由人工智能辅助完成，未投稿，未经同行评议。本文没有提供虫洞存在的观测证据，也没有证明可以安全穿越。

**接收端如何处理能量，会改变什么？** 在文中的平衡与正权重假设下，所考察的线性响应没有指数增长极点。但两条路径经过精确调谐后，如果探针能量一直留在系统里，通行时间对微小扰动的敏感度仍可振荡增长。首次接收即全部移出时，该增长项恰好抵消。换成满足定理 3 条件的理想连续磁偶极通道，冲击响应有界。

![在相同的双路径共振条件下，保留能量与首次接收即移出能量的 320 个周期对照](guide/response.svg)

图中两组计算共用同一对精确调谐的路径。横轴是经过的周期数，纵轴是每个周期内通行时间对扰动的导数奇分量的绝对值峰值。橙色实线表示永久留存，青色虚线表示首次接收即全部移出。末个周期的读数约为 55.88 和 0.22，单位均已归一化，不能解释成秒数。[原始数表](astra-08/results/reception_peaks.csv)与[绘图脚本](guide/plot_response.py)可直接复核。

### 阅读与复算

- [论文目录及运行说明](astra-08/) · [定理、假设与误差](astra-08/REVIEW.md) · [复算记录](astra-08/REPRODUCED.md) · [结果表](astra-08/results/) · [计算代码](astra-08/code/)
- [中文 TeX](astra-08/source/Astra-08-ZH-TeX.zip) · [English TeX](astra-08/source/Astra-08-EN-TeX.zip) · [公式定位表](astra-08/verification/labels.csv) · [参考文献](astra-08/references.bib)
- 进入仓库根目录，用 Python 3.12 运行 `python -B astra-08/check.py` 检查文件及已保存的结果。运行 `python -B guide/plot_response.py` 可重画上图。两项只需标准库。若要重新积分，请按[运行说明](astra-08/README.md)另建环境，并安装[指定依赖](astra-08/requirements.txt)。补充归档中早期工作稿的同名 PDF 仅供追溯。
- 另一个有限脉冲算例中，47 条轨迹有 12 条在计算窗口内未记录到尾部抵达。这些数据单独不足以判断脉冲尾部永远无法到达。完整四维稳定性、量子能量限制和人体潮汐安全仍待检验。

### 早期研究

保留 [Astra 03 原始版本](https://github.com/well12321/astra-static-collar/tree/d52242a5e51c62d315bf52af9504e094243cea1d)。其论文与复算程序仍放在仓库根目录。两项工作采用不同物理模型，各自的结论需在各自的假设下使用。

---

## Astra · 环面真空边界下静态标量—张量解的有限深度延拓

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

