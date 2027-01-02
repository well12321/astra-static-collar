# Astra 08 · 双边界虫洞模型中的因果真空反馈与通行时间共振

*Causal vacuum feedback and transit-time resonances in a two-boundary wormhole model*

本目录是双语研究手稿的可复算版本。中文稿和英文稿共用一份公式、图表和参考文献源文件。手稿由人工智能辅助完成，未经同行评议或正式投稿。未提供作者姓名、单位与邮箱，故采用匿名题页。

## 从哪里开始

- 阅读全文请打开 `Astra-08-ZH.pdf` 或 `Astra-08-EN.pdf`。引用时优先使用节号、定理号和公式号。
- 快速查找主张、数学假设和反例，请看 [核验说明](REVIEW.md)。[编号对照表](verification/labels.csv) 同时列出正文页码和从题页算起的 PDF 页序。
- 编辑单一语种，请解压 `source/Astra-08-ZH-TeX.zip` 或 `source/Astra-08-EN-TeX.zip` 到独立目录，以 `main.tex` 为入口。每份均包括完整的对应语言正文、6 幅矢量图、样式、书目和预生成的 `.bbl`。
- 同时修改两种语言，请编辑 `paper.tex` 和 `ms/`，从 `Astra-08-ZH.tex` 或 `Astra-08-EN.tex` 编译。正文采用 `\Bi{英文}{中文}`，共用公式只写一次。
- `supplement/Astra-08-baseline.zip` 是单独保存的早期计算，供附录 H.3 追溯。内层也有同名 PDF，属于较早的工作记录。请以本目录两份 PDF 为本文版本。

## 研究范围

本文把双边界 Jackiw–Teitelboim 喉部和给定的透明共形通道耦合。静态支撑使用负卡西米尔能。定理 1 排除了所考察线性响应的指数增长极点。定理 2、3、5 给出不同通行时间响应的条件。第 6 节计算平滑初态应力的诱导二阶矩。第 7 节的有限信号另取对称单通道极限。不同假设不能随意合并。

文中的时间以平衡尺度 `L` 为单位。表 1 的增长律描述通行时间对无穷小冲击的导数。四维引力与电磁场、光子真空、本征散射、量子能量界和人体潮汐安全均未得到完整验证。

## 从空目录复算

以下命令在本说明所在的目录执行。前两项只用 Python 标准库，无需联网，也不会运行旧档案内的 notebook。

```text
python -B check.py
python -B check.py --data-only
```

前者核对 `SHA256SUMS.txt` 中的文件及数据回归条件。后者只检查已保存的结果。两者都不会重做数值积分。编辑过文件后，原始校验清单会按设计报告差异。

完整计算使用 CPython 3.12。随附结果在 Windows 11 x64、Python 3.12.14 上生成。下例为 PowerShell 命令，虚拟环境和输出目录位于发行包以外。依赖安装可能需要联网。

```powershell
python -m venv ../astra08-env
../astra08-env/Scripts/python.exe -m pip install -r requirements.txt
../astra08-env/Scripts/python.exe -B -u reproduce.py ../astra08-run
```

输出目录必须事先不存在。脚本先复制源码，限制用于复算的数值线程，依次执行 12 个脚本，再运行回归测试，比较 24 个结果文件与 6 张图。源码版本都相同的情况下，操作系统、字体、BLAS、编译器或绘图库仍可能导致字节差异。对照精度请看附录 G、H 和 [核验说明](REVIEW.md)。

如果已在 PATH 中配置 Tectonic，可在一次新运行中要求同时编译双语 PDF。首次编译可能需要下载 TeX 包。使用 `--cached` 仅限已有完整缓存的机器。

```powershell
../astra08-env/Scripts/python.exe -B -u reproduce.py ../astra08-with-pdf --pdf
```

若只需要重排论文，可在副本中使用下列命令。原包使用 Tectonic 0.17.0+20260731 的 XeTeX 引擎。中文优先使用宋体、黑体和楷体，另提供 Fandol 配置。字体来自本地系统或 TeX 发行版，未随包分发。

```text
tectonic -X compile --untrusted -k --keep-logs Astra-08-EN.tex
tectonic -X compile --untrusted -k --keep-logs Astra-08-ZH.tex
```

也可以用 XeLaTeX、BibTeX、XeLaTeX、XeLaTeX 的顺序编译，BibTeX 使用不带扩展名的作业名。用其他字体编译时分页可能变化。若只修改某一语种，原有两版编号的一致性需重新检查。需要从双语母稿重新导出单一语种时，运行下列命令，源和目标目录应分开。

```text
python -B export_tex.py ZH ../astra08-zh-source
python -B export_tex.py EN ../astra08-en-source
```

## 排版与来源

排版依据 [JHEP 作者手册](https://jhep.sissa.it/jhep/help/JHEP/TeXclass/DOCS/JHEP-author-manual.pdf)，同类论文参照 [Freivogel、Fumagalli 与 Tomašević 的第 2 版预印本](https://arxiv.org/pdf/2606.12528v2)。原样式文件 `jheppub.sty` 1.1227 与 `JHEP.bst` 2.18 的版权归 SISSA Medialab，许可见各文件开头的 LPPL 声明。匿名状态说明与中文题页标签在本文源文件中处理。正式投稿前需由对工作负责的作者核对推导，补全真实署名、机构、邮箱和当时要求的声明。

对照研究为 [Mondal 与 Sadhukhan 的第 4 版](https://arxiv.org/abs/2511.22671v4)。作者的[数值程序](https://doi.org/10.5281/zenodo.25738701)和 MIT 许可原样保留于内层档案 `Astra-08/reference/author_release.zip`。外层脚本不执行该档案。第三方材料各自保留原权利和许可。

## English reproduction notes

This is an anonymous, AI-assisted research manuscript. It has not been submitted or peer reviewed. Open `Astra-08-EN.pdf` or unpack `source/Astra-08-EN-TeX.zip` and compile `main.tex` using XeLaTeX and BibTeX. The standalone package includes the six vector figures, bibliographic database, typeset bibliography and unchanged SISSA styles. The bilingual master uses common mathematical displays. The article numbers and both printed and physical page numbers are in `verification/labels.csv`.

Run `python -B check.py` for a standard-library integrity and regression check. To recompute the results, use Python 3.12 with the dependencies in `requirements.txt` and run `python -B -u reproduce.py ../astra08-rebuilt` in this directory. The output path must be new and outside this tree. Optional arguments `--pdf` and `--cached` enable a Tectonic build and a warm-cache-only build respectively. Numerical work does not require network access after installation. The baseline notebook inside `supplement/` is an earlier comparison only and is never executed by the current workflow. For censored arrivals a negative sentinel marks that the event was not located within the integration window. This does not prove nonarrival.

All physical claims are conditional on the stated model and preparation. The work does not establish four-dimensional stability, positivity of renormalized energy or safe macroscopic passage.
