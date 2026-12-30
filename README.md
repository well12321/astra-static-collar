# Astra · Finite-depth continuation of static scalar–tensor solutions with toroidal vacuum data

[中文说明](README.zh-CN.md) · [English paper](Astra_EN.pdf) · [中文论文](Astra_ZH.pdf) · [Reproduction record](reproduction.json)

**Theoretical preprint 03, version 1.0.** AI assisted the derivations, implementation, computation and writing. These results await independent review. No experiment or construction is reported.

## How far can the regular region extend?

Consider a static solution matched to an exactly flat exterior at a torus. Follow the inward normals using physical proper length. How far can *all* of them go while the geometry remains regular and the normal coordinates remain valid?

In this particular model the first loss of regularity occurs at the **outer equator**. A curvature invariant of the physical metric diverges there while the lapse remains positive. The proposed bounds below are conditional on the analytical argument and the accompanying interval calculations. Depth is divided by the initial radius of the tube.

| Selected branch | Enclosure of the supremal common depth | Matter field |
|---|---|---|
| ℓ = 1 | (0.90559314, 0.90559320) | Reaches Y = 1 near depth 0.901040 |
| ℓ = 0.90 | (0.90068611, 0.90068617) | ℓY stays below 0.947 throughout the common regular region |

The second case separates two effects. Staying below the conditional upper bound on the matter field does not avert the curvature singularity. A mean-curvature comparison excludes closed minimal surfaces contained entirely in either regular region. The canonical matter sector obeys the dominant energy condition there. This says nothing by itself about positivity or stability of all coupled degrees of freedom.

The boundary shape, action, non-smooth potential at vacuum and one-sided nonzero analytic branches are inputs. No second asymptotic end or traversable wormhole has been constructed. The results leave other branches, other theories, general dynamical stability and physical implementation open.

## Read the preprint

| Edition | Typeset paper | Self-contained HTML with MathML |
|---|---|---|
| English, condensed exposition | [52 pages](Astra_EN.pdf) | [Download source](Astra_EN.html) |
| 中文，详细推导 | [75 页](Astra_ZH.pdf) | [下载网页源文件](Astra_ZH.html) |

Download the HTML files and open them locally in a browser that supports MathML. Both editions share 202 equation labels and 21 references. Use the labels to compare the two editions. Section A defines the distance, B–C fix the model and boundary data, D–H give the estimates and geometry, I–J discuss uniqueness, characteristics and conditional weak continuation, and K reports the tests.

## Reproduce

Use a fresh Python 3.12 virtual environment in the repository root. Keep assertions on. Do not use `-O` or set `PYTHONOPTIMIZE`. The dependency versions in [requirements.txt](requirements.txt) are those of the reference run.

```bash
python -m pip install -r requirements.txt
python -B restore.py
python -B replay.py integrity
python -B replay.py quick --out quick_run
python -B replay.py all --jobs 4 --out full_run
```

- [restore.py](restore.py) reads four predictor archives and one results archive, verifies their entries and writes `predictors/` and `results/`. It accepts existing identical files and stops on mismatches. Keep all five archives in the root.
- [replay.py](replay.py) verifies 1,193 hashes. `integrity` only checks files. `quick` runs short floating-point cross-checks. Use `all` for the complete interval calculation, geometric tests and diagnostic sweep. Use a fresh directory for each run.
- With four workers the recorded run took 2,292.72 s on Windows, Python 3.12.14. All **642 of 642** compared interval records matched byte for byte. See [the machine-readable report](reproduction.json). The count excludes timings, logs and floating checks. Other platforms may differ. Check `report.json`, including `compared` and `different`, even if the run exits successfully.
- The verification stage starts from the finite polynomial predictors and recomputes the error estimates. It uses the saved interval outputs for comparison after computation. Repetition with the same implementation cannot detect every analytical or software error.

## Review the calculation

| Question | Start here | Output beneath the run directory |
|---|---|---|
| Action reduction and principal part | [equations.py](equations.py), [direct_action.py](direct_action.py), [symbol.py](symbol.py) | `checks/` |
| Outer estimates and coordinate change | [validate.py](validate.py), [fold_verify.py](fold_verify.py), [fold_tip.py](fold_tip.py) | `fold/limit.json`, `foldother/limit.json` |
| Angular coverage and normal coordinates | [sectors.py](sectors.py), [panorama.py](panorama.py) | `ring/whole.json`, `ringother/whole.json` |
| Minimal surfaces and matter | [foliation.py](foliation.py), [matter_energy.py](matter_energy.py) | `foliation.json` and `matter_energy.json` in each ring directory |
| Sensitivity to model parameters | [cases.py](cases.py), [survey.py](survey.py) | `checks/survey2.csv` and per-case files |

For a smaller run use `base` or `contrast` for one branch. `checks` adds a direct action comparison to `quick`. `survey` is exploratory. The angular truncations in the survey carry no interval guarantee. Run `python -B replay.py --help` for the command line.

Independent checks of (B33), (G4), (I35) and the boundary argument in J would be especially useful. Please identify the edition, equation, run mode and software versions in any reproducible error report.

## Citation

Astra research project. *Finite-depth continuation of static scalar–tensor solutions with toroidal vacuum data*. Theoretical preprint 03, version 1.0. [Repository](https://github.com/well12321/astra-static-collar). Cite the commit used when reproducing the numerical work.

