# Astra · Wormhole theory and reproducible calculations

[中文导读](README.zh-CN.md) &nbsp;·&nbsp; [English manuscript](astra-08/Astra-08-EN.pdf) &nbsp;·&nbsp; [中文论文](astra-08/Astra-08-ZH.pdf) &nbsp;·&nbsp; [Astra 08 archive](astra-08/Astra-08-JHEP.zip)

**Astra 08  /  Causal vacuum feedback and transit-time resonances in a two-boundary wormhole model**

Can a brief injection of energy affect the travel time of light sent much later? We fix the emission time on an external clock and compute the change in arrival time. In a reduced Jackiw–Teitelboim throat, transparent channels carry feedback with finite delays. The background relies on negative Casimir energy. This AI-assisted manuscript has not been submitted or peer reviewed. It provides no observational evidence for wormholes or demonstration of safe passage.

**What changes when a receiver collects the energy?** Within the stated equilibrium and positivity assumptions there are no exponentially growing poles in the linear response considered. Yet a precisely tuned pair of delays can support a growing oscillation in the derivative of the transit time. Removing all probe energy on first reception cancels that growth. In the separate ideal continuous dipole model the response is bounded under the assumptions of theorem 3.

![Peak magnitude of the odd transit-time derivative over 320 periods for two reception laws](guide/response.svg)

The plot shows the largest absolute odd response within each period for the same tuned channel distribution. It compares permanent retention with full removal at first reception. The vertical axis measures dimensionless sensitivity, not seconds. The curves use [the recorded data](astra-08/results/reception_peaks.csv) from section 4. [Regenerate this plot](guide/plot_response.py) with the Python standard library.

### Read, check and reproduce

- [Source and instructions](astra-08/) · [assumptions and limitations](astra-08/REVIEW.md) · [reproduction log](astra-08/REPRODUCED.md) · [tables](astra-08/results/) · [code](astra-08/code/)
- [English TeX](astra-08/source/Astra-08-EN-TeX.zip) · [中文 TeX](astra-08/source/Astra-08-ZH-TeX.zip) · [equation index](astra-08/verification/labels.csv) · [references](astra-08/references.bib)
- With Python 3.12, run `python -B astra-08/check.py` from the repository root for integrity and saved-result checks. These checks do not rerun the integrations. For a new calculation, use a dedicated environment, install [the pinned dependencies](astra-08/requirements.txt) and follow [the reproduction instructions](astra-08/README.md). The earlier PDFs inside the supplementary baseline ZIP are historical working notes.
- In the separate finite-pulse study, 12 of 47 trajectories had no recorded tail arrival by the end of the run. The data alone cannot establish that these tails never arrive. A four-dimensional stability analysis, quantum energy bounds and human tidal safety remain open.

### Earlier work

The original [Astra 03 snapshot](https://github.com/well12321/astra-static-collar/tree/d52242a5e51c62d315bf52af9504e094243cea1d) is preserved. Its PDFs and reproduction scripts remain at the repository root. The two studies use different physical models.

---

## Astra · Finite-depth continuation of static scalar–tensor solutions with toroidal vacuum data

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

