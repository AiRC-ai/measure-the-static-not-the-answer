# Measure the Static, Not the Answer

**Ryan Cox · Version 2 · December 2026**

[Read the paper (PDF)](paper/Measure_the_Static_Not_the_Answer_Revised.pdf) · [Edit the manuscript (Word)](paper/Measure_the_Static_Not_the_Answer_Revised.docx) · [See the results](results/uncertainty.txt) · [Check the data](data/README.md)

I see a hand rise behind a pane of frosted glass and predict a knock. I reach for the latch. The person on the other side sees my shadow and lowers their hand. Was my forecast wrong, or did my response prevent the knock?

**Can a signal already leaving a quantum system improve a forecast of a later measurement?** The engineering analogy comes from [TEMPEST](https://csrc.nist.gov/glossary/term/TEMPEST). A device can reveal something about its operation through signals outside its intended output. Here, *static* means the fluctuations at a second detector. The first test is whether they improve a forecast made using everything already known about the preparation.

## What changed in version 2

Sections 12–19 address the phase ambiguity in the earlier manuscript, derive a bound on a forecast made in advance, and test it with simulated trials and a separate reanalysis of published photon counts. The paper distinguishes three questions.

| Question | Comparison | Measurement |
| --- | --- | --- |
| What did the outgoing signal tell me? | Score two forecasts on the same trials, with and without access to the signal by the deadline. | Accuracy and mean squared probability error (Brier score) |
| What did the probe change? | Bypass the probe or run it with the display hidden. | Correlations measured along complementary axes on fresh pairs |
| What did acting on the signal change? | Compare signal-triggered flips with matched random flips and with no action. | Frequency of the target result 01 |

### The same accuracy can mean different things

Prepare the pair in an equal superposition of 01 and 10. Let one excited qubit decay with probability 10% and collect every emitted photon. The target is the first qubit’s final Z result. These are exact predictions under the model in sections 14–15.

| Which qubit radiates? | Best guess without signal | With signal | Accuracy gain | Brier score without signal | With signal |
| --- | ---: | ---: | ---: | ---: | ---: |
| Second (B) | 50% | 55% | 5 percentage points | 0.25000 | 0.23684 |
| First (A) | 55% | 55% | 0 percentage points | 0.24750 | 0.23684 |

When A radiates, zero remains the best guess even when the detector is silent. A click makes that guess certain. The Brier score rewards this improvement in the probability estimate. Smaller scores are better.

### A bound on advance prediction

Lock the binary guess before an independent random choice of measurement. Score the first qubit in Z or measure the two qubits in XX or XY. Use a common preparation, calibrated axes, no feedback and no selective rejection. Let $p$ be the probability of guessing correctly and $C$ the mean product of the indicated signs.

$$
S = (2p-1)^2 + C_{XX}^2 + C_{XY}^2 \leq 1.
$$

The three product observables anticommute. The result applies an established [uncertainty relation](https://doi.org/10.1063/1.3678200) to this measurement protocol. In the weak-probe example, the assumed 55% instrument accuracy is compatible with an XX correlation of about 0.994987. At XX = 0.999 the ceiling falls to 52.236%, even if XY is zero.

![Maximum forecast accuracy at each XX correlation for zero XY. The red cross represents incompatible values under the stated assumptions.](results/forecast-limit.svg)

A phase rotation can move a correlation from XX to XY while preserving maximal entanglement. Equation 24 infers a dephasing rate only under its model. Equations 25 and 38 show how to check that assumption.

### What the numerical tests found

The [simulation](code/Uncertainty_Tests.py) drew 1.8 million individual trials across six protocols. A separate 200,000 simulated experiments used binomial counts across two designs and five sample sizes. Each point in the figure uses 20,000 experiments.

![In the common preparation, raw estimates frequently exceed one while a conservative test almost never flags a conflict. When the preparation depends on the setting, the test flags 97.845 percent at 20,000 trials per setting.](results/finite_samples.png)

With one preparation exactly at the bound and 1,000 trials per setting, 11,671 raw sums exceeded one. Only two lower endpoints of simultaneous 95% confidence intervals did. The second design deliberately mixed preparations. At 20,000 trials per setting the test detected this mismatch in 19,569 out of 20,000 repetitions. A conflict calls for checking the assumptions, including calibration, timing and trial selection.

[Individual trial summaries](results/model_trials.csv) · [Repeated experiment results](results/repeated_trials.csv) · [Independent arithmetic checks](code/check_results.py)

### What the photon data establish

[Huang and colleagues](https://doi.org/10.1103/PhysRevLett.129.060401) tested three-party nonlocality. The new analysis uses 16,953 of their published fourfold coincidences across six settings. It evaluates the same algebra for two triples of measured correlations.

| Settings | Sum of squared correlations | Simultaneous 95% limits |
| --- | ---: | ---: |
| 020, 100, 110 | 0.93857 | [0.90484, 0.97544] |
| 121, 001, 011 | 0.84028 | [0.74207, 0.94210] |

Both sums lie below one. The limits cover counting uncertainty under the assumptions in the [data notes](data/README.md). This is an exploratory analysis of postselected data. Charlie’s outcome plays the role of a comparison sign in the algebra. The experiment did not record an advance forecast. The proposed live test remains open. No new laboratory data were collected.

[Derived counts](data/huang_marginals.csv) · [Computed intervals and means](results/photon_reanalysis.csv) · [Original tables I and II](https://arxiv.org/pdf/2203.00889#page=7)

## Reproduce the calculations

Run from the repository root with Python 3.12. The commands regenerate the text summaries, CSV results and figures. The uncertainty simulations use seed 20261222. Once the dependencies are installed, all inputs are local.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python code/Verify_Static_Model.py > results/model.txt
python code/Independent_Quantum_Audit.py > results/audit.txt
python code/plot_bound.py
python code/Uncertainty_Tests.py > results/uncertainty.txt
python code/check_results.py
python code/plot_tests.py
```

The [original model](results/model.txt) and [second implementation](results/audit.txt) check the ideal probe, counterexamples and binomial power. The [extended analysis](results/uncertainty.txt) also checks 10,000 random states, 1,836 combinations of phase and measurement strength and 2,142 emission configurations. The final check script uses rational arithmetic and an alternative binomial interval calculation. It verifies both photon triples, the emission scores and the axis error calculation in equation 47.

## Sources, authorship and review

Sections 3–5 discuss [prediction from qubit measurements](https://doi.org/10.1103/PhysRevLett.114.090403), [diamond sensing by Boss, Cujia, Zopes and Degen](https://doi.org/10.1126/science.aam7009) and [measurement backaction in single-spin tracking](https://doi.org/10.1038/s41586-019-1334-9). The manuscript contains the full references.

Ryan Cox developed the guiding question and analogy. ChatGPT assisted with drafting, mathematical checks and code. The contribution is a proposed protocol, worked comparisons and a reanalysis using established quantum mechanics. No priority claim is made for the underlying inequality. The work supplies no evidence that an isolated decision causes collapse.

The [referee-style critique](review/Measure_the_Static_Referee_Report.pdf) is an AI-assisted analysis of [version 1](https://github.com/AiRC-ai/measure-the-static-not-the-answer/tree/35ac6f3107a1f829dceca313818b2559d09df356). The manuscript has not undergone external peer review. See [CITATION.cff](CITATION.cff) for citation metadata.
