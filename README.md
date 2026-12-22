# Measure the Static, Not the Answer

**Ryan Cox** · Research manuscript and reproducible calculations · December 2026

[Read the paper (PDF)](paper/Measure_the_Static_Not_the_Answer_Revised.pdf) · [Editable manuscript (Word)](paper/Measure_the_Static_Not_the_Answer_Revised.docx) · [Technical critique (PDF)](review/Measure_the_Static_Referee_Report.pdf)

I see a hand rise behind a pane of frosted glass and predict a knock. I reach for the latch. The person on the other side sees my shadow and lowers their hand. Was my forecast wrong, or did my response prevent the knock?

That question motivates a test with two qubits. **How much can a signal available now tell us about a later measurement, and how can we tell whether collecting or acting on the signal changed the outcome?**

The engineering analogy comes from [TEMPEST](https://csrc.nist.gov/glossary/term/TEMPEST). A device can reveal something about its operation through emissions outside its intended output. Here, *static* means the fluctuations at a second detector. Only fluctuations that add information beyond the preparation can improve the forecast.

## Three comparisons

| Question | Comparison | Quantity to measure |
| --- | --- | --- |
| What can I learn from a signal already leaving the source? | Score two forecasts on the same trials, with and without the signal available by the deadline. | Accuracy and mean squared probability error (Brier score) |
| What did the added probe change? | Bypass the probe or run it with the display hidden. | Correlations measured along complementary axes on fresh pairs |
| What did acting on the signal change? | Compare signal-triggered flips with matched random flips and with no action. | Frequency of the target result 01 |

## What the calculation shows

The ideal example starts with a Bell pair that yields 01 or 10 with equal probability when measured in Z. A weak probe reads the first qubit. The model **assumes** a symmetric probe accuracy of 55%. With no evolution before the Z readout, the forecast succeeds 55% of the time and the overall split stays 50–50. In separate trials, using the signal to flip both qubits raises the frequency of 01 to 55%.

The same forecast score is possible after a strong measurement with a noisy display that destroys the entanglement. This is why the experiment also needs a complementary measurement.

![Plot of the accuracy bound. A 55% forecast is possible at 99.499% X correlation. At 99.9% the ceiling is 52.24%.](results/forecast-limit.svg)

Let $p$ be the probability of correctly guessing the first qubit’s Z result. Let $C_{XX}$ and $C_{XY}$ be the mean products of the two readings for the indicated measurement axes. The technical critique derives the following check from the [uncertainty relation for anticommuting observables](https://doi.org/10.1063/1.3678200).

$$
(2p-1)^2 + C_{XX}^2 + C_{XY}^2 \leq 1
$$

The guess must be fixed before the measurement setting is randomly chosen. The groups must sample the same preparation, with calibrated axes, no feedback and no selective rejection. The red cross is a hypothetical combination that violates the bound. Any apparent excess would first require checking timing, calibration, data selection and statistical uncertainty.

## Scope and a limitation of Equation 24

This is a theoretical analysis and proposed experiment. No new laboratory data are reported. The paper draws on earlier work including [Boss et al. on diamond sensing](https://doi.org/10.1126/science.aam7009), [Cujia et al. on measurement backaction](https://doi.org/10.1038/s41586-019-1334-9) and [Tan et al. on predicting qubit measurements](https://doi.org/10.1103/PhysRevLett.114.090403). The paper contains full references.

**Equation 24 is conditional on a dephasing model.** A phase rotation can give the same apparent loss of X correlation while preserving maximal entanglement. Page 3 of the critique shows how additional measurement settings distinguish those cases. An assigned cue cannot establish what a person privately intended. The manuscript presents intention-induced collapse as a hypothesis. It supplies no evidence that an isolated decision causes collapse.

## Reproduce the calculations

From the repository root, run the [numerical supplement](code/Verify_Static_Model.py) and regenerate the figure. Both use only the Python standard library.

```sh
python3 code/Verify_Static_Model.py
python3 code/plot_bound.py
```

For the [second implementation](code/Independent_Quantum_Audit.py), the tested environment used Python 3.12, NumPy and SciPy.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python code/Independent_Quantum_Audit.py
```

Compare the [model output](results/model.txt) with the [audit output](results/audit.txt). Both scripts calculate the expected results directly. The audit also checks the operator identities, alternate probes, phase counterexample and sample-size estimates. Its random matrix checks use a fixed seed.

| Quantity | Expected result |
| --- | ---: |
| Correct guesses per 1,000 trials, on average | 550 |
| X correlation after the ideal probe | 0.994987437 |
| Probability of matching X readings | 99.749372% |
| Bell-state fidelity for the ideal probe | 0.997493719 |
| One-sided null probability of at least 527 correct guesses in 1,000 fair trials | 4.68436% |

## Authorship and review

Ryan Cox developed the guiding question and analogy. ChatGPT assisted with drafting, mathematical checks and code. The accompanying report is an AI-generated referee-style critique. Its second implementation is a computational cross-check, with no claim of external peer review or independent experimental replication.

For citation metadata, see [CITATION.cff](CITATION.cff). Feedback on the assumptions, counterexamples and experimental controls is welcome through GitHub issues.
