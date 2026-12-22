# Published photon counts and derived marginals

The source is Liang Huang et al., [Experimental Demonstration of Genuine Tripartite Nonlocality under Strict Locality Conditions](https://doi.org/10.1103/PhysRevLett.129.060401), *Physical Review Letters* **129**, 060401 (2022). See the [supplementary material, tables I and II, pp. 7–8](https://arxiv.org/pdf/2203.00889#page=7) in [arXiv:2203.00889v2](https://arxiv.org/abs/2203.00889v2).

The authors reported 33,770 fourfold coincidence events. [huang_marginals.csv](huang_marginals.csv) gives derived counts for all twelve settings. It contains aggregate counts only. The analysis, choice of settings, derived sums and intervals are additions to the present manuscript.

## Reconstruct the CSV

Treat each setting as a **three-character string** to preserve leading zeros. The digits are Alice’s, Bob’s and Charlie’s basis choices, in order. Index the eight count columns of table II from 1 to 8 in the published order `+++`, `++-`, `+-+`, `+--`, `-++`, `-+-`, `--+`, `---`.

| Column | Definition |
| --- | --- |
| `setting` | Three basis choices, in Alice, Bob, Charlie order |
| `n` | Sum of all eight counts |
| `ac_equal` | Alice and Charlie agree. Add columns 1, 3, 6 and 8. |
| `ab_equal` | Alice and Bob agree. Add columns 1, 2, 7 and 8. |

For example, setting 020 has 2,693 Alice–Charlie matches among 2,739 events. Its mean sign product is 2 × 2,693 / 2,739 − 1 = 0.9664111.

## Select the two triples

Alice and Charlie use Z or X for settings 0 or 1. Bob’s first two axes are (Z + X)/√2 and (Z − X)/√2. His third is Z. Fix Charlie’s basis in each triple. Use Bob’s third setting for the Alice–Charlie term. Sum over the outcome of the unused party in each term.

| Charlie’s setting | Alice–Charlie term | Alice–Bob terms | Coincidences |
| --- | --- | --- | ---: |
| 0 | 020 | 100 and 110 | 8,406 |
| 1 | 121 | 001 and 011 | 8,547 |

The first operator anticommutes with the other two on Alice. The latter two anticommute on Bob. Sum the squares of the three mean products. The remaining six rows allow a sensitivity check by using Bob’s first or second setting for the Alice–Charlie term instead. The four alternative point estimates are in [uncertainty.txt](../results/uncertainty.txt).

## Interpret the uncertainty

The six primary means share a 95% confidence box. For each proportion use an exact two-sided Clopper–Pearson interval with tail probability 0.05/12. Map endpoints to sign means with 2p − 1. The minimum squared value is zero if the interval straddles zero. Otherwise take the smaller squared endpoint. For the maximum take the larger squared endpoint. Sum the three minima and the three maxima separately for each triple. Equations 39–43 explain the calculation, including the bias correction for the point estimate.

The intervals condition on setting totals and assume independent trials with stable probabilities in each setting. Applying the inequality requires nominal axes and a common preparation for the settings. The original experiment used postselection and fair sampling. The intervals do not account for selection of this analysis after inspecting the data, detector bias, drift or axis calibration. The sensitivity checks are descriptive and outside the six-mean family. There is no time-ordered prediction record here.

From the repository root, run [Uncertainty_Tests.py](../code/Uncertainty_Tests.py) and then [check_results.py](../code/check_results.py) to reproduce and check the [derived quantities](../results/photon_reanalysis.csv).
