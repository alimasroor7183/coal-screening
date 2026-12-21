# Verification

The Python command-line workflow ran on the complete set of 23 study LAS files. A second run regenerated the five archived result files and compared their contents with the repository references. The script outputs were also compared with the prior manuscript notebook's sensitivity grid, baseline picks, paired-test probabilities, and Blamore 1 overlap table.

| Check | Observed result |
| --- | ---: |
| Source LAS files | 23 |
| Wells eligible for screening | 15 |
| Baseline candidates | 240 |
| Wells with baseline candidates | 13 |
| Candidate counts across the 16 sensitivity combinations | 56–332 |
| Candidate-minus-roof median contrast, minimum 3 pairs per well | +0.133 in |
| Candidate-minus-floor median contrast, minimum 3 pairs per well | +0.205 in |
| Holm-adjusted p-values, roof and floor, minimum 3 pairs per well | 0.01171875 and 0.01953125 |
| Blamore 1 candidates | 33 |
| Positive overlap with completion-report coal shows | 15 |
| Positive overlap with published appraisal intersections | 29 |

These checks verify the documented LAS-based workflow and derived tables. The historical figure notebook passed syntax checks. Its full run remains unverified.
