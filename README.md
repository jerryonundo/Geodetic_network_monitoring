# Computational Assessment of Geodetic Network Adjustment and Displacement Estimation for Two-Dimensional Deformation Monitoring

## 1. Project Overview

This project presents a Python-based computational workflow for adjusting a two-dimensional geodetic control network and assessing its temporal stability across three observation epochs. The workflow combines constrained parametric least-squares adjustment, station-orientation estimation, stochastic weighting, residual and reliability assessment, coordinate covariance analysis, and inter-epoch network congruency testing.

The study network contains twelve stations. Points 1, 4 and 11 define the fixed datum, while the remaining nine stations are treated as monitoring points. Direction observations are recorded from five occupied instrument stations, with a local reference direction set to zero at each setup. The adjustment estimates a separate orientation parameter for each occupied station rather than assuming that the local instrument reference direction is aligned with the coordinate-system axis.

The same adjustment configuration and stochastic assumptions are applied to Epochs 0, 1 and 2. The adjusted coordinates and coordinate covariance matrices are then used in three pairwise comparisons:

- Epoch 0–Epoch 1
- Epoch 1–Epoch 2
- Epoch 0–Epoch 2

The principal finding is that all three epoch adjustments pass their global chi-square tests, all three pairwise global congruency tests retain the null hypothesis of network congruency, and no monitoring station exhibits statistically significant displacement at the 5% point-wise significance level.

## 2. Project Objectives

1. Formulate direction and distance observation equations for a constrained two-dimensional geodetic network.
2. Estimate station coordinates and occupied-station orientation parameters using iterative weighted least squares.
3. Evaluate the internal statistical consistency of each epoch adjustment using a global chi-square test.
4. Assess coordinate precision, covariance information, confidence ellipses and individual observation reliability.
5. Calculate horizontal coordinate differences between the three observation epochs.
6. Evaluate global network congruency and point-wise displacement significance for each epoch pair.

## 3. Network Configuration and Observation Data

| Item | Configuration |
|---|---:|
| Total network stations | 12 |
| Fixed datum stations | Points 1, 4 and 11 |
| Monitoring stations | 9 |
| Occupied instrument stations | 5 |
| Direction observations per epoch | 49 |
| Distance observations per epoch | 6 |
| Total observations per epoch | 55 |
| Free coordinate components | 18 |
| Station orientation parameters | 5 |
| Total estimated parameters | 23 |
| Degrees of freedom | 32 |

The direction readings are treated as observations associated with five local instrument orientations. The first reference sight at each occupied station has a recorded horizontal-circle reading of zero. These zero readings define the local direction reference; they do not imply that the instrument's orientation relative to the network coordinate system is zero. A separate orientation parameter is therefore estimated for each occupied station.

### Adopted a priori precision

| Observation type | Standard deviation |
|---|---:|
| Horizontal direction | 1 arcsecond = 4.848136811 × 10⁻⁶ rad |
| Horizontal distance | 0.0005 m (0.5 mm) |

The datum is held by fixing the X and Y coordinates of Points 1, 4 and 11 in each epoch adjustment.

## 4. Methodology

### 4.1 Direction observation model

The direction observations are modelled using a station-specific orientation parameter:

$$
r_{ij}=\alpha_{ij}(X,Y)-\omega_i+\varepsilon_{ij}
$$

where \(r_{ij}\) is the observed horizontal direction, \(\alpha_{ij}\) is the coordinate-derived azimuth from occupied station \(i\) to target \(j\), \(\omega_i\) is the orientation parameter for the occupied station, and \(\varepsilon_{ij}\) is the direction observation error.

### 4.2 Distance observation model

Horizontal distances are represented by the planar baseline length:

$$
s_{ij}=\sqrt{(X_j-X_i)^2+(Y_j-Y_i)^2}+\varepsilon_{s,ij}
$$

where \(s_{ij}\) is the measured distance and \(\varepsilon_{s,ij}\) is its observation error.

### 4.3 Iterative constrained least-squares adjustment

Each epoch is independently adjusted using weighted least squares. The unknowns comprise eighteen free coordinate components and five station-orientation parameters. The three datum stations remain fixed throughout the solution.

The observation equations are linearised about the current approximate parameters. Coordinate and orientation corrections are computed from the normal equations and applied iteratively until the adopted convergence criterion is satisfied. Each of the three supplied epoch adjustments converged in five iterations.

The adjustment exports adjusted coordinates, residuals, station orientations, coordinate and parameter covariance information, standard deviations, 95% error-ellipse parameters, observation redundancy numbers, standardized residuals and iteration history.

### 4.4 Global adjustment validation

The weighted residual sum is used as the global chi-square statistic:

$$
Q=\mathbf{v}^{T}\mathbf{W}\mathbf{v}
$$

For 32 degrees of freedom and a 5% two-tailed test, the acceptance interval is 18.290765 to 49.480438. An epoch is considered statistically consistent with the adopted a priori stochastic model when its weighted residual sum lies within this interval.

### 4.5 Observation reliability

Individual observations are assessed using redundancy numbers and a priori standardized residuals. A Bonferroni-adjusted procedure is used to account for testing multiple observations within an epoch. Reliability diagnostics are interpreted separately from the global adjustment test and the inter-epoch deformation tests.

### 4.6 Inter-epoch displacement and congruency

For each monitoring station, the coordinate displacement between epochs \(a\) and \(b\) is calculated as:

$$
\Delta X_i=X_{i,b}-X_{i,a},\qquad
\Delta Y_i=Y_{i,b}-Y_{i,a}
$$

The horizontal displacement magnitude is:

$$
d_{2D,i}=\sqrt{(\Delta X_i)^2+(\Delta Y_i)^2}
$$

For the pairwise tests, the displacement covariance is formed as the sum of the two epoch coordinate covariance matrices:

$$
\mathbf{C}_{d}=\mathbf{C}_{a}+\mathbf{C}_{b}
$$

This formulation assumes that coordinate errors from separate epoch adjustments are statistically independent. The global congruency statistic is:

$$
T_{\mathrm{global}}=\mathbf{d}^{T}\mathbf{C}_{d}^{-1}\mathbf{d}
$$

For nine two-dimensional monitoring stations, the test has eighteen degrees of freedom. At the 5% significance level, the upper critical chi-square value is 28.869299.

Point-wise displacement is assessed using the corresponding two-dimensional displacement vector and its 2 × 2 covariance submatrix. The 5% critical value for two degrees of freedom is 5.991465. Fixed datum stations are excluded from point-wise monitoring tests because their coordinates are constrained in every epoch.

## 5. Results

### 5.1 Epoch adjustment and global validation

| Epoch | Iterations | Weighted residual sum (Q) | A posteriori variance factor | Two-sided p-value | Global test |
|---|---:|---:|---:|---:|---|
| Epoch 0 | 5 | 21.811223 | 0.681601 | 0.175309 | Passed |
| Epoch 1 | 5 | 46.962395 | 1.467575 | 0.085474 | Passed |
| Epoch 2 | 5 | 27.838269 | 0.869946 | 0.645329 | Passed |

All three weighted residual sums fall within the 5% chi-square acceptance interval of 18.290765–49.480438. The global tests therefore do not reject the adopted a priori stochastic model for any of the three epoch adjustments.

### 5.2 Global network congruency

| Epoch comparison | Global statistic | Degrees of freedom | Critical value | p-value | Decision |
|---|---:|---:|---:|---:|---|
| Epoch 0–1 | 2.372605 | 18 | 28.869299 | 0.999996 | Congruent |
| Epoch 1–2 | 12.253122 | 18 | 28.869299 | 0.833897 | Congruent |
| Epoch 0–2 | 16.399035 | 18 | 28.869299 | 0.564720 | Congruent |

For every pairwise comparison, the global statistic is below the critical value and the p-value is greater than 0.05. The null hypothesis of global network congruency is therefore not rejected in any comparison.

### 5.3 Point-wise displacement assessment

No non-datum station exceeded the point-wise chi-square critical value of 5.991465 in any of the three comparisons. The largest point-wise statistic was 5.389869 at Point 7 in the Epoch 0–2 comparison, with a p-value of 0.067547. This remains above the 5% significance threshold and is therefore not classified as significant displacement.

The largest calculated horizontal coordinate differences from the supplied adjusted-coordinate workbooks were:

| Epoch comparison | Point | Maximum coordinate difference |
|---|---:|---:|
| Epoch 0–1 | Point 5 | 0.131 mm |
| Epoch 1–2 | Point 10 | 0.429 mm |
| Epoch 0–2 | Point 10 | 0.355 mm |

These are coordinate-difference magnitudes, not statistically significant movements. The corresponding point-wise tests do not provide evidence of significant displacement at any monitoring station.

### 5.4 Observation reliability finding

The observation reliability assessment identified one Bonferroni-significant direction observation in Epoch 1: Observation 20, from occupied Station 2 to Point 4. Its residual is +3.314463 arcseconds, its a priori standardized residual is 3.681512, and its redundancy number is 0.810539. Its Bonferroni-adjusted p-value is 0.012752.

This observation-level flag does not constitute evidence of station displacement. It should be checked against the source observation record before final publication. No observation should be deleted or reweighted solely to obtain a preferred global or deformation-test result.

The reliability assessment also identifies four direction observations with redundancy numbers below 0.10. These low-redundancy observations have limited individual error-detection capability and should be considered when discussing the network's internal reliability.

## 6. Interpretation

The results distinguish two related but different statistical questions. The epoch-wise global chi-square tests assess whether the residuals within each individual adjustment are compatible with the adopted stochastic model. The inter-epoch congruency tests assess whether the coordinate differences between two adjusted network solutions are statistically significant.

All three epoch adjustments converged and passed their global tests. The three pairwise global congruency tests also failed to reject the null hypothesis of network congruency, and none of the nine monitoring stations showed statistically significant displacement in any pairwise comparison at the 5% level.

The largest observed coordinate difference is 0.429 mm at Point 10 between Epochs 1 and 2. Its magnitude alone does not establish movement; the point-wise covariance-based test is the relevant inferential measure. The largest point-wise statistic, at Point 7 in the Epoch 0–2 comparison, also remains below its critical value.

The Epoch 1 direction observation flagged by the reliability assessment is an observation-level issue and should remain distinct from the deformation conclusion. A global adjustment test can pass while an individual observation is flagged by a multiple-testing procedure. The two outcomes are not contradictory because they evaluate different hypotheses.

## 7. Conclusions

1. A consistent iterative station-orientation adjustment model was applied to all three epochs using the same datum constraints and a priori observation precisions.
2. Each epoch contained 55 observations, 23 estimated parameters and 32 degrees of freedom, and each adjustment converged in five iterations.
3. All three epoch-wise global chi-square tests passed at the 5% significance level.
4. All three pairwise global congruency tests retained the null hypothesis of network congruency.
5. No statistically significant displacement was detected at any of the nine monitoring stations in the Epoch 0–1, Epoch 1–2 or Epoch 0–2 comparisons.
6. The largest calculated coordinate difference was 0.429 mm at Point 10 between Epochs 1 and 2; it was not statistically significant.
7. One Epoch 1 direction observation was flagged by the Bonferroni-adjusted observation reliability test and should be reviewed against its source record.

The overall results indicate that the network remained statistically congruent across the three investigated epochs, conditional on the adopted fixed datum, observation stochastic model and cross-epoch covariance assumption. The conclusion is that no statistically significant displacement was detected; it is not proof that the physical movement of every station was exactly zero.

## 8. Limitations and Recommendations

- The three datum stations (Points 1, 4 and 11) are held fixed in every epoch. The deformation assessment is therefore relative to this adopted datum and assumes its stability.
- The displacement covariance calculation uses \(\mathbf{C}_{d}=\mathbf{C}_{a}+\mathbf{C}_{b}\), which assumes independence between coordinate errors from separate epochs. If common error sources or correlated observations exist across epochs, cross-epoch covariance terms should be evaluated.
- The Epoch 1 direction observation from Station 2 to Point 4 should be checked against the original observation record. It should not be removed or reweighted without an independently justified reason.
- Four direction observations have low redundancy, limiting their individual error-detection capability. Additional independent observations or improved network geometry may strengthen reliability.
- The precision assumptions, instrument details, acquisition dates and provenance of each epoch should be documented from the project records.
- All three error-ellipse figures should use a consistent and correctly labelled enlargement factor when presented together.
- A non-significant test result should be interpreted as insufficient statistical evidence of displacement under the adopted model, not as proof of absolute physical immobility.

## 9. Repository Structure

The repository is organised as follows:

```text
Geodetic_network_monitoring/
├── Datasets/
├── Documentation/
├── Outputs/
│   ├── Epoch_0/
│   ├── Epoch_1/
│   ├── Epoch_2/
│   ├── Displacement_Epoch_0_to_Epoch_1/
│   ├── Displacement_Epoch_1_to_Epoch_2/
│   └── Displacement_Epoch_0_to_Epoch_2/
├── Report/
├── Scripts/
├── .gitignore.txt
└── README.md
```

| Directory | Contents |
|---|---|
| `Datasets/` | Epoch-specific coordinate, direction and distance observation workbooks used by the adjustment scripts. |
| `Documentation/` | Supporting technical notes and project documentation. |
| `Outputs/Epoch_0/` | Epoch 0 adjusted coordinates, statistics, residuals, covariance products and network/precision figures. |
| `Outputs/Epoch_1/` | Epoch 1 adjustment results and figures. |
| `Outputs/Epoch_2/` | Epoch 2 adjustment results and figures. |
| `Outputs/Displacement_Epoch_0_to_Epoch_1/` | Epoch 0–1 displacement and congruency results, tables and plots. |
| `Outputs/Displacement_Epoch_1_to_Epoch_2/` | Epoch 1–2 displacement and congruency results, tables and plots. |
| `Outputs/Displacement_Epoch_0_to_Epoch_2/` | Epoch 0–2 displacement and congruency results, tables and plots. |
| `Report/` | Project technical report. |
| `Scripts/` | Python adjustment and displacement-analysis scripts. |

## 10. Reproducing the Analysis

### Software requirements

The Python workflow uses:

- Python
- NumPy
- pandas
- SciPy
- Matplotlib
- openpyxl

Install the required packages in the Python environment used to run the scripts:

```bash
pip install numpy pandas scipy matplotlib openpyxl
```

### Execution sequence

1. Place the epoch input workbooks in the dataset locations expected by the adjustment scripts.
2. Set the project-root path in each script to the local repository location, where applicable.
3. Run the iterative adjustment separately for Epoch 0, Epoch 1 and Epoch 2.
4. Confirm convergence, observation counts, degrees of freedom and global chi-square results for each epoch.
5. Run the three pairwise displacement-analysis scripts using the corresponding adjusted-coordinate and coordinate-covariance workbooks.
6. Review the global congruency results, point-wise tests, displacement tables and generated figures.
7. Retain the exported Excel workbooks and plots in their corresponding `Outputs/` subdirectories.

The coordinate columns used in the adjusted-coordinate workbooks are:

| Dataset | X coordinate | Y coordinate |
|---|---|---|
| Epoch 0 | `X_ref` | `Y_ref` |
| Epoch 1 | `X_1` | `Y_1` |
| Epoch 2 | `X_2` | `Y_2` |

The adjustment output includes the `Coordinate_Covariance` sheet, which is used in the pairwise displacement covariance calculations.

## 11. References

- Ghilani, C. D. (2017). *Adjustment Computations: Spatial Data Analysis* (6th ed.). John Wiley & Sons.
- Kuang, S. (1996). *Geodetic Network Analysis and Optimal Design: Concepts and Applications*. Ann Arbor Press.

---

**Project status:** Three epoch adjustments and all three pairwise congruency analyses have been completed. The results indicate no statistically significant displacement at the monitoring stations under the adopted model. The Epoch 1 observation-level reliability flag and the documented methodological assumptions should be reviewed before final publication.
