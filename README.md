# Computational Assessment of Geodetic Network Adjustment and Displacement Estimation for Two-Dimensional Deformation Monitoring
## 1. Project Overview

This project presents a computational investigation of a two-dimensional geodetic network subjected to multi-epoch adjustment and deformation analysis. The implementation integrates constrained parametric least-squares estimation, stochastic modelling, variance–covariance analysis, statistical hypothesis testing and inter-epoch coordinate comparison within a Python-based computational framework.

The investigation employs a controlled multi-epoch simulation environment to examine the behaviour of adjusted network coordinates under prescribed observation-error conditions. Subsequent epoch observations are generated using Gaussian-distributed random perturbations governed by specified instrumental precision parameters. The resulting observation datasets are independently processed to derive adjusted coordinates, residuals, covariance information and associated statistical measures.

Particular emphasis is placed on evaluating the statistical consistency of the adjustment results through a posteriori variance-factor estimation, residual assessment and global chi-square hypothesis testing. Statistical test outcomes, including instances of rejection, are retained as part of the computational findings and considered when interpreting the reliability of the derived coordinate estimates.

The adjusted coordinates are subsequently utilised in inter-epoch displacement analysis to investigate horizontal positional changes, displacement magnitudes, propagated uncertainties and the geometric stability of the monitoring network.

The project therefore considers both the computational determination of coordinate deformation and the statistical adequacy of the estimation framework supporting its interpretation.

## 2.Aim and Objectives

### 2.1. Overall Aim

To computationally investigate the adjustment, statistical assessment and inter-epoch displacement estimation of a two-dimensional geodetic network under simulated observation-error conditions.

### 2.2. Specific Objectives

1. Establish a computational representation of a two-dimensional geodetic monitoring network and its observation configuration.
2. Generate multi-epoch observation datasets incorporating Gaussian-distributed errors based on prescribed instrumental precision specifications.
3. Perform independent network adjustments and derive adjusted coordinates, observation residuals and associated variance–covariance information.
4. Evaluate the statistical consistency of the adjusted observation datasets through variance-factor assessment, global hypothesis testing and supplementary residual diagnostics.
5. Determine inter-epoch coordinate displacement components and horizontal displacement magnitudes.
6. Propagate coordinate uncertainties into displacement estimates and examine their statistical implications.
7. Investigate inter-epoch network congruency and geometric stability while accounting for the outcomes of statistical model assessment.
   
## 3. Geodetic and Statistical Framework

The computational framework incorporates the following principal components:
- Constrained parametric least-squares estimation: Determination of adjusted coordinate parameters subject to the adopted datum definition and fixed reference points.
- Observation modelling: Incorporation of horizontal directions and linear distances into the network adjustment.
- Stochastic modelling: Representation of observation precision through prescribed angular and linear standard deviations and corresponding weight matrices.
- Residual analysis: Examination of post-adjustment observation discrepancies and their weighted statistical properties.
- Variance-factor estimation: Computation and interpretation of the a posteriori variance factor.
- Global model testing: Application of chi-square hypothesis testing to evaluate the consistency of the weighted residual sum of squares with the assumed stochastic model.
- Variance–covariance propagation: Derivation and examination of coordinate cofactor and covariance matrices.
- Precision assessment: Computation of coordinate standard deviations and confidence-region representations through error ellipses.
- Inter-epoch deformation analysis: Estimation of coordinate differences, horizontal displacement vectors and displacement magnitudes.
- Congruency assessment: Statistical comparison of adjusted network configurations across observation epochs.
  
## 4. Network Configuration and Simulation

The investigation considers a two-dimensional geodetic network comprising 12 unique stations:

[1, 2, 3, 4, 6, 7, 9, 10, 11, 12, 13, 14]

The datum is defined using three fixed reference stations:

[1, 4, 11]

The remaining nine stations constitute the coordinate parameters estimated during adjustment, corresponding to 18 unknown coordinate components.

The reference observation configuration comprises horizontal direction and linear distance observations. The adopted instrumental precision specifications are incorporated into the stochastic model used for observation weighting.

Subsequent epoch datasets are established through controlled simulation involving Gaussian-distributed random observation perturbations. The prescribed observation precisions provide the standard deviations governing the simulated angular and linear errors.

The simulation framework provides a controlled computational basis for examining coordinate estimation and inter-epoch positional changes. The simulated nature of the observations is distinguished from the statistical outcomes obtained after adjustment.

## 5. Statistical Assessment

A central component of the investigation is the examination of the statistical adequacy of the adjusted observation datasets.

The global model test evaluates the weighted sum of squared residuals against the corresponding chi-square critical interval at the adopted significance level and degrees of freedom.

The resulting test decision is interpreted in relation to the assumed observation stochastic model. Rejection of the global hypothesis is retained and discussed rather than suppressed through retrospective alteration of the observation data or instrumental precision specifications.

Additional assessment considers residual characteristics, variance-factor estimates, covariance-matrix properties and the consistency of derived coordinate precision measures.

Importantly, Gaussian-distributed simulated observation errors do not, by themselves, guarantee acceptance of the global statistical test. The test outcome is therefore treated as an independent computational finding requiring interpretation.

## 6. Multi-Epoch Deformation Analysis

The deformation-monitoring component uses the adjusted coordinate estimates obtained from the respective observation epochs.

The principal analytical quantities include:
- Coordinate displacement components in the X and Y directions.
- Horizontal displacement magnitude.
- Displacement direction and vector representation.
- Propagated displacement uncertainty.
- Point-wise positional changes.
- Inter-epoch congruency and network stability.
The displacement analysis examines the spatial behaviour of the monitoring stations between successive observation epochs. Statistical interpretation considers the uncertainty associated with the adjusted coordinates and the implications of any rejected global model tests.

The distinction between estimated positional change, statistical significance and physical deformation is maintained throughout the interpretation.

## 7. Computational Implementation

The project is implemented in Python using numerical, statistical and graphical computing libraries.

Principal computational operations include:
- Matrix-based least-squares estimation.
- Design-matrix and observation-misclosure construction.
- Weight-matrix formulation.
- Normal-equation solution.
- Residual and variance-factor computation.
- Chi-square statistical testing.
- Cofactor and covariance-matrix derivation.
- Coordinate precision and error-ellipse computation.
- Inter-epoch displacement estimation.
- Congruency assessment.
- Numerical result export and graphical visualisation.
The implementation produces tabular computational results and graphical representations to support examination of the adjusted network configurations and their inter-epoch behaviour.

## 8. Repository Structure

```text
Geodetic_network_monitoring/
│
├── Datasets/
│   ├── Zero_epoch/
│   ├── Epoch_1/
│   └── Epoch_2/
│
├── Scripts/
│   ├── Epoch_0_Corrected_Adjustment.py
│   ├── Epoch_1_Corrected_Adjustment.py
│   ├── Epoch_2_Corrected_Adjustment.py
│   ├── Epoch_0_to_Epoch_1_Displacement_Analysis.py
│   ├── Epoch_1_to_Epoch_2_Displacement_Analysis.py
│   └── Epoch_0_to_Epoch_2_Displacement_Analysis.py
│
├── Outputs/
│   ├── Epoch_0/
│   ├── Epoch_1/
│   ├── Epoch_2/
│   └── Displacement_Analysis/
│
├── Figures/
│
├── Documentation/
│
├── .gitignore
└── README.md
```

## 9. Interpretation and Research Limitations

The investigation is computational and simulation-based. Its findings should therefore be interpreted within the assumptions governing the simulated observation errors, adopted instrumental precisions, datum definition and stochastic model.

Global statistical test rejection indicates that the adjusted residuals are inconsistent with the assumed stochastic model at the selected significance level. Such rejection is not automatically equivalent to invalid coordinate estimates, nor does it independently establish the presence of physical deformation.

Nevertheless, it has implications for the interpretation of estimated precision, propagated uncertainties and subsequent statistical decisions. Deformation estimates are consequently discussed in conjunction with their associated statistical limitations.

The project does not treat successful global statistical testing as a predetermined outcome. Instead, the statistical assessment forms part of the investigation into the reliability and interpretation of computationally derived deformation estimates.

## 10. Technologies

Python — computational implementation and numerical processing.

NumPy — matrix operations and numerical linear algebra.

Pandas — observation and result management.

SciPy — statistical distributions and hypothesis testing.

Matplotlib — network visualisation, displacement plots and error ellipses.

Excel/CSV — structured observation inputs and computational result exports.

## 11. Research Contribution

The project integrates geodetic network adjustment, stochastic model assessment and multi-epoch displacement analysis into a unified computational workflow.

Its contribution lies in examining the relationship between adjusted coordinate estimates, their statistical properties and the interpretation of inter-epoch positional changes. By retaining and discussing statistical test rejection alongside the derived deformation quantities, the investigation provides an opportunity to examine the limitations of stochastic model assumptions in computational geodetic monitoring.

The resulting framework supports technical discussion of coordinate estimation, uncertainty propagation, network congruency and the statistical interpretation of deformation-monitoring results.

[Read the Full Technical Report (PDF)](Documentation/Computational_Analysis_of_Displacements_2D_Geodetic_Network.pdf)
