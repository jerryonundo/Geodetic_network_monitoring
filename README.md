# Computational Analysis of Displacements for Monitoring Deformation in a Two-Dimensional Geodetic Network

## Project Overview

This project investigates displacement and deformation within a two-dimensional geodetic network through the computational application of established geodetic adjustment and statistical analysis techniques.

Using Python, the study processes observations from three observation epochs to establish adjusted network coordinates, quantify positional changes and evaluate the statistical significance of detected displacements.

The workflow integrates **constrained least squares adjustment, coordinate covariance analysis, displacement computation and statistical congruency testing** to provide a reproducible approach to geodetic deformation monitoring.

## Research Objectives

The project was guided by the following objectives:

1. Establish the two-dimensional reference epoch of the geodetic network.
2. Establish subsequent epochs of the network through constrained adjustment.
3. Compute point-wise displacements between observation epochs.
4. Conduct statistical deformation analysis to evaluate positional changes within the network.

## Network Configuration

| Parameter | Description |
|---|---|
| Network dimension | Two-dimensional |
| Total network points | 12 |
| Fixed datum points | 1, 4 and 11 |
| Monitoring points | 9 |
| Observation types | Horizontal directions and distances |
| Adjustment method | Constrained Least Squares Adjustment |
| Computational environment | Python |
| Error ellipse confidence level | 95% |
| Significance level | 0.05 |

The three fixed datum points provide the reference framework for the epoch-wise adjustments, while the remaining nine points are monitored for positional changes.

## Computational Methodology

The analysis follows a sequential computational workflow:

### 1. Epoch-wise Network Adjustment

Each observation epoch is independently processed using constrained two-dimensional least squares adjustment. The fixed datum points are maintained across the epochs to provide a consistent reference framework.

### 2. Precision and Statistical Assessment

The adjustment process produces coordinate estimates, residuals, covariance information, coordinate standard deviations and 95% confidence error ellipses.

### 3. Displacement Computation

Coordinate differences are computed between the adjusted epochs:

- Epoch 0 – Epoch 1
- Epoch 1 – Epoch 2
- Epoch 0 – Epoch 2

For each monitoring point, displacement components are calculated as:

\[
\Delta X=X_{\mathrm{new}}-X_{\mathrm{reference}}
\]

\[
\Delta Y=Y_{\mathrm{new}}-Y_{\mathrm{reference}}
\]

The resulting two-dimensional displacement magnitude is:

\[
d=\sqrt{(\Delta X)^2+(\Delta Y)^2}
\]

### 4. Congruency Testing

Global and point-wise statistical tests are applied to evaluate the significance of coordinate changes between epochs.

The covariance information from the respective epoch adjustments is incorporated into the displacement analysis. Statistical decisions are evaluated at a 5% significance level using the chi-square distribution.

## Key Areas of Investigation

- Stability of the adjusted two-dimensional geodetic network.
- Positional precision and uncertainty of monitoring points.
- Spatial distribution and magnitude of computed displacements.
- Global congruency between observation epochs.
- Point-wise displacement significance.
- Identification of points requiring further investigation.

Point 7 is identified as a particular point of interest for further investigation. This observation is not, by itself, a classification of the point as an outlier.

## Project Outputs

The computational workflow generates:

- Adjusted coordinates for all three epochs.
- Statistical adjustment summaries.
- Coordinate corrections and observation residuals.
- Coordinate cofactor and covariance matrices.
- Coordinate standard deviations.
- 95% confidence error ellipses.
- Epoch-to-epoch displacement results.
- Global congruency test results.
- Point-wise statistical test results.
- Displacement vector visualisations.
- Statistical comparison plots.
- Excel workbooks and CSV outputs for further analysis and documentation.

## Repository Structure

```text
Deformation/
│
├── Datasets/
│   ├── Zero_epoch/
│   ├── Epoch_1/
│   └── Epoch_2/
│
├── Scripts/
│   ├── Epoch_0_Adjustment.py
│   ├── Epoch_1_Adjustment.py
│   ├── Epoch_2_Adjustment.py
│   ├── Epoch_0_1_Displacement.py
│   ├── Epoch_1_2_Displacement.py
│   └── Epoch_0_2_Displacement.py
│
├── Outputs/
│   ├── Epoch_0/
│   ├── Epoch_1/
│   ├── Epoch_2/
│   └── Displacement_Analysis/
│
└── README.md
```

*The repository structure is indicative and can be aligned with the final uploaded files.*

## Technologies Used

- **Python** – Computational implementation.
- **NumPy** – Numerical computations and matrix operations.
- **Pandas** – Observation and results management.
- **SciPy** – Statistical distributions and hypothesis testing.
- **Matplotlib** – Statistical plots and displacement visualisations.
- **OpenPyXL** – Excel workbook processing and reporting.

## Research Significance

The project demonstrates how established geodetic principles can be implemented within a programmable computational environment to support repeatable network adjustment and deformation analysis.

It provides a structured workflow for evaluating positional changes across observation epochs while considering coordinate precision and statistical significance.

## Scope and Limitations

The investigation is restricted to a two-dimensional geodetic network and the three observation epochs considered. The analysis focuses on constrained least squares adjustment, coordinate displacement and congruency assessment.

Robust outlier detection and advanced reliability analysis are outside the scope of this project and are reserved for further investigation.

## Author

**Graduate Geospatial Engineer**

**Project:** Computational Analysis of Displacements for Monitoring Deformation in a Two-Dimensional Geodetic Network

**Computational implementation:** Python

---

*This repository documents the computational workflow, analytical outputs and supporting materials developed for the geodetic deformation monitoring study.*
