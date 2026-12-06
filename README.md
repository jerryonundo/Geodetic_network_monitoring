# Computational Analysis of Displacements for Monitoring Deformation in a Two-Dimensional Geodetic Network

## 1. Project Overview

This project presents a computational geodetic investigation of coordinate displacements and network stability through the rigorous adjustment and statistical evaluation of a two-dimensional geodetic control network observed over three temporal epochs.

The investigation employs **constrained parametric least-squares adjustment** to estimate adjusted station coordinates from horizontal direction and distance observations. The adjusted coordinate solutions are subsequently subjected to precision assessment, covariance analysis, inter-epoch displacement computation and statistical congruency testing.

The computational framework is implemented exclusively in Python, integrating numerical linear algebra, stochastic modelling, statistical hypothesis testing and graphical representation to investigate the coordinate behaviour of a geodetic network across successive observation epochs.

The study is designed to distinguish statistically significant coordinate displacement from the broader question of network geometrical stability.

## 2. Geodetic Network Configuration

The network comprises twelve stations observed across three epochs:

- Epoch 0 – Reference epoch
- Epoch 1 – First subsequent observation epoch
- Epoch 2 – Second subsequent observation epoch

Three stations, Points 1, 4 and 11, are maintained as fixed datum stations throughout the adjustment process. The remaining nine stations constitute the monitoring network.

| Network parameter | Configuration |
|---|---:|
| Total network stations | 12 |
| Fixed datum stations | 3 |
| Monitoring stations | 9 |
| Coordinate dimensionality | 2D |
| Coordinate components estimated | 18 |
| Fixed coordinate components | 6 |
| Original observation count | 55 |
| Original degrees of freedom | 37 |
| Observation types | Horizontal directions and distances |
| Observation epochs | 3 |

### Observation stochastic model

The adopted a priori observation precision is:

| Observation type | Standard deviation |
|---|---:|
| Horizontal directions | 1 arcsecond |
| Horizontal distances | 0.5 mm |

The observation weights are formulated from the adopted instrumental precision specifications, providing the stochastic foundation for the least-squares estimation process.

## 3. Computational and Adjustment Methodology

### 3.1 Constrained parametric least-squares estimation

Each observation epoch is independently adjusted using a constrained two-dimensional parametric least-squares model.

The adjustment estimates the unknown coordinate corrections while maintaining the prescribed datum definition through the fixed coordinate constraints.

The classical adjustment model assumes a set of observations 𝑙, a functional relationship 
described by the design matrix 𝐴, and unknown parameters 𝑥. The residual vector 𝑣 represents 
the difference between the observed and computed values: 

v = 𝐴X −L

Where, 𝐴  is Partial derivatives of observation equations- Design matrix 

X are corrections to initial coordinates 
L represent the misclosures: observed - computed values 
v represents the residuals: corrections to observations 
The matrix representation of this equation for 𝑚 observations and 𝑛 unknowns is; 
<img width="309" height="109" alt="image" src="https://github.com/user-attachments/assets/bd414c80-f9b6-40f2-87e1-aaa2d5bab140" />

The objective is to find an estimate 𝑥̂ of the unknowns that minimizes the weighted sum of 
squared residuals: 
min (𝑣𝑇𝑃𝑣) 
v = 𝐴𝑥 −𝑙 defines the residuals vector 
P is the weight matrix 
v𝑇𝑣 is the objective function of the weighted least squares.  
This minimization process ensures that observations with higher reliability, that is, lower 
variance, thus higher weights, contribute more significantly to the final solution. As stated by 
Moritz (1978), the resulting estimators from this approach are linear, unbiased, and possess 
minimum variance, properties foundational to the precision and reliability of geodetic adjustment 
results
The constrained normal equations are solved using the adopted weighted least-squares formulation.

### 3.2 Stochastic modelling and precision assessment

The stochastic model is established using the prescribed direction and distance standard deviations.

The adjustment incorporates the corresponding observation weight matrix and derives the coordinate cofactor and covariance matrices.

The computational assessment includes:

- Adjusted coordinate estimation.
- Coordinate correction analysis.
- Observation residual evaluation.
- A posteriori variance factor estimation.
- Global statistical testing.
- Coordinate standard deviation estimation.
- Covariance matrix examination.
- 95% confidence error ellipse computation.

The error ellipses provide a graphical representation of the estimated positional uncertainty and its directional characteristics.

For graphical interpretation, the plotted ellipses employ a scale factor of 200, explicitly distinguished from their statistical confidence level.

### 3.3 Inter-epoch displacement estimation

Coordinate solutions from the independently adjusted epochs are compared through three temporal combinations:

1. Epoch 0–Epoch 1.
2. Epoch 1–Epoch 2.
3. Epoch 0–Epoch 2.

For each monitoring station, the coordinate displacement components are calculated as:

<img width="281" height="60" alt="image" src="https://github.com/user-attachments/assets/292862e7-05c6-458a-aba8-f24e5a82f28f" />


The resultant horizontal displacement is:

<img width="119" height="28" alt="image" src="https://github.com/user-attachments/assets/4103399f-b66c-45b5-8676-46727657baef" />


The displacement vector is consequently evaluated in both magnitude and directional components.

### 3.4 Propagation of coordinate uncertainty

The uncertainty associated with the inter-epoch displacement estimates is evaluated through covariance propagation.

Under the adopted assumption of statistical independence between epoch-specific coordinate solutions

The resulting displacement covariance matrix provides the stochastic basis for subsequent congruency assessment.

### 3.5 Global and point-wise congruency assessment

Statistical hypothesis testing is employed to investigate whether the estimated inter-epoch coordinate differences are consistent with the adopted null hypothesis of coordinate congruency.

**Global congruency test**

The global test evaluates the displacement behaviour of the complete monitoring network through the quadratic form:

The test considers 18 displacement components corresponding to the nine monitoring stations, with 18 degrees of freedom.

**Point-wise congruency test**

Individual monitoring stations are subsequently evaluated using their respective two-dimensional displacement vectors and corresponding displacement covariance submatrices.

Each point-wise test is evaluated with two degrees of freedom.

Both assessments employ a significance level of:

alpha=0.05

The resulting test statistics are evaluated against their respective chi-square critical values, with corresponding p-values also computed.

The combined testing framework enables differentiation between network-wide statistical behaviour and station-specific displacement responses.

## 4. Principal Computational Outputs

The investigation generates numerical, statistical and graphical outputs for each observation epoch and temporal comparison.

### Epoch adjustment outputs

- Adjusted station coordinates.
- Coordinate corrections.
- Observation residuals.
- Direction and distance residuals.
- Cofactor matrices.
- Covariance matrices.
- Coordinate standard deviations.
- 95% confidence error ellipses.
- Statistical adjustment results.

### Inter-epoch analysis outputs

- Coordinate displacement components.
- Resultant horizontal displacement magnitudes.
- Displacement covariance matrices.
- Global congruency test results.
- Point-wise congruency test results.
- Statistical comparison plots.
- Displacement vector visualisations.

These outputs collectively provide the computational evidence supporting the interpretation of coordinate behaviour across the observation epochs.

## 5. Interpretation and Scope of Findings

The investigation considers both the statistical response of individual monitoring stations and the overall geometrical behaviour of the adjusted network.

Point 7 was identified through the modelling and point-wise statistical assessment as warranting further investigation. This identification represents a station-specific finding requiring closer examination of its coordinate behaviour across the observation epochs.

It does not, by itself, establish that the station is an outlier or that the entire geodetic network has been compromised.

The overall network geometry is interpreted within the scope of the adjustment and congruency results, recognising that individual statistically significant displacement responses and broader network stability are distinct aspects of geodetic assessment.

## 6. Computational Technologies

| Technology | Application |
|---|---|
| Python | Computational implementation |
| NumPy | Numerical linear algebra and matrix operations |
| Pandas | Observation and coordinate data management |
| SciPy | Statistical distributions and hypothesis testing |
| Matplotlib | Geodetic and statistical visualisation |
| OpenPyXL | Excel workbook generation and management |

## 7. Repository Structure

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

## 8. Research Scope and Limitations

The computational investigation is confined to two-dimensional geodetic network adjustment, coordinate displacement estimation, stochastic uncertainty propagation and statistical congruency assessment.

The adopted datum definition, observation precision specifications and independence assumption between epoch-specific coordinate solutions constitute important elements of the computational model.

The investigation does not extend to robust outlier detection, advanced reliability analysis or three-dimensional deformation modelling. These constitute potential areas for subsequent research.

Consequently, the interpretation of the results remains within the mathematical and statistical scope of the adopted adjustment and testing procedures.

## 9. Research Significance

This project demonstrates the application of computational geodesy to multi-epoch control network assessment.

By integrating constrained least-squares estimation, stochastic modelling, covariance propagation and chi-square congruency testing, it establishes a systematic framework for examining coordinate displacement and the geometrical behaviour of a two-dimensional geodetic network.

The work also illustrates the importance of combining network-wide statistical assessment with point-wise evaluation when interpreting the temporal behaviour of geodetic control stations.

---

**Project:** Computational Analysis of Displacements for Monitoring Deformation in a Two-Dimensional Geodetic Network  
**Discipline:** Geodesy and Engineering Surveying  
**Computational Environment:** Python  
**Analysis Framework:** Constrained Two-Dimensional Least-Squares Adjustment and Multi-Epoch Congruency Assessment

## Project Documentation

The complete technical report presents the theoretical formulation, constrained least-squares adjustment, stochastic modelling, inter-epoch displacement estimation, and statistical congruency assessment.

[Read the Full Technical Report (PDF)](Documentation/Computational_Analysis_of_Displacements_2D_Geodetic_Network.pdf)
