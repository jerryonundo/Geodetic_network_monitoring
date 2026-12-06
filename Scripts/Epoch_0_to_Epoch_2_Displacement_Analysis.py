Python 3.15.2 (tags/v3.15.2:5e58eaa, Oct 25 2026, 17:27:03) [MSC v.1951 64 bit (AMD64)] on win32
Enter "help" below or click "Help" above for more information.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from pathlib import Path
from scipy.stats import chi2


# ============================================================
# 1. PROJECT DIRECTORIES
# ============================================================

PROJECT_DIR = Path(
    r"C:\Users\cw_21\OneDrive\Desktop\Projects\GEODESY\Deformation"
)

EPOCH_0_FILE = (
    PROJECT_DIR / "Outputs" / "Epoch_0"
    / "Epoch_0_Adjustment_Results.xlsx"
)

EPOCH_2_FILE = (
    PROJECT_DIR / "Outputs" / "Epoch_2"
    / "Epoch_2_Adjustment_Results.xlsx"
)

OUTPUT_DIR = (
    PROJECT_DIR / "Outputs"
    / "Displacement_Epoch_0_to_Epoch_2"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_EXCEL = (
    OUTPUT_DIR / "Displacement_Epoch_0_to_Epoch_2.xlsx"
)

OUTPUT_CSV = (
    OUTPUT_DIR / "displacement_results.csv"
)

OUTPUT_TEST_PLOT = (
    OUTPUT_DIR / "pointwise_congruency_epoch_0_to_2.png"
)

OUTPUT_VECTOR_PLOT = (
    OUTPUT_DIR / "displacement_vectors_epoch_0_to_2.png"
)


# ============================================================
# 2. ANALYSIS SETTINGS
# ============================================================

FIXED_POINTS = [1, 4, 11]

ALPHA = 0.05

VECTOR_SCALE = 200

CHI2_CRITICAL_POINT = chi2.ppf(
    1 - ALPHA, 2
)


# ============================================================
# 3. VERIFY INPUT WORKBOOKS
# ============================================================

for file in [EPOCH_0_FILE, EPOCH_2_FILE]:

    if not file.exists():

        raise FileNotFoundError(
            f"Required adjustment workbook not found:\n{file}"
        )

print("\nEpoch 0 and Epoch 2 workbooks located successfully.")


# ============================================================
# 4. READ ADJUSTED COORDINATES
# ============================================================

def read_coordinates(file_path):

    df = pd.read_excel(
        file_path,
        sheet_name="Adjusted_Coordinates"
    )

    # Standardise column names for matching.
    original_columns = list(df.columns)

    column_lookup = {
        str(col).strip().lower().replace(" ", "").replace("-", "_"): col
        for col in original_columns
    }

    def find_column(candidates):

        for candidate in candidates:

            key = (
                candidate.lower()
                .replace(" ", "")
                .replace("-", "_")
            )

            if key in column_lookup:

                return column_lookup[key]

        return None

    point_col = find_column([
        "Point",
        "Point_ID",
        "Station",
        "Station_ID"
    ])

    if point_col is None:

        raise ValueError(
            f"Could not identify point-number column in "
            f"{file_path.name}. Available columns: "
            f"{original_columns}"
        )

    # Adjusted-coordinate column alternatives.
    x_col = find_column([
        "X_ref",
        "X_adjusted",
        "Adjusted_X",
        "X_adj",
        "X_Adjust",
        "X_final",
        "Final_X",
        "X_estimated",
        "Estimated_X"
    ])

    y_col = find_column([
        "Y_ref",
        "Y_adjusted",
        "Adjusted_Y",
        "Y_adj",
        "Y_Adjust",
        "Y_final",
        "Final_Y",
        "Y_estimated",
        "Estimated_Y"
    ])

    # If adjusted coordinates are stored as X/Y alongside
    # coordinate corrections, reconstruct adjusted coordinates.
    if x_col is None or y_col is None:

        base_x = find_column(["X"])
        base_y = find_column(["Y"])

        correction_x = find_column([
            "dX_m",
            "dX",
            "Delta_X",
            "Correction_X"
        ])

        correction_y = find_column([
            "dY_m",
            "dY",
            "Delta_Y",
            "Correction_Y"
        ])

        if (
            base_x is not None
            and base_y is not None
            and correction_x is not None
            and correction_y is not None
        ):

            df["__adjusted_X"] = (
                pd.to_numeric(df[base_x], errors="raise")
                + pd.to_numeric(df[correction_x], errors="raise")
            )

            df["__adjusted_Y"] = (
                pd.to_numeric(df[base_y], errors="raise")
                + pd.to_numeric(df[correction_y], errors="raise")
            )

            x_col = "__adjusted_X"
            y_col = "__adjusted_Y"

    # Final fallback: X and Y are used only when no explicit
    # adjusted-coordinate fields or corrections are available.
    if x_col is None or y_col is None:

        base_x = find_column(["X"])
        base_y = find_column(["Y"])

        if base_x is not None and base_y is not None:

            x_col = base_x
            y_col = base_y

            print(
                f"\nWARNING: {file_path.name} contains no "
                "recognised adjusted-coordinate fields or "
                "coordinate corrections. Using X and Y."
            )

        else:

            raise ValueError(
                f"Could not identify coordinate columns in "
                f"{file_path.name}.\n"
                f"Available columns: {original_columns}"
            )

    result = pd.DataFrame({

        "Point": pd.to_numeric(
            df[point_col],
            errors="raise"
        ),

        "X_ref": pd.to_numeric(
            df[x_col],
            errors="raise"
        ),

        "Y_ref": pd.to_numeric(
            df[y_col],
            errors="raise"
        )
    })

    if result["Point"].duplicated().any():

        raise ValueError(
            f"Duplicate point identifiers in {file_path.name}."
        )

    if not np.isfinite(
        result[["X_ref", "Y_ref"]].to_numpy()
    ).all():

        raise ValueError(
            f"Non-finite coordinates in {file_path.name}."
        )

    result = result.sort_values(
        "Point"
    ).reset_index(drop=True)

    print(
        f"\n{file_path.name}: "
        f"coordinate columns identified as "
        f"{x_col} and {y_col}"
    )

    return result


# ============================================================
# 5. READ COVARIANCE MATRICES
# ============================================================

def read_covariance(file_path):

    raw = pd.read_excel(
        file_path,
        sheet_name="Covariance_Matrix",
        header=None
    )

    # Try possible header/index arrangements.
    candidates = [
        raw.iloc[1:, :],
        raw.iloc[1:, 1:],
        raw.iloc[:, 1:],
        raw
    ]

    covariance = None

    for candidate in candidates:

        numeric = candidate.apply(
            pd.to_numeric,
            errors="coerce"
        )

        numeric = numeric.dropna(
            axis=0,
            how="all"
        )

        numeric = numeric.dropna(
            axis=1,
            how="all"
        )

        if (
            numeric.shape == (18, 18)
            and numeric.notna().all().all()
        ):

            covariance = numeric.to_numpy(
                dtype=float
            )

            break

    if covariance is None:

        raise ValueError(
            f"Could not extract an 18 x 18 covariance "
            f"matrix from {file_path.name}.\n"
            f"Raw worksheet dimensions: {raw.shape}"
        )

    if not np.isfinite(covariance).all():

        raise ValueError(
            f"Non-finite covariance values in {file_path.name}."
        )

    if not np.allclose(
        covariance,
        covariance.T,
        rtol=1e-7,
        atol=1e-10
    ):

        raise ValueError(
            f"Covariance matrix in {file_path.name} "
            "is not symmetric."
        )

    return covariance


# ============================================================
# 6. LOAD EPOCH DATA
# ============================================================

epoch_0 = read_coordinates(EPOCH_0_FILE)

epoch_2 = read_coordinates(EPOCH_2_FILE)

cov_0 = read_covariance(EPOCH_0_FILE)

cov_2 = read_covariance(EPOCH_2_FILE)

points_0 = epoch_0["Point"].tolist()

points_2 = epoch_2["Point"].tolist()

if points_0 != points_2:

    raise ValueError(
        "Epoch 0 and Epoch 2 contain different point identifiers."
    )

if len(points_0) != 12:

    raise ValueError(
        f"Expected 12 network points, found {len(points_0)}."
    )

for pt in FIXED_POINTS:

    if pt not in points_0:

        raise ValueError(
            f"Fixed datum point {pt} is missing."
        )

monitoring_points = [
    pt for pt in points_0
    if pt not in FIXED_POINTS
]

if len(monitoring_points) != 9:

    raise ValueError(
        f"Expected 9 monitoring points, "
        f"found {len(monitoring_points)}."
    )

if cov_0.shape != (18, 18):

    raise ValueError(
        "Epoch 0 covariance dimension is incorrect."
    )

if cov_2.shape != (18, 18):

    raise ValueError(
        "Epoch 2 covariance dimension is incorrect."
    )

print("\nInput data successfully loaded.")

print("Network points:", len(points_0))

print("Fixed datum points:", FIXED_POINTS)

print("Monitoring points:", monitoring_points)

print("Epoch 0 covariance dimensions:", cov_0.shape)

print("Epoch 2 covariance dimensions:", cov_2.shape)


# ============================================================
# 7. MERGE EPOCH COORDINATES
# ============================================================

merged = pd.merge(
    epoch_0,
    epoch_2,
    on="Point",
    suffixes=("_epoch0", "_epoch2"),
    validate="one_to_one"
)

merged = merged.rename(
    columns={
        "X_ref_epoch0": "X_epoch0",
        "Y_ref_epoch0": "Y_epoch0",
        "X_ref_epoch2": "X_epoch2",
        "Y_ref_epoch2": "Y_epoch2"
    }
)


# ============================================================
# 8. CALCULATE DISPLACEMENTS
# ============================================================

merged["dX_m"] = (
    merged["X_epoch2"] - merged["X_epoch0"]
)

merged["dY_m"] = (
    merged["Y_epoch2"] - merged["Y_epoch0"]
)

merged["2D_Displacement_m"] = np.sqrt(
    merged["dX_m"]**2
    + merged["dY_m"]**2
)

merged["Point_Type"] = np.where(
    merged["Point"].isin(FIXED_POINTS),
    "Fixed Datum",
    "Monitoring Point"
)

print("\nDisplacement calculations completed.")

print(
    merged[
        [
            "Point",
            "dX_m",
            "dY_m",
            "2D_Displacement_m"
        ]
    ].to_string(index=False)
)


# ============================================================
# 9. DISPLACEMENT COVARIANCE MATRIX
# ============================================================

# Assumption: epoch coordinate estimates are independent.

Cov_d = cov_0 + cov_2

Cov_d = (Cov_d + Cov_d.T) / 2

if not np.isfinite(Cov_d).all():

    raise ValueError(
        "Non-finite values in displacement covariance matrix."
    )

eigenvalues = np.linalg.eigvalsh(Cov_d)

if np.any(eigenvalues <= 0):

    raise ValueError(
        "Displacement covariance matrix is not positive definite."
    )

print(
    "\nDisplacement covariance matrix dimensions:",
    Cov_d.shape
)


# ============================================================
# 10. FORM MONITORING DISPLACEMENT VECTOR
# ============================================================

displacement_vector = []

for pt in monitoring_points:

    row = merged.loc[
        merged["Point"] == pt
    ].iloc[0]

    displacement_vector.extend([
        row["dX_m"],
        row["dY_m"]
    ])

d = np.asarray(
    displacement_vector,
    dtype=float
).reshape(-1, 1)

if d.shape != (18, 1):

    raise ValueError(
        f"Expected displacement vector (18, 1), got {d.shape}."
    )


# ============================================================
# 11. GLOBAL CONGRUENCY TEST
# ============================================================

global_statistic = float(
    (d.T @ np.linalg.solve(Cov_d, d))[0, 0]
)

global_df = len(d)

global_critical = chi2.ppf(
    1 - ALPHA,
    global_df
)

global_p_value = chi2.sf(
    global_statistic,
    global_df
)

global_result = (
    "CONGRUENT"
    if global_statistic <= global_critical
    else "NON-CONGRUENT"
)

print("\n" + "=" * 55)

print("GLOBAL CONGRUENCY TEST: EPOCH 0 TO EPOCH 2")

print("=" * 55)

print("Significance level:", ALPHA)

print("Degrees of freedom:", global_df)

print("Test statistic:", global_statistic)

print("Critical value:", global_critical)

print("P-value:", global_p_value)

print("Result:", global_result)


# ============================================================
# 12. POINT-WISE CONGRUENCY TEST
# ============================================================

pointwise_results = []

for i, pt in enumerate(monitoring_points):

    row = merged.loc[
        merged["Point"] == pt
    ].iloc[0]

    dx = row["dX_m"]

    dy = row["dY_m"]

    displacement = np.array(
        [[dx], [dy]],
        dtype=float
    )

    start = 2 * i

    end = start + 2

    cov_point = Cov_d[
        start:end,
        start:end
    ]

    statistic = float(
        (
            displacement.T
            @ np.linalg.solve(
                cov_point,
                displacement
            )
        )[0, 0]
    )

    p_value = chi2.sf(
        statistic,
        2
    )

    critical_value = chi2.ppf(
        1 - ALPHA,
        2
    )

    significant = (
        statistic > critical_value
    )

    pointwise_results.append({

        "Point": pt,

        "dX_m": dx,

        "dY_m": dy,

        "2D_Displacement_m": np.sqrt(
            dx**2 + dy**2
        ),

        "Test_Statistic": statistic,

        "P_value": p_value,

        "Critical_Value": critical_value,

        "Significant": significant,

        "Decision": (
            "SIGNIFICANT"
            if significant
            else "NOT SIGNIFICANT"
        )
    })


pointwise_df = pd.DataFrame(
    pointwise_results
)

print("\n" + "=" * 55)

print("POINT-WISE CONGRUENCY TEST")

print("=" * 55)

print(
    pointwise_df.to_string(index=False)
)


# ============================================================
# 13. ADD SIGNIFICANCE TO DISPLACEMENT RESULTS
# ============================================================

significance_lookup = pointwise_df[
    [
        "Point",
        "Test_Statistic",
        "P_value",
        "Significant",
        "Decision"
    ]
]

displacement_results = merged.merge(
    significance_lookup,
    on="Point",
    how="left"
)

displacement_results["Decision"] = (
    displacement_results["Decision"].fillna(
        "FIXED DATUM"
    )
)

displacement_results["Significant"] = (
    displacement_results["Significant"]
    .fillna(False)
    .astype(bool)
)


# ============================================================
# 14. GLOBAL TEST RESULTS TABLE
# ============================================================

global_df_table = pd.DataFrame({

    "Parameter": [

        "Reference Epoch",

        "Comparison Epoch",

        "Significance Level",

        "Number of Monitoring Points",

        "Degrees of Freedom",

        "Global Test Statistic",

        "Critical Value",

        "P-value",

        "Global Congruency Decision"
    ],

    "Value": [

        "Epoch 0",

        "Epoch 2",

        ALPHA,

        len(monitoring_points),

        global_df,

        global_statistic,

        global_critical,

        global_p_value,

        global_result
    ]
})


# ============================================================
# 15. POINT-WISE CONGRUENCY PLOT
# ============================================================

fig, ax = plt.subplots(figsize=(11, 7))

x_positions = np.arange(
    len(pointwise_df)
)

bar_colors = [
    "red" if significant else "steelblue"
    for significant in pointwise_df["Significant"]
]

ax.bar(
    x_positions,
    pointwise_df["Test_Statistic"],
    color=bar_colors,
    width=0.65
)

ax.axhline(
    y=CHI2_CRITICAL_POINT,
    color="red",
    linestyle="--",
    linewidth=1.5,
    label=f"Critical value = {CHI2_CRITICAL_POINT:.3f}"
)

ax.set_xticks(x_positions)

ax.set_xticklabels(
    [f"Point {pt}" for pt in monitoring_points],
    rotation=35,
    ha="right"
)

ax.set_title(
    "Point-Wise Congruency Test: Epoch 0 to Epoch 2"
)

ax.set_xlabel("Monitoring Points")

ax.set_ylabel("Test Statistic")

ax.grid(
    axis="y",
    linestyle="--",
    alpha=0.5
)

ax.legend()

plt.tight_layout()

fig.savefig(
    OUTPUT_TEST_PLOT,
    dpi=300,
    bbox_inches="tight"
)

print("\nPoint-wise congruency plot saved:")
print(OUTPUT_TEST_PLOT)


# ============================================================
# 16. DISPLACEMENT VECTOR PLOT
# ============================================================

fig, ax = plt.subplots(figsize=(12, 9))

for _, row in displacement_results.iterrows():

    x = row["X_epoch0"]

    y = row["Y_epoch0"]

    dx = row["dX_m"]

    dy = row["dY_m"]

    point = row["Point"]

    if point in FIXED_POINTS:

        ax.scatter(
            x,
            y,
            marker="s",
            s=90,
            facecolors="none",
            edgecolors="black",
            linewidths=1.8,
            zorder=4
        )

        ax.text(
            x + 0.3,
            y + 0.3,
            f"P{int(point)}",
            fontsize=9,
            color="black"
        )

    else:

        color = (
            "red"
            if row["Significant"]
            else "blue"
        )

        ax.scatter(
            x,
            y,
            color=color,
            s=35,
            zorder=4
        )

        ax.annotate(
            "",
            xy=(
                x + dx * VECTOR_SCALE,
                y + dy * VECTOR_SCALE
            ),
            xytext=(x, y),
            arrowprops=dict(
                arrowstyle="->",
                color=color,
                linewidth=1.8
            )
        )

        ax.text(
            x + 0.3,
            y + 0.3,
            f"P{int(point)}",
            fontsize=9
        )


ax.scatter(
    [],
    [],
    marker="s",
    s=90,
    facecolors="none",
    edgecolors="black",
    label="Fixed datum points"
)

ax.scatter(
    [],
    [],
    color="red",
    label="Significant displacement"
)

ax.scatter(
    [],
    [],
    color="blue",
    label="Non-significant displacement"
)

ax.set_title(
    f"Displacement Vectors: Epoch 0 to Epoch 2 "
    f"(Scaled ×{VECTOR_SCALE})"
)

ax.set_xlabel("X (m)")

ax.set_ylabel("Y (m)")

ax.grid(
    True,
    linestyle="--",
    alpha=0.5
)

ax.axis("equal")

ax.legend()

plt.tight_layout()

fig.savefig(
    OUTPUT_VECTOR_PLOT,
    dpi=300,
    bbox_inches="tight"
)

print("\nDisplacement vector plot saved:")
print(OUTPUT_VECTOR_PLOT)


# ============================================================
# 17. DISPLACEMENT COVARIANCE DOCUMENTATION
# ============================================================

covariance_labels = []

for pt in monitoring_points:

    covariance_labels.extend([
        f"X_P{pt}",
        f"Y_P{pt}"
    ])

covariance_df = pd.DataFrame(
    Cov_d,
    index=covariance_labels,
    columns=covariance_labels
)

covariance_df.index.name = "Coordinate_Component"


# ============================================================
# 18. EXPORT DISPLACEMENT CSV
# ============================================================

displacement_results.to_csv(
    OUTPUT_CSV,
    index=False
)

print("\nDisplacement CSV saved:")
print(OUTPUT_CSV)


# ============================================================
# 19. EXPORT COMPLETE EXCEL WORKBOOK
# ============================================================

print("\nWriting Excel documentation...")

with pd.ExcelWriter(
    OUTPUT_EXCEL,
    engine="openpyxl"
) as writer:

    displacement_results.to_excel(
        writer,
        sheet_name="Displacement_Results",
        index=False
    )

    pointwise_df.to_excel(
        writer,
        sheet_name="Point_Wise_Tests",
        index=False
    )

    global_df_table.to_excel(
        writer,
        sheet_name="Global_Test",
        index=False
    )

    covariance_df.to_excel(
        writer,
        sheet_name="Displacement_Covariance",
        index=True
    )


# ============================================================
# 20. VERIFY OUTPUTS
# ============================================================

required_outputs = [
    OUTPUT_EXCEL,
    OUTPUT_CSV,
    OUTPUT_TEST_PLOT,
    OUTPUT_VECTOR_PLOT
]

for file in required_outputs:

    if not file.exists() or file.stat().st_size == 0:

        raise RuntimeError(
            f"Output was not created successfully:\n{file}"
        )


# ============================================================
... # 21. FINAL REPORT
... # ============================================================
... 
... print("\n" + "=" * 60)
... 
... print("EPOCH 0 TO EPOCH 2 ANALYSIS COMPLETED")
... 
... print("=" * 60)
... 
... print("\nGlobal congruency decision:", global_result)
... 
... print(
...     "Number of significant monitoring points:",
...     int(pointwise_df["Significant"].sum())
... )
... 
... print(
...     "Number of non-significant monitoring points:",
...     int((~pointwise_df["Significant"]).sum())
... )
... 
... print("\nExcel workbook:")
... print(OUTPUT_EXCEL)
... 
... print("\nCSV:")
... print(OUTPUT_CSV)
... 
... print("\nPoint-wise congruency plot:")
... print(OUTPUT_TEST_PLOT)
... 
... print("\nDisplacement vector plot:")
... print(OUTPUT_VECTOR_PLOT)
... 
... print("\nAll outputs saved in:")
... print(OUTPUT_DIR)
... 
... print("\nDisplaying plots...")
... 
... plt.show()
