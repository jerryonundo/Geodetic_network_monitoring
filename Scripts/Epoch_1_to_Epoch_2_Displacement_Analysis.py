Python 3.15.2 (tags/v3.15.2:5e58eaa, Oct 25 2026, 17:27:03) [MSC v.1951 64 bit (AMD64)] on win32
Enter "help" below or click "Help" above for more information.

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from matplotlib.lines import Line2D
from scipy.stats import chi2

# ============================================================
# 1. PROJECT DIRECTORIES
# ============================================================

PROJECT_DIR = (
    r"C:\Users\cw_21\OneDrive\Desktop"
    r"\Projects\GEODESY\Deformation"
)

EPOCH_1_FILE = os.path.join(
    PROJECT_DIR,
    "Outputs",
    "Epoch_1",
    "Epoch_1_Adjustment_Results.xlsx"
)

EPOCH_2_FILE = os.path.join(
    PROJECT_DIR,
    "Outputs",
    "Epoch_2",
    "Epoch_2_Adjustment_Results.xlsx"
)

OUTPUT_DIR = os.path.join(
    PROJECT_DIR,
    "Outputs",
    "Displacement_Epoch_1_to_Epoch_2"
)

os.makedirs(OUTPUT_DIR, exist_ok=True)

# ============================================================
# 2. ANALYSIS PARAMETERS
# ============================================================

FIXED_POINTS = [1, 4, 11]
ALPHA = 0.05
SCALE_FACTOR = 200

# ============================================================
# 3. CHECK INPUT WORKBOOKS
# ============================================================

for file_path in [EPOCH_1_FILE, EPOCH_2_FILE]:

    if not os.path.isfile(file_path):
        raise FileNotFoundError(
            f"Workbook not found:\n{file_path}"
        )

# ============================================================
# 4. READ ADJUSTED COORDINATES
# ============================================================

def read_coordinates(file_path):

    df = pd.read_excel(
        file_path,
        sheet_name="Adjusted_Coordinates"
    )

    df.columns = [
        str(col).strip() for col in df.columns
    ]

    def find_column(aliases):

        for alias in aliases:
            for col in df.columns:
                if str(col).strip().lower() == alias.lower():
                    return col

        raise ValueError(
            f"Could not identify column from {aliases}. "
            f"Available columns: {list(df.columns)}"
        )

    point_col = find_column([
        "Point", "Point_ID", "Station",
        "Point Number"
    ])

    x_col = find_column([
        "X", "X_adjusted", "X_adj",
        "Adjusted_X", "Easting"
    ])

    y_col = find_column([
        "Y", "Y_adjusted", "Y_adj",
        "Adjusted_Y", "Northing"
    ])

    result = df[
        [point_col, x_col, y_col]
    ].copy()

    result.columns = ["Point", "X", "Y"]

    for col in ["Point", "X", "Y"]:
        result[col] = pd.to_numeric(
            result[col], errors="raise"
        )

    if result.isna().any().any():
        raise ValueError(
            f"Missing coordinate values in {file_path}"
        )

    if result["Point"].duplicated().any():
        raise ValueError(
            f"Duplicate point identifiers in {file_path}"
        )

    return result.sort_values(
        "Point"
    ).reset_index(drop=True)


# ============================================================
# 5. READ COVARIANCE MATRIX
# ============================================================

def read_covariance(file_path):

    raw = pd.read_excel(
        file_path,
        sheet_name="Covariance_Matrix",
        header=None
    )

    print(
        f"\nRaw covariance worksheet dimensions "
        f"({os.path.basename(file_path)}): {raw.shape}"
    )

    candidates = [
        raw.iloc[1:, :],
        raw.iloc[1:, 1:],
        raw
    ]

    covariance = None

    for candidate in candidates:

        numeric = candidate.apply(
            pd.to_numeric,
            errors="coerce"
        )

        numeric = numeric.dropna(
            axis=0, how="all"
        )

        numeric = numeric.dropna(
            axis=1, how="all"
        )

        if (
            numeric.shape[0] == numeric.shape[1]
            and numeric.shape[0] > 0
            and numeric.notna().all().all()
        ):

            covariance = numeric.to_numpy(
                dtype=float
            )

            break

    if covariance is None:

        raise ValueError(
            "Could not extract a complete square "
            "numeric covariance matrix.\n"
            f"Raw worksheet dimensions: {raw.shape}\n"
            "Inspect the Covariance_Matrix worksheet."
        )

    if not np.isfinite(covariance).all():

        raise ValueError(
            "Covariance matrix contains non-finite values."
        )

    print(
        "Extracted covariance dimensions:",
        covariance.shape
    )

    return covariance


# ============================================================
# 6. LOAD EPOCH RESULTS
# ============================================================

print("\nREADING ADJUSTMENT RESULTS")

ref_df = read_coordinates(EPOCH_1_FILE)
new_df = read_coordinates(EPOCH_2_FILE)

cov_ref = read_covariance(EPOCH_1_FILE)
cov_new = read_covariance(EPOCH_2_FILE)

print("\nEpoch 1 coordinates:", ref_df.shape)
print("Epoch 2 coordinates:", new_df.shape)

print("Epoch 1 covariance:", cov_ref.shape)
print("Epoch 2 covariance:", cov_new.shape)

# ============================================================
# 7. MERGE COORDINATES
# ============================================================

if set(ref_df["Point"]) != set(new_df["Point"]):

    raise ValueError(
        "Epoch 1 and Epoch 2 point identifiers "
        "do not match."
    )

merged = pd.merge(
    ref_df,
    new_df,
    on="Point",
    suffixes=("_ref", "_new")
)

merged = merged.sort_values(
    "Point"
).reset_index(drop=True)

unique_points = merged["Point"].tolist()

print("\nNUMBER OF NETWORK POINTS:", len(unique_points))

non_fixed_points = [
    pt for pt in unique_points
    if pt not in FIXED_POINTS
]

print(
    "MONITORING POINTS:",
    non_fixed_points
)

# ============================================================
# 8. COMPUTE DISPLACEMENTS
# ============================================================

merged["dX"] = (
    merged["X_new"] - merged["X_ref"]
)

merged["dY"] = (
    merged["Y_new"] - merged["Y_ref"]
)

merged["2D_Displacement"] = np.sqrt(
    merged["dX"]**2 + merged["dY"]**2
)

print("\nDISPLACEMENT RESULTS")

print(
    merged[
        ["Point", "dX", "dY", "2D_Displacement"]
    ].to_string(index=False)
)

merged.to_csv(
    os.path.join(
        OUTPUT_DIR,
        "displacement_results.csv"
    ),
    index=False
)

# ============================================================
# 9. VALIDATE COVARIANCE DIMENSIONS
# ============================================================

number_of_unknowns = 2 * len(non_fixed_points)

expected_shape = (
    number_of_unknowns,
    number_of_unknowns
)

if cov_ref.shape != expected_shape:

    raise ValueError(
        f"Epoch 1 covariance dimensions: {cov_ref.shape}. "
        f"Expected: {expected_shape}."
    )

if cov_new.shape != expected_shape:

    raise ValueError(
        f"Epoch 2 covariance dimensions: {cov_new.shape}. "
        f"Expected: {expected_shape}."
    )

# ============================================================
# 10. DISPLACEMENT COVARIANCE MATRIX
# ============================================================

# Assumption: the two epoch coordinate estimates
# are statistically independent.

Cov_d = cov_ref + cov_new

# ============================================================
# 11. FORM DISPLACEMENT VECTOR
# ============================================================

d = []

for pt in non_fixed_points:

    row = merged.loc[
        merged["Point"] == pt
    ].iloc[0]

    d.extend([
        row["dX"],
        row["dY"]
    ])

d = np.asarray(
    d, dtype=float
).reshape(-1, 1)

# ============================================================
# 12. GLOBAL CONGRUENCY TEST
# ============================================================

T_global = float(
    (d.T @ np.linalg.solve(Cov_d, d))[0, 0]
)

df_global = len(d)

p_value_global = chi2.sf(
    T_global,
    df_global
)

critical_value_global = chi2.ppf(
    1 - ALPHA,
    df_global
)

global_result = (
    "Congruent"
    if T_global <= critical_value_global
    else "Non Congruent"
)

print("\n========================================")
print("GLOBAL CONGRUENCY TEST")
print("EPOCH 1 TO EPOCH 2")
print("========================================")

print(f"Test Statistic: {T_global:.6f}")
print(f"Degrees of Freedom: {df_global}")
print(f"Critical Value: {critical_value_global:.6f}")
print(f"P-value: {p_value_global:.8f}")
print(f"Result: {global_result}")

# ============================================================
# 13. POINT-WISE CONGRUENCY TEST
# ============================================================

point_results = []

critical_value_point = chi2.ppf(
    1 - ALPHA, 2
)

for i, pt in enumerate(non_fixed_points):

    d_i = d[2*i:2*i+2]

    cov_d_i = Cov_d[
        2*i:2*i+2,
        2*i:2*i+2
    ]

    T_i = float(
        (d_i.T @ np.linalg.solve(
            cov_d_i, d_i
        ))[0, 0]
    )

    p_value_i = chi2.sf(T_i, 2)

    displacement = float(
        np.sqrt(
            d_i[0, 0]**2 + d_i[1, 0]**2
        )
    )

    significant = (
        T_i > critical_value_point
    )

    point_results.append({

        "Point": pt,

        "dX": float(d_i[0, 0]),

        "dY": float(d_i[1, 0]),

        "2D_Displacement": displacement,

        "Test_Statistic": T_i,

        "P_value": p_value_i,

        "Critical_Value": critical_value_point,

        "Significant": significant
    })

    print(f"\n--- POINT {pt} ---")

    print(f"dX: {d_i[0, 0]:.6f} m")
    print(f"dY: {d_i[1, 0]:.6f} m")
    print(f"2D Displacement: {displacement:.6f} m")
    print(f"Test Statistic: {T_i:.6f}")
    print(f"Critical Value: {critical_value_point:.6f}")
    print(f"P-value: {p_value_i:.8f}")

    print(
        "Result:",
        "Significant"
        if significant
        else "Not Significant"
    )

results_df = pd.DataFrame(point_results)

print("\n========================================")
print("POINT-WISE CONGRUENCY RESULTS")
print("========================================")

print(results_df.to_string(index=False))

# ============================================================
# 14. EXPORT RESULTS TO EXCEL
# ============================================================

global_df = pd.DataFrame([{

    "Test_Statistic": T_global,

    "Degrees_of_Freedom": df_global,

    "Critical_Value": critical_value_global,

    "P_value": p_value_global,

    "Significance_Level": ALPHA,

    "Result": global_result

}])

covariance_labels = [
    f"P{pt}_{axis}"
    for pt in non_fixed_points
    for axis in ["X", "Y"]
]

covariance_df = pd.DataFrame(
    Cov_d,
    index=covariance_labels,
    columns=covariance_labels
)

workbook_path = os.path.join(
    OUTPUT_DIR,
    "congruency_test_results.xlsx"
)

with pd.ExcelWriter(
    workbook_path,
    engine="openpyxl"
) as writer:

    results_df.to_excel(
        writer,
        sheet_name="Point_Wise_Tests",
        index=False
    )

    global_df.to_excel(
        writer,
        sheet_name="Global_Test",
        index=False
    )

    covariance_df.to_excel(
        writer,
        sheet_name="Displacement_Covariance"
    )

# ============================================================
# 15. GRAPH 1: POINT-WISE CONGRUENCY
# ============================================================

fig, ax = plt.subplots(
    figsize=(11, 7)
)

x = np.arange(len(results_df))
width = 0.35

ax.bar(
    x - width/2,
    results_df["Test_Statistic"],
    width,
    label="Test Statistic"
)

ax.bar(
    x + width/2,
    results_df["P_value"],
    width,
    label="P-value"
)

ax.axhline(
    y=critical_value_point,
    color="red",
    linestyle="--",
    linewidth=1.8,
    label=(
        f"Point-wise Critical Value = "
        f"{critical_value_point:.3f}"
    )
)

ax.set_xlabel("Monitoring Points")
ax.set_ylabel("Value")

ax.set_xticks(x)

ax.set_xticklabels(
    [f"Point {pt}" for pt in results_df["Point"]],
    rotation=45
)

ax.set_title(
    "Point-Wise Congruency Test: Epoch 1 to Epoch 2"
)

ax.legend()

ax.grid(
    True,
    axis="y",
    linestyle="--",
    alpha=0.6
)

plt.tight_layout()

plt.savefig(
    os.path.join(
        OUTPUT_DIR,
        "congruency_bar.png"
    ),
    dpi=300,
    bbox_inches="tight"
)

plt.show()

# ============================================================
# 16. GRAPH 2: DISPLACEMENT VECTORS
# ============================================================

fig, ax = plt.subplots(
    figsize=(12, 10)
)

for _, row in merged.iterrows():

    pt = row["Point"]

    x_ref = row["X_ref"]
    y_ref = row["Y_ref"]

    if pt in FIXED_POINTS:

        ax.scatter(
            x_ref,
            y_ref,
            marker="s",
            s=100,
            facecolors="none",
            edgecolors="black",
            linewidths=1.8,
            zorder=3
        )

        ax.annotate(
            f"P{int(pt)}",
            (x_ref, y_ref),
            xytext=(5, 5),
            textcoords="offset points",
            fontsize=9
        )

    else:

        point_result = results_df.loc[
            results_df["Point"] == pt
        ].iloc[0]

        is_significant = bool(
            point_result["Significant"]
        )

        vector_color = (
            "red" if is_significant else "blue"
        )

        dx_plot = row["dX"] * SCALE_FACTOR
        dy_plot = row["dY"] * SCALE_FACTOR

        ax.scatter(
            x_ref,
            y_ref,
            color="black",
            s=25,
            zorder=3
        )

        ax.annotate(
            "",
            xy=(
                x_ref + dx_plot,
                y_ref + dy_plot
            ),
            xytext=(
                x_ref,
                y_ref
            ),
            arrowprops=dict(
                arrowstyle="->",
                color=vector_color,
                linewidth=1.8,
                mutation_scale=12
            )
        )

        ax.annotate(
            f"P{int(pt)}",
            (x_ref, y_ref),
            xytext=(5, 5),
            textcoords="offset points",
            fontsize=9
        )

legend_elements = [

    Line2D(
        [0], [0],
        color="red",
        lw=2,
        label="Significant Displacement"
    ),

    Line2D(
        [0], [0],
        color="blue",
        lw=2,
        label="Non-significant Displacement"
    ),

    Line2D(
        [0], [0],
        marker="s",
        color="black",
        markerfacecolor="none",
        linestyle="None",
        markersize=9,
        label="Fixed Datum Point"
    )

]

ax.legend(handles=legend_elements)

ax.set_title(
    "Displacement Vectors: Epoch 1 to Epoch 2 "
    f"(Scale Factor ×{SCALE_FACTOR})"
)

ax.set_xlabel("X Coordinate (m)")
ax.set_ylabel("Y Coordinate (m)")

ax.grid(
    True,
    linestyle="--",
    alpha=0.6
)

ax.set_aspect(
    "equal",
    adjustable="datalim"
)

plt.tight_layout()

plt.savefig(
    os.path.join(
        OUTPUT_DIR,
        "displacement_vectors.png"
    ),
    dpi=300,
    bbox_inches="tight"
)

... plt.show()
... 
... # ============================================================
... # 17. FINAL SUMMARY
... # ============================================================
... 
... print("\n========================================")
... print("EPOCH 1 TO EPOCH 2 ANALYSIS COMPLETED")
... print("========================================")
... 
... print("Global Congruency:", global_result)
... 
... print(
...     "Significant Monitoring Points:",
...     results_df.loc[
...         results_df["Significant"],
...         "Point"
...     ].tolist()
... )
... 
... print("\nGENERATED OUTPUTS")
... 
... for filename in [
... 
...     "displacement_results.csv",
... 
...     "congruency_test_results.xlsx",
... 
...     "congruency_bar.png",
... 
...     "displacement_vectors.png"
... 
... ]:
... 
...     print(
...         os.path.join(OUTPUT_DIR, filename)
...     )
... 
... print("\nANALYSIS COMPLETED SUCCESSFULLY.")
