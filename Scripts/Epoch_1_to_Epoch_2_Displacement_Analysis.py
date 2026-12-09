import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pathlib import Path
from scipy.stats import chi2

# ============================================================
# PROJECT DIRECTORIES
# ============================================================

PROJECT_DIR = Path(
    r"C:\Users\cw_21\OneDrive\Desktop\Projects\GEODESY\Deformation"
)

EPOCH_1_FILE = (
    PROJECT_DIR / "Outputs" / "Epoch_1"
    / "Epoch_1_Adjustment_Results.xlsx"
)
EPOCH_2_FILE = (
    PROJECT_DIR / "Outputs" / "Epoch_2"
    / "Epoch_2_Adjustment_Results.xlsx"
)

OUTPUT_DIR = PROJECT_DIR / "Outputs" / "Displacement_Epoch_1_to_Epoch_2"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_CSV = OUTPUT_DIR / "displacement_results.csv"
OUTPUT_EXCEL = OUTPUT_DIR / "congruency_test_results.xlsx"
OUTPUT_TEST_PLOT = OUTPUT_DIR / "congruency_bar.png"
OUTPUT_VECTOR_PLOT = OUTPUT_DIR / "displacement_vectors.png"

# ============================================================
# ANALYSIS PARAMETERS
# ============================================================

FIXED_POINTS = [1, 4, 11]
ALPHA = 0.05
SCALE_FACTOR = 200

# ============================================================
# READ ADJUSTED COORDINATES
# ============================================================

def read_coordinates(file_path, x_column, y_column):
    df = pd.read_excel(file_path, sheet_name="Adjusted_Coordinates")
    df.columns = df.columns.astype(str).str.strip()

    result = df[["Point", x_column, y_column]].copy()
    result.columns = ["Point", "X", "Y"]
    result = result.apply(pd.to_numeric, errors="raise")

    return result.sort_values("Point").reset_index(drop=True)


def read_covariance(file_path):
    raw = pd.read_excel(
        file_path, sheet_name="Covariance_Matrix", header=None
    )

    # The covariance worksheet contains labels around the numeric matrix.
    for start_row, start_col in ((1, 1), (1, 0), (0, 1), (0, 0)):
        candidate = raw.iloc[start_row:, start_col:].apply(
            pd.to_numeric, errors="coerce"
        ).dropna(axis=0, how="all").dropna(axis=1, how="all")

        if candidate.shape == (18, 18) and candidate.notna().all().all():
            return candidate.to_numpy(dtype=float)

    raise ValueError(
        f"Could not read the 18 x 18 covariance matrix from {file_path.name}."
    )


# ============================================================
# LOAD EPOCH RESULTS
# ============================================================

epoch_1 = read_coordinates(EPOCH_1_FILE, "X_1", "Y_1")
epoch_2 = read_coordinates(EPOCH_2_FILE, "X_2", "Y_2")

cov_1 = read_covariance(EPOCH_1_FILE)
cov_2 = read_covariance(EPOCH_2_FILE)

merged = epoch_1.merge(
    epoch_2, on="Point", suffixes=("_1", "_2"), validate="one_to_one"
).sort_values("Point").reset_index(drop=True)

monitoring_points = [
    point for point in merged["Point"]
    if point not in FIXED_POINTS
]

# ============================================================
# DISPLACEMENT COMPUTATION
# ============================================================

merged["dX"] = merged["X_2"] - merged["X_1"]
merged["dY"] = merged["Y_2"] - merged["Y_1"]
merged["2D_Displacement"] = np.hypot(merged["dX"], merged["dY"])
merged["Point_Type"] = np.where(
    merged["Point"].isin(FIXED_POINTS), "Fixed Datum", "Monitoring Point"
)

merged.to_csv(OUTPUT_CSV, index=False)

# ============================================================
# DISPLACEMENT COVARIANCE
# ============================================================

# Assumption: coordinate estimates from the two epochs are independent.
Cov_d = cov_1 + cov_2

# ============================================================
# FORM MONITORING DISPLACEMENT VECTOR
# ============================================================

displacement = (
    merged.set_index("Point")
    .loc[monitoring_points, ["dX", "dY"]]
    .to_numpy()
    .reshape(-1, 1)
)

# ============================================================
# GLOBAL CONGRUENCY TEST
# ============================================================

global_statistic = float(
    (displacement.T @ np.linalg.solve(Cov_d, displacement))[0, 0]
)
global_df = displacement.shape[0]
global_critical = chi2.ppf(1 - ALPHA, global_df)
global_p_value = chi2.sf(global_statistic, global_df)
global_result = (
    "Congruent"
    if global_statistic <= global_critical
    else "Non Congruent"
)

print("\nGLOBAL CONGRUENCY TEST: EPOCH 1 TO EPOCH 2")
print(f"Significance level: {ALPHA}")
print(f"Degrees of freedom: {global_df}")
print(f"Test statistic: {global_statistic:.6f}")
print(f"Critical value: {global_critical:.6f}")
print(f"P-value: {global_p_value:.8f}")
print(f"Result: {global_result}")

# ============================================================
# POINT-WISE CONGRUENCY TEST
# ============================================================

critical_value_point = chi2.ppf(1 - ALPHA, 2)
point_results = []

for index, point in enumerate(monitoring_points):
    d_i = displacement[2 * index:2 * index + 2]
    cov_i = Cov_d[2 * index:2 * index + 2, 2 * index:2 * index + 2]

    statistic = float((d_i.T @ np.linalg.solve(cov_i, d_i))[0, 0])
    p_value = chi2.sf(statistic, 2)
    magnitude = float(np.linalg.norm(d_i))
    significant = statistic > critical_value_point

    point_results.append({
        "Point": point,
        "dX": float(d_i[0, 0]),
        "dY": float(d_i[1, 0]),
        "2D_Displacement": magnitude,
        "Test_Statistic": statistic,
        "P_value": p_value,
        "Critical_Value": critical_value_point,
        "Significant": significant,
        "Decision": "Significant" if significant else "Not Significant"
    })

pointwise_df = pd.DataFrame(point_results)
print("\nPOINT-WISE CONGRUENCY RESULTS")
print(pointwise_df.to_string(index=False))

# ============================================================
# PREPARE EXPORT TABLES
# ============================================================

global_df = pd.DataFrame([{
    "Reference_Epoch": "Epoch 1",
    "Comparison_Epoch": "Epoch 2",
    "Test_Statistic": global_statistic,
    "Degrees_of_Freedom": global_df,
    "Critical_Value": global_critical,
    "P_value": global_p_value,
    "Significance_Level": ALPHA,
    "Result": global_result
}])

significance = pointwise_df[
    ["Point", "Test_Statistic", "P_value", "Significant", "Decision"]
]
displacement_results = merged.merge(significance, on="Point", how="left")
displacement_results["Decision"] = displacement_results["Decision"].fillna(
    "Fixed Datum"
)
displacement_results["Significant"] = (
    displacement_results["Significant"].fillna(False).astype(bool)
)

covariance_labels = [
    f"P{point}_{axis}"
    for point in monitoring_points
    for axis in ("X", "Y")
]
covariance_df = pd.DataFrame(
    Cov_d, index=covariance_labels, columns=covariance_labels
)
covariance_df.index.name = "Coordinate_Component"

with pd.ExcelWriter(OUTPUT_EXCEL, engine="openpyxl") as writer:
    displacement_results.to_excel(
        writer, sheet_name="Displacement_Results", index=False
    )
    pointwise_df.to_excel(
        writer, sheet_name="Point_Wise_Tests", index=False
    )
    global_df.to_excel(writer, sheet_name="Global_Test", index=False)
    covariance_df.to_excel(
        writer, sheet_name="Displacement_Covariance"
    )

# ============================================================
# POINT-WISE CONGRUENCY PLOT
# ============================================================

fig, ax = plt.subplots(figsize=(11, 7))
positions = np.arange(len(pointwise_df))
colors = [
    "red" if significant else "steelblue"
    for significant in pointwise_df["Significant"]
]

ax.bar(
    positions,
    pointwise_df["Test_Statistic"],
    color=colors,
    width=0.65
)
ax.axhline(
    critical_value_point,
    color="black",
    linestyle="--",
    linewidth=1.5,
    label=f"Critical value = {critical_value_point:.3f}"
)
ax.set_xticks(positions)
ax.set_xticklabels(
    [f"Point {point}" for point in monitoring_points],
    rotation=35,
    ha="right"
)
ax.set_title("Point-Wise Congruency Test: Epoch 1 to Epoch 2")
ax.set_xlabel("Monitoring Points")
ax.set_ylabel("Test Statistic")
ax.grid(axis="y", linestyle="--", alpha=0.5)
ax.legend()
plt.tight_layout()
fig.savefig(OUTPUT_TEST_PLOT, dpi=300, bbox_inches="tight")

# ============================================================
# DISPLACEMENT VECTOR PLOT
# ============================================================

fig, ax = plt.subplots(figsize=(12, 10))

for _, row in displacement_results.iterrows():
    point = row["Point"]
    x, y = row["X_1"], row["Y_1"]

    if point in FIXED_POINTS:
        ax.scatter(
            x, y, marker="s", s=100, facecolors="none",
            edgecolors="black", linewidths=1.8, zorder=3
        )
        color = "black"
    else:
        color = "red" if row["Significant"] else "blue"
        ax.scatter(x, y, color="black", s=25, zorder=3)
        ax.annotate(
            "",
            xy=(x + row["dX"] * SCALE_FACTOR,
                y + row["dY"] * SCALE_FACTOR),
            xytext=(x, y),
            arrowprops=dict(
                arrowstyle="->", color=color,
                linewidth=1.8, mutation_scale=12
            )
        )

    ax.annotate(
        f"P{int(point)}", (x, y),
        xytext=(5, 5), textcoords="offset points", fontsize=9
    )

legend_elements = [
    Line2D([0], [0], color="red", lw=2,
           label="Significant Displacement"),
    Line2D([0], [0], color="blue", lw=2,
           label="Non-significant Displacement"),
    Line2D([0], [0], marker="s", color="black",
           markerfacecolor="none", linestyle="None",
           markersize=9, label="Fixed Datum Point")
]
ax.legend(handles=legend_elements)
ax.set_title(
    f"Displacement Vectors: Epoch 1 to Epoch 2 "
    f"(Scale Factor ×{SCALE_FACTOR})"
)
ax.set_xlabel("X Coordinate (m)")
ax.set_ylabel("Y Coordinate (m)")
ax.grid(True, linestyle="--", alpha=0.6)
ax.set_aspect("equal", adjustable="datalim")
plt.tight_layout()
fig.savefig(OUTPUT_VECTOR_PLOT, dpi=300, bbox_inches="tight")

plt.show()

# ============================================================
# FINAL SUMMARY
# ============================================================

print("\nEPOCH 1 TO EPOCH 2 ANALYSIS COMPLETED")
print(f"Global congruency: {global_result}")
print(
    "Significant monitoring points:",
    pointwise_df.loc[pointwise_df["Significant"], "Point"].tolist()
)
print(f"\nOutputs saved in: {OUTPUT_DIR}")
