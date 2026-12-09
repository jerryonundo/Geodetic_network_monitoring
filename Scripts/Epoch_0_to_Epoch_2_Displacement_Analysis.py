import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.stats import chi2


# ============================================================
# PROJECT FILES
# ============================================================

PROJECT_DIR = Path(
    r"C:\Users\cw_21\OneDrive\Desktop\Projects\GEODESY\Deformation"
)

EPOCH_0_FILE = PROJECT_DIR / "Outputs" / "Epoch_0" / "Epoch_0_Adjustment_Results.xlsx"
EPOCH_2_FILE = PROJECT_DIR / "Outputs" / "Epoch_2" / "Epoch_2_Adjustment_Results.xlsx"

OUTPUT_DIR = PROJECT_DIR / "Outputs" / "Displacement_Epoch_0_to_Epoch_2"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_EXCEL = OUTPUT_DIR / "Displacement_Epoch_0_to_Epoch_2.xlsx"
OUTPUT_CSV = OUTPUT_DIR / "displacement_results.csv"
OUTPUT_TEST_PLOT = OUTPUT_DIR / "pointwise_congruency_epoch_0_to_2.png"
OUTPUT_VECTOR_PLOT = OUTPUT_DIR / "displacement_vectors_epoch_0_to_2.png"


# ============================================================
# ANALYSIS PARAMETERS
# ============================================================

FIXED_POINTS = [1, 4, 11]
ALPHA = 0.05
VECTOR_SCALE = 200


# ============================================================
# LOAD EPOCH COORDINATES AND COVARIANCE MATRICES
# ============================================================

def read_coordinates(file_path, x_column, y_column):
    coordinates = pd.read_excel(
        file_path, sheet_name="Adjusted_Coordinates"
    )[["Point", x_column, y_column]].copy()

    # Standardise both epochs to common coordinate field names.
    coordinates = coordinates.rename(columns={
        x_column: "X_ref",
        y_column: "Y_ref"
    })
    coordinates[["Point", "X_ref", "Y_ref"]] = coordinates[
        ["Point", "X_ref", "Y_ref"]
    ].apply(pd.to_numeric)

    return coordinates.sort_values("Point").reset_index(drop=True)


def read_covariance(file_path):
    # The covariance worksheet contains row and column labels.
    covariance = pd.read_excel(
        file_path, sheet_name="Covariance_Matrix", header=None
    ).iloc[1:, 1:].apply(pd.to_numeric).to_numpy(dtype=float)

    return covariance


epoch_0 = read_coordinates(EPOCH_0_FILE, "X_ref", "Y_ref")
epoch_2 = read_coordinates(EPOCH_2_FILE, "X_2", "Y_2")

cov_0 = read_covariance(EPOCH_0_FILE)
cov_2 = read_covariance(EPOCH_2_FILE)

monitoring_points = [
    point for point in epoch_0["Point"] if point not in FIXED_POINTS
]

merged = epoch_0.merge(
    epoch_2, on="Point", suffixes=("_epoch0", "_epoch2")
)

merged = merged.rename(columns={
    "X_ref_epoch0": "X_epoch0",
    "Y_ref_epoch0": "Y_epoch0",
    "X_ref_epoch2": "X_epoch2",
    "Y_ref_epoch2": "Y_epoch2"
})


# ============================================================
# COORDINATE DISPLACEMENTS
# ============================================================

merged["dX_m"] = merged["X_epoch2"] - merged["X_epoch0"]
merged["dY_m"] = merged["Y_epoch2"] - merged["Y_epoch0"]
merged["2D_Displacement_m"] = np.hypot(
    merged["dX_m"], merged["dY_m"]
)
merged["Point_Type"] = np.where(
    merged["Point"].isin(FIXED_POINTS),
    "Fixed Datum",
    "Monitoring Point"
)

print("\nCoordinate displacements: Epoch 0 to Epoch 2")
print(merged[["Point", "dX_m", "dY_m", "2D_Displacement_m"]].to_string(index=False))


# ============================================================
# DISPLACEMENT COVARIANCE MATRIX
# ============================================================

# Epoch coordinate solutions are treated as statistically independent.
Cov_d = cov_0 + cov_2

# Monitoring-point displacement vector, ordered as X, Y for each point.
monitoring = merged.set_index("Point").loc[monitoring_points]
d = monitoring[["dX_m", "dY_m"]].to_numpy().reshape(-1, 1)


# ============================================================
# GLOBAL CONGRUENCY TEST
# ============================================================

global_df = d.size
global_statistic = float((d.T @ np.linalg.solve(Cov_d, d))[0, 0])
global_critical = chi2.ppf(1 - ALPHA, global_df)
global_p_value = chi2.sf(global_statistic, global_df)

global_result = (
    "CONGRUENT" if global_statistic <= global_critical
    else "NON-CONGRUENT"
)

print("\n" + "=" * 55)
print("GLOBAL CONGRUENCY TEST: EPOCH 0 TO EPOCH 2")
print("=" * 55)
print(f"Significance level: {ALPHA}")
print(f"Degrees of freedom: {global_df}")
print(f"Test statistic: {global_statistic:.6f}")
print(f"Critical value: {global_critical:.6f}")
print(f"P-value: {global_p_value:.6g}")
print(f"Decision: {global_result}")


# ============================================================
# POINT-WISE CONGRUENCY TESTS
# ============================================================

pointwise_results = []

for i, point in enumerate(monitoring_points):
    displacement = d[2 * i:2 * i + 2]
    point_covariance = Cov_d[2 * i:2 * i + 2, 2 * i:2 * i + 2]

    statistic = float(
        (displacement.T @ np.linalg.solve(point_covariance, displacement))[0, 0]
    )
    p_value = chi2.sf(statistic, 2)
    critical_value = chi2.ppf(1 - ALPHA, 2)
    significant = statistic > critical_value

    pointwise_results.append({
        "Point": point,
        "dX_m": displacement[0, 0],
        "dY_m": displacement[1, 0],
        "2D_Displacement_m": np.linalg.norm(displacement),
        "Test_Statistic": statistic,
        "P_value": p_value,
        "Critical_Value": critical_value,
        "Significant": significant,
        "Decision": "SIGNIFICANT" if significant else "NOT SIGNIFICANT"
    })

pointwise_df = pd.DataFrame(pointwise_results)

print("\n" + "=" * 55)
print("POINT-WISE CONGRUENCY TEST")
print("=" * 55)
print(pointwise_df.to_string(index=False))

displacement_results = merged.merge(
    pointwise_df[
        ["Point", "Test_Statistic", "P_value", "Significant", "Decision"]
    ],
    on="Point",
    how="left"
)
displacement_results["Decision"] = displacement_results["Decision"].fillna(
    "FIXED DATUM"
)
displacement_results["Significant"] = (
    displacement_results["Significant"].fillna(False).astype(bool)
)


# ============================================================
# GLOBAL TEST SUMMARY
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
# POINT-WISE CONGRUENCY PLOT
# ============================================================

fig, ax = plt.subplots(figsize=(11, 7))
x_positions = np.arange(len(pointwise_df))
bar_colors = [
    "red" if significant else "steelblue"
    for significant in pointwise_df["Significant"]
]

ax.bar(
    x_positions, pointwise_df["Test_Statistic"],
    color=bar_colors, width=0.65
)
ax.axhline(
    chi2.ppf(1 - ALPHA, 2), color="red", linestyle="--",
    linewidth=1.5, label=f"Critical value = {chi2.ppf(1 - ALPHA, 2):.3f}"
)
ax.set_xticks(x_positions)
ax.set_xticklabels(
    [f"Point {point}" for point in monitoring_points],
    rotation=35, ha="right"
)
ax.set_title("Point-Wise Congruency Test: Epoch 0 to Epoch 2")
ax.set_xlabel("Monitoring Points")
ax.set_ylabel("Test Statistic")
ax.grid(axis="y", linestyle="--", alpha=0.5)
ax.legend()
plt.tight_layout()
fig.savefig(OUTPUT_TEST_PLOT, dpi=300, bbox_inches="tight")


# ============================================================
# DISPLACEMENT VECTOR PLOT
# ============================================================

fig, ax = plt.subplots(figsize=(12, 9))

for _, row in displacement_results.iterrows():
    x, y = row["X_epoch0"], row["Y_epoch0"]
    dx, dy = row["dX_m"], row["dY_m"]
    point = int(row["Point"])

    if point in FIXED_POINTS:
        ax.scatter(
            x, y, marker="s", s=90, facecolors="none",
            edgecolors="black", linewidths=1.8, zorder=4,
            label="Fixed datum points" if point == FIXED_POINTS[0] else None
        )
        ax.text(x + 0.3, y + 0.3, f"P{point}", fontsize=9)
        continue

    color = "red" if row["Significant"] else "blue"
    ax.scatter(x, y, color=color, s=35, zorder=4)
    ax.annotate(
        "", xy=(x + dx * VECTOR_SCALE, y + dy * VECTOR_SCALE),
        xytext=(x, y),
        arrowprops={"arrowstyle": "->", "color": color, "linewidth": 1.8}
    )
    ax.text(x + 0.3, y + 0.3, f"P{point}", fontsize=9)

ax.scatter([], [], color="red", label="Significant displacement")
ax.scatter([], [], color="blue", label="Non-significant displacement")
ax.set_title(
    f"Displacement Vectors: Epoch 0 to Epoch 2 (Scaled ×{VECTOR_SCALE})"
)
ax.set_xlabel("X (m)")
ax.set_ylabel("Y (m)")
ax.grid(True, linestyle="--", alpha=0.5)
ax.axis("equal")
ax.legend()
plt.tight_layout()
fig.savefig(OUTPUT_VECTOR_PLOT, dpi=300, bbox_inches="tight")


# ============================================================
# EXPORT RESULTS
# ============================================================

covariance_labels = [
    label
    for point in monitoring_points
    for label in (f"X_P{point}", f"Y_P{point}")
]
covariance_df = pd.DataFrame(
    Cov_d, index=covariance_labels, columns=covariance_labels
)
covariance_df.index.name = "Coordinate_Component"

displacement_results.to_csv(OUTPUT_CSV, index=False)

with pd.ExcelWriter(OUTPUT_EXCEL, engine="openpyxl") as writer:
    displacement_results.to_excel(
        writer, sheet_name="Displacement_Results", index=False
    )
    pointwise_df.to_excel(
        writer, sheet_name="Point_Wise_Tests", index=False
    )
    global_df_table.to_excel(
        writer, sheet_name="Global_Test", index=False
    )
    covariance_df.to_excel(
        writer, sheet_name="Displacement_Covariance"
    )


# ============================================================
# FINAL SUMMARY
# ============================================================

print("\n" + "=" * 60)
print("EPOCH 0 TO EPOCH 2 ANALYSIS COMPLETED")
print("=" * 60)
print(f"Global congruency decision: {global_result}")
print(f"Significant monitoring points: {pointwise_df['Significant'].sum()}")
print(f"Non-significant monitoring points: {(~pointwise_df['Significant']).sum()}")
print(f"\nExcel workbook: {OUTPUT_EXCEL}")
print(f"CSV: {OUTPUT_CSV}")
print(f"Point-wise congruency plot: {OUTPUT_TEST_PLOT}")
print(f"Displacement vector plot: {OUTPUT_VECTOR_PLOT}")
print(f"\nAll outputs saved in: {OUTPUT_DIR}")

plt.show()
