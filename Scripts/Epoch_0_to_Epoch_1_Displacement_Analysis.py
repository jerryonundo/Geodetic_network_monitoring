# ================================================================
# EPOCH 0 TO EPOCH 1: DISPLACEMENT AND CONGRUENCY INVESTIGATION
# Reads existing adjustment workbooks; does not modify them.
# ================================================================

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.lines import Line2D
from scipy.stats import chi2

# --------------------------- USER PATHS ---------------------------
PROJECT_DIR = r"C:\Users\cw_21\OneDrive\Desktop\Projects\GEODESY\Deformation"
EPOCH_0_WORKBOOK = os.path.join(PROJECT_DIR, "Outputs", "Epoch_0", "Epoch_0_Adjustment_Results.xlsx")
EPOCH_1_WORKBOOK = os.path.join(PROJECT_DIR, "Outputs", "Epoch_1", "Epoch_1_Adjustment_Results.xlsx")
OUTPUT_DIR = os.path.join(PROJECT_DIR, "Outputs", "Displacement_Epoch_0_to_Epoch_1")
os.makedirs(OUTPUT_DIR, exist_ok=True)

fixed_points = [1, 4, 11]
alpha = 0.05
scale_factor = 200

# ----------------------- COLUMN IDENTIFICATION --------------------
def find_column(df, candidates, description):
    normalized = {str(c).strip().lower().replace(" ", "_"): c for c in df.columns}
    for candidate in candidates:
        key = candidate.strip().lower().replace(" ", "_")
        if key in normalized:
            return normalized[key]
    raise KeyError(
        f"Could not identify {description}. Available columns: {list(df.columns)}\n"
        f"Expected one of: {candidates}"
    )


def read_adjusted_coordinates(workbook, epoch_label):
    df = pd.read_excel(workbook, sheet_name="Adjusted_Coordinates")
    point_col = find_column(df, ["Point", "Point_ID", "Station"], "point identifier")
    x_col = find_column(df, ["X_adjusted", "X_adj", "X_new", "X"], "adjusted X coordinate")
    y_col = find_column(df, ["Y_adjusted", "Y_adj", "Y_new", "Y"], "adjusted Y coordinate")
    result = df[[point_col, x_col, y_col]].copy()
    result.columns = ["Point", f"X_{epoch_label}", f"Y_{epoch_label}"]
    result["Point"] = pd.to_numeric(result["Point"], errors="raise")
    result = result.sort_values("Point").reset_index(drop=True)
    return result


def read_covariance(workbook, epoch_label):
    # The adjustment output stores the unknown-coordinate covariance matrix
    # on the Covariance_Matrix sheet. The first column is its row index.
    df = pd.read_excel(workbook, sheet_name="Covariance_Matrix", index_col=0)
    df = df.loc[:, ~df.columns.astype(str).str.startswith("Unnamed")]
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.dropna(axis=0, how="all").dropna(axis=1, how="all")
    if df.shape[0] != df.shape[1]:
        # Fallback for a sheet exported without an explicit index column.
        raw = pd.read_excel(workbook, sheet_name="Covariance_Matrix")
        raw = raw.loc[:, ~raw.columns.astype(str).str.startswith("Unnamed")]
        raw = raw.apply(pd.to_numeric, errors="coerce").dropna(axis=0, how="all").dropna(axis=1, how="all")
        df = raw
    if df.shape[0] != df.shape[1]:
        raise ValueError(
            f"{epoch_label} covariance matrix is not square after reading: {df.shape}. "
            "Check the Covariance_Matrix sheet layout."
        )
    matrix = df.to_numpy(dtype=float)
    if not np.all(np.isfinite(matrix)):
        raise ValueError(f"{epoch_label} covariance matrix contains non-numeric or missing values.")
    return matrix

# ---------------------------- READ DATA ----------------------------
for path in [EPOCH_0_WORKBOOK, EPOCH_1_WORKBOOK]:
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Required adjustment workbook not found: {path}")

ref = read_adjusted_coordinates(EPOCH_0_WORKBOOK, "ref")
new = read_adjusted_coordinates(EPOCH_1_WORKBOOK, "new")

if set(ref["Point"]) != set(new["Point"]):
    raise ValueError("Epoch 0 and Epoch 1 do not contain identical point identifiers.")

merged = ref.merge(new, on="Point", how="inner", validate="one_to_one")
unique_points = merged["Point"].tolist()
non_fixed_points = [pt for pt in unique_points if pt not in fixed_points]

cov_ref = read_covariance(EPOCH_0_WORKBOOK, "Epoch 0")
cov_new = read_covariance(EPOCH_1_WORKBOOK, "Epoch 1")

# The covariance matrices are for the 18 unknown coordinate components.
# Construct the coordinate-component ordering from the point order in the
# adjusted-coordinate tables, excluding the three fixed datum points.
point_index_map = {pt: i for i, pt in enumerate(unique_points)}
unknown_component_positions = []
for pt in non_fixed_points:
    idx = point_index_map[pt]
    unknown_component_positions.extend([2 * idx, 2 * idx + 1])

# Convert full point-component positions to positions in the reduced
# unknown-coordinate covariance matrix (the fixed points are omitted).
all_unknown_positions = []
for pt in unique_points:
    if pt not in fixed_points:
        idx = point_index_map[pt]
        all_unknown_positions.extend([2 * idx, 2 * idx + 1])

# Adjustment covariance matrices are ordered by the unknown coordinate
# components. This mapping assumes the same point order as the adjustment.
if cov_ref.shape != (len(all_unknown_positions), len(all_unknown_positions)):
    raise ValueError(
        f"Epoch 0 covariance dimensions {cov_ref.shape} do not match the expected "
        f"{len(all_unknown_positions)} unknown coordinate components."
    )
if cov_new.shape != cov_ref.shape:
    raise ValueError(f"Epoch covariance dimensions differ: {cov_ref.shape} vs {cov_new.shape}.")

# Build reduced covariance matrices in the order of non-fixed_points.
reduced_positions = []
for pt in non_fixed_points:
    k = all_unknown_positions.index(2 * point_index_map[pt])
    reduced_positions.extend([k, k + 1])

cov_ref_reduced = cov_ref[np.ix_(reduced_positions, reduced_positions)]
cov_new_reduced = cov_new[np.ix_(reduced_positions, reduced_positions)]

# ---------------------- DISPLACEMENT COMPUTATIONS ------------------
merged["dX"] = merged["X_new"] - merged["X_ref"]
merged["dY"] = merged["Y_new"] - merged["Y_ref"]
merged["2D_Displacement"] = np.sqrt(merged["dX"] ** 2 + merged["dY"] ** 2)

csv_path = os.path.join(OUTPUT_DIR, "displacement_results.csv")
merged.to_csv(csv_path, index=False)
print(f"Displacement results saved to: {csv_path}")

# ------------------------- GLOBAL CONGRUENCY -----------------------
# Assumption retained from the supplied workflow: epoch estimates are
# independent, so displacement covariance is the sum of epoch covariances.
Cov_d = cov_ref_reduced + cov_new_reduced

d = []
for pt in non_fixed_points:
    row = merged.loc[merged["Point"] == pt].iloc[0]
    d.extend([row["dX"], row["dY"]])
d = np.asarray(d, dtype=float).reshape(-1, 1)

try:
    T_global = float((d.T @ np.linalg.solve(Cov_d, d))[0, 0])
except np.linalg.LinAlgError as exc:
    raise np.linalg.LinAlgError("Displacement covariance matrix is singular; congruency test cannot be evaluated.") from exc

df_global = len(d)
p_value_global = float(chi2.sf(T_global, df_global))
critical_value_global = float(chi2.ppf(1 - alpha, df_global))
global_result = "Congruent" if T_global <= critical_value_global else "Non Congruent"

print("\nGLOBAL CONGRUENCY TEST")
print(f"Test Statistic: {T_global:.6f}")
print(f"Degrees of Freedom: {df_global}")
print(f"Critical Value (alpha={alpha}): {critical_value_global:.6f}")
print(f"P-value: {p_value_global:.8g}")
print(f"Result: {global_result}")

# -------------------------- POINT-WISE TEST ------------------------
point_results = []
for i, pt in enumerate(non_fixed_points):
    d_i = d[2 * i:2 * i + 2]
    cov_d_i = Cov_d[2 * i:2 * i + 2, 2 * i:2 * i + 2]
    T_i = float((d_i.T @ np.linalg.solve(cov_d_i, d_i))[0, 0])
    p_value_i = float(chi2.sf(T_i, 2))
    critical_value_i = float(chi2.ppf(1 - alpha, 2))
    significant = bool(T_i > critical_value_i)
    point_results.append({
        "Point": pt,
        "dX": float(d_i[0, 0]),
        "dY": float(d_i[1, 0]),
        "2D_Displacement": float(np.hypot(d_i[0, 0], d_i[1, 0])),
        "Test_Statistic": T_i,
        "P_value": p_value_i,
        "Critical_Value": critical_value_i,
        "Significant": significant,
        "Result": "Significant displacement" if significant else "No significant displacement"
    })

results_df = pd.DataFrame(point_results)
print("\nPOINT-WISE CONGRUENCY TEST")
print(results_df.to_string(index=False))

# --------------------------- EXPORT RESULTS ------------------------
with pd.ExcelWriter(os.path.join(OUTPUT_DIR, "congruency_test_results.xlsx"), engine="openpyxl") as writer:
    results_df.to_excel(writer, sheet_name="Point_Wise_Tests", index=False)
    pd.DataFrame([{
        "Test_Statistic": T_global,
        "Degrees_of_Freedom": df_global,
        "Critical_Value": critical_value_global,
        "P_value": p_value_global,
        "Significance_Level": alpha,
        "Result": global_result
    }]).to_excel(writer, sheet_name="Global_Test", index=False)
    pd.DataFrame(Cov_d).to_excel(writer, sheet_name="Displacement_Covariance", index=False)

# -------------------------- BAR GRAPH ------------------------------
test_names = [f"Point {pt}" for pt in non_fixed_points]
test_statistics = results_df["Test_Statistic"].to_numpy()
p_values = results_df["P_value"].to_numpy()
x = np.arange(len(test_names))
width = 0.35

fig, ax = plt.subplots(figsize=(11, 6))
ax.bar(x - width / 2, test_statistics, width, label="Test Statistic")
ax.bar(x + width / 2, p_values, width, label="P-value")
ax.set_xlabel("Monitoring Points")
ax.set_ylabel("Value")
ax.set_xticks(x)
ax.set_xticklabels(test_names, rotation=45, ha="right")
ax.axhline(y=float(chi2.ppf(1 - alpha, 2)), linestyle="--", label="Point-wise critical value")
ax.set_title("Epoch 0 to Epoch 1: Point-wise Congruency Tests")
ax.legend()
ax.grid(True, axis="y", linestyle="--", alpha=0.6)
plt.tight_layout()
plt.savefig(os.path.join(OUTPUT_DIR, "congruency_bar.png"), dpi=300)
plt.show()

# ----------------------- DISPLACEMENT VECTORS ----------------------
fig, ax = plt.subplots(figsize=(12, 10))
for _, row in merged.iterrows():
    x0, y0, pt = row["X_ref"], row["Y_ref"], row["Point"]
    if pt in fixed_points:
        ax.add_patch(patches.Rectangle((x0 - 0.25, y0 - 0.25), 0.5, 0.5,
                                       linewidth=2, edgecolor="black", facecolor="none"))
        ax.text(x0 + 0.3, y0 + 0.3, f"P{int(pt)}", fontsize=9, color="black")
    else:
        result = results_df.loc[results_df["Point"] == pt].iloc[0]
        color = "red" if result["Significant"] else "blue"
        ax.plot(x0, y0, "ko", markersize=4)
        ax.text(x0 + 0.5, y0 + 0.5, f"P{int(pt)}", fontsize=9)
        # Display displacement vectors using the stated scale factor.
        ax.annotate("", xy=(x0 + row["dX"] * scale_factor,
                             y0 + row["dY"] * scale_factor),
                    xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="->", color=color, linewidth=1.8))

legend_elements = [
    Line2D([0], [0], color="red", lw=2, label="Significant Displacement"),
    Line2D([0], [0], color="blue", lw=2, label="Non-significant Displacement"),
    patches.Patch(facecolor="none", edgecolor="black", label="Fixed Point")
]
ax.legend(handles=legend_elements, loc="upper right")
ax.set_title(f"Epoch 0 to Epoch 1 Displacement Vectors (Scaled x{scale_factor})")
ax.set_xlabel("X (m)")
ax.set_ylabel("Y (m)")
ax.grid(True)
ax.axis("equal")
plt.tight_layout()
plt.savefig(os.path.join(OUTPUT_DIR, "displacement_vectors.png"), dpi=300)
plt.show()

print("\nANALYSIS COMPLETE")
print(f"All Epoch 0 to Epoch 1 outputs saved in: {OUTPUT_DIR}")
