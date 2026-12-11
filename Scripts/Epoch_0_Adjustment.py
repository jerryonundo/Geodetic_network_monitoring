# @author: Jeremy

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.lines import Line2D
from scipy.stats import chi2, norm

PROJECT_ROOT = r"C:\Users\cw_21\OneDrive\Desktop\Projects\GEODESY\Deformation"
INPUT_DIR = os.path.join(PROJECT_ROOT, "Datasets", "Zero_epoch")
OUTPUT_DIR = os.path.join(PROJECT_ROOT, "Outputs", "Epoch_0")
os.makedirs(OUTPUT_DIR, exist_ok=True)

coordinates_path = os.path.join(INPUT_DIR, "epoch_0_approx_coord.xlsx")
directions_path = os.path.join(INPUT_DIR, "epoch_0_directions.xlsx")
distances_path = os.path.join(INPUT_DIR, "epoch_0_measured_distances.xlsx")

coords_df = pd.read_excel(coordinates_path)
directions_df = pd.read_excel(directions_path)
distances_df = pd.read_excel(distances_path)

sigma_dir = np.deg2rad(1.0 / 3600.0)
sigma_dist = 0.0005
fixed_points = [1, 4, 11]
alpha = 0.05
max_iterations = 50
coordinate_tolerance = 1e-10
orientation_tolerance = 1e-12


def wrap_angle(value):
    return (np.asarray(value) + np.pi) % (2.0 * np.pi) - np.pi


def azimuth_and_derivatives(xi, yi, xj, yj):
    dx, dy = xj - xi, yj - yi
    r2 = dx * dx + dy * dy
    if r2 == 0:
        raise ValueError("Coincident points in direction observations.")
    return np.arctan2(dy, dx) % (2.0 * np.pi), (dy / r2, -dx / r2, -dy / r2, dx / r2)


def distance_and_derivatives(xi, yi, xj, yj):
    dx, dy = xj - xi, yj - yi
    distance = np.hypot(dx, dy)
    if distance == 0:
        raise ValueError("Coincident points in distance observations.")
    return distance, (-dx / distance, -dy / distance, dx / distance, dy / distance)


coords_df = coords_df.dropna(subset=["Point", "X", "Y"]).copy()
directions_df = directions_df.dropna(subset=["Stand point", "Target point", "Direction"]).copy()
distances_df = distances_df.dropna(subset=["Stand point", "Target point", "Distance"]).copy()

coords_df["Point"] = coords_df["Point"].astype(int)
directions_df[["Stand point", "Target point"]] = directions_df[["Stand point", "Target point"]].astype(int)
distances_df[["Stand point", "Target point"]] = distances_df[["Stand point", "Target point"]].astype(int)

points = sorted(coords_df["Point"].unique())
coord_dict = coords_df.set_index("Point")[["X", "Y"]].astype(float).to_dict("index")
point_index = {point: i for i, point in enumerate(points)}
station_ids = sorted(directions_df["Stand point"].unique())
station_index = {station: i for i, station in enumerate(station_ids)}

if not set(fixed_points).issubset(points):
    raise ValueError("Datum points 1, 4 and 11 must exist in the coordinate workbook.")
if directions_df["Direction"].abs().max() > 2 * np.pi + 1e-8:
    raise ValueError("Direction observations must be in radians.")

free_points = [point for point in points if point not in fixed_points]
coordinate_columns = {}
coordinate_labels = []
for point in free_points:
    coordinate_columns[(point, "X")] = len(coordinate_labels)
    coordinate_labels.append(f"P{point}_X")
    coordinate_columns[(point, "Y")] = len(coordinate_labels)
    coordinate_labels.append(f"P{point}_Y")

n_coordinates = len(coordinate_labels)
n_directions = len(directions_df)
n_distances = len(distances_df)
n_observations = n_directions + n_distances
n_parameters = n_coordinates + len(station_ids)
dof = n_observations - n_parameters
if dof <= 0:
    raise ValueError("The adjustment has non-positive degrees of freedom.")

parameter_labels = coordinate_labels + [f"Orientation_P{station}" for station in station_ids]
coordinates = {p: np.array([coord_dict[p]["X"], coord_dict[p]["Y"]], dtype=float) for p in points}
orientations = {}
for _, row in directions_df.drop_duplicates("Stand point", keep="first").iterrows():
    station, target = int(row["Stand point"]), int(row["Target point"])
    azimuth, _ = azimuth_and_derivatives(*coordinates[station], *coordinates[target])
    orientations[station] = float(wrap_angle(azimuth - float(row["Direction"])))

sigmas = np.r_[np.full(n_directions, sigma_dir), np.full(n_distances, sigma_dist)]


def build_system():
    A = np.zeros((n_observations, n_parameters))
    L = np.zeros(n_observations)
    computed_directions = np.zeros(n_directions)
    computed_distances = np.zeros(n_distances)

    for k, row in directions_df.reset_index(drop=True).iterrows():
        station, target = int(row["Stand point"]), int(row["Target point"])
        azimuth, derivs = azimuth_and_derivatives(*coordinates[station], *coordinates[target])
        computed = float(wrap_angle(azimuth - orientations[station]))
        computed_directions[k] = computed
        L[k] = float(wrap_angle(float(row["Direction"]) - computed))
        for point, axis, value in zip(
            (station, station, target, target), ("X", "Y", "X", "Y"), derivs
        ):
            col = coordinate_columns.get((point, axis))
            if col is not None:
                A[k, col] += value
        A[k, n_coordinates + station_index[station]] = -1.0

    for k, row in distances_df.reset_index(drop=True).iterrows():
        station, target = int(row["Stand point"]), int(row["Target point"])
        distance, derivs = distance_and_derivatives(*coordinates[station], *coordinates[target])
        obs_index = n_directions + k
        computed_distances[k] = distance
        L[obs_index] = float(row["Distance"]) - distance
        for point, axis, value in zip(
            (station, station, target, target), ("X", "Y", "X", "Y"), derivs
        ):
            col = coordinate_columns.get((point, axis))
            if col is not None:
                A[obs_index, col] += value

    return A, L, computed_directions, computed_distances


iteration_records = []
converged = False
for iteration in range(1, max_iterations + 1):
    A, L, _, _ = build_system()
    Aw, Lw = A / sigmas[:, None], L / sigmas
    correction, _, rank, _ = np.linalg.lstsq(Aw, Lw, rcond=None)
    if rank != n_parameters:
        raise np.linalg.LinAlgError(f"Design matrix rank deficiency: {rank} of {n_parameters}.")

    max_coordinate_correction = float(np.max(np.abs(correction[:n_coordinates])))
    max_orientation_correction = float(np.max(np.abs(correction[n_coordinates:])))

    for point in free_points:
        coordinates[point][0] += correction[coordinate_columns[(point, "X")]]
        coordinates[point][1] += correction[coordinate_columns[(point, "Y")]]
    for station in station_ids:
        j = n_coordinates + station_index[station]
        orientations[station] = float(wrap_angle(orientations[station] + correction[j]))

    iteration_records.append({
        "Iteration": iteration,
        "Max_coordinate_correction_m": max_coordinate_correction,
        "Max_orientation_correction_rad": max_orientation_correction
    })
    if max_coordinate_correction <= coordinate_tolerance and max_orientation_correction <= orientation_tolerance:
        converged = True
        break

if not converged:
    raise RuntimeError(f"Adjustment did not converge within {max_iterations} iterations.")

A, L, computed_directions, computed_distances = build_system()
Aw, Lw = A / sigmas[:, None], L / sigmas
N = Aw.T @ Aw
U = Aw.T @ Lw
Qxx = np.linalg.inv(N)

V_dir = wrap_angle(computed_directions - directions_df["Direction"].to_numpy(float))
V_dist = computed_distances - distances_df["Distance"].to_numpy(float)
V = np.r_[V_dir, V_dist]
weighted_residual_sum = float(np.sum((V / sigmas) ** 2))
ap_f = weighted_residual_sum / dof

chi2_lower = float(chi2.ppf(alpha / 2, dof))
chi2_upper = float(chi2.ppf(1 - alpha / 2, dof))
passed = chi2_lower < weighted_residual_sum < chi2_upper
p_value = min(1.0, 2 * min(chi2.cdf(weighted_residual_sum, dof), chi2.sf(weighted_residual_sum, dof)))

Q_residual = np.eye(n_observations) - Aw @ Qxx @ Aw.T
redundancy = np.clip(np.diag(Q_residual), 0.0, 1.0)
valid = redundancy > 1e-12
standardized = np.full(n_observations, np.nan)
standardized[valid] = V[valid] / (sigmas[valid] * np.sqrt(redundancy[valid]))
standardized_post = standardized / np.sqrt(ap_f)
local_p = 2 * norm.sf(np.abs(standardized))
bonferroni_p = np.minimum(1.0, local_p * n_observations)
critical_local = float(norm.ppf(1 - alpha / (2 * n_observations)))
bonferroni_significant = np.abs(standardized) > critical_local
mdb_multiplier = critical_local + norm.ppf(0.80)
mdb = np.full(n_observations, np.nan)
mdb[valid] = mdb_multiplier * sigmas[valid] / np.sqrt(redundancy[valid])

Q_coordinates = Qxx[:n_coordinates, :n_coordinates]
Cov_parameters = ap_f * Qxx
Cov_coordinates = ap_f * Q_coordinates

adjusted_rows = []
correction_rows = []
precision_rows = []
ellipse_rows = []
ellipse_parameters = []
ellipse_factor = np.sqrt(chi2.ppf(0.95, 2))
for point in points:
    x0, y0 = coord_dict[point]["X"], coord_dict[point]["Y"]
    x, y = coordinates[point]
    correction_rows.append({"Point": point, "dX": x - x0, "dY": y - y0})
    if point in fixed_points:
        sx = sy = rmse = a = b = angle = 0.0
    else:
        ix, iy = coordinate_columns[(point, "X")], coordinate_columns[(point, "Y")]
        sub = Cov_coordinates[np.ix_([ix, iy], [ix, iy])]
        eigvals, eigvecs = np.linalg.eigh(sub)
        eigvals = np.maximum(eigvals, 0.0)
        a, b = np.sqrt(eigvals[1]) * ellipse_factor, np.sqrt(eigvals[0]) * ellipse_factor
        angle = float(np.arctan2(eigvecs[1, 1], eigvecs[0, 1]))
        sx, sy = np.sqrt(sub[0, 0]), np.sqrt(sub[1, 1])
        rmse = np.sqrt(sx * sx + sy * sy)
    ellipse_parameters.append((a, b, angle))
    adjusted_rows.append({"Point": point, "X_ref": x, "Y_ref": y, "Sigma_X": sx, "Sigma_Y": sy, "RMSE_total": rmse})
    precision_rows.append({"Point": point, "Sigma_X": sx, "Sigma_Y": sy, "RMSE_total": rmse})
    ellipse_rows.append({"Point": point, "Semi_major_95": a, "Semi_minor_95": b,
                         "Orientation_rad": angle, "Orientation_deg": np.degrees(angle)})

adjusted_df = pd.DataFrame(adjusted_rows)
corrections_df = pd.DataFrame(correction_rows)
precision_df = pd.DataFrame(precision_rows)
ellipses_df = pd.DataFrame(ellipse_rows)
orientations_df = pd.DataFrame([
    {"Station": station, "Orientation_rad": orientations[station],
     "Orientation_deg": np.degrees(orientations[station])}
    for station in station_ids
])


def make_observation_table(obs_df, obs_type, start_index, residual, scale, unit, sigma, offset):
    table = obs_df.copy().reset_index(drop=True)
    table.insert(0, "Observation_Index", np.arange(start_index, start_index + len(table)))
    table["Observation_Type"] = obs_type
    table["Residual"] = residual * scale
    table["Residual_Unit"] = unit
    table["Redundancy_Number"] = redundancy[offset:offset + len(table)]
    table["Standardized_Residual_A_Priori"] = standardized[offset:offset + len(table)]
    table["Standardized_Residual_A_Posteriori"] = standardized_post[offset:offset + len(table)]
    table["Local_Test_P_Value"] = local_p[offset:offset + len(table)]
    table["Bonferroni_Adjusted_P_Value"] = bonferroni_p[offset:offset + len(table)]
    table["Bonferroni_Significant"] = bonferroni_significant[offset:offset + len(table)]
    table["MDB_80pct"] = mdb[offset:offset + len(table)] * scale
    table["Sigma"] = sigma
    return table


direction_residual_df = make_observation_table(
    directions_df, "Direction", 1, V_dir, 180 / np.pi * 3600, "arcsec",
    sigma_dir * 180 / np.pi * 3600, 0
)
distance_residual_df = make_observation_table(
    distances_df, "Distance", 1, V_dist, 1000, "mm",
    sigma_dist * 1000, n_directions
)
reliability_df = pd.concat([direction_residual_df, distance_residual_df], ignore_index=True, sort=False)

summary_rows = []
for obs_type, group in reliability_df.groupby("Observation_Type", sort=False):
    summary_rows.append({
        "Observation_Type": obs_type,
        "Count": len(group),
        "Minimum_Redundancy": group["Redundancy_Number"].min(),
        "Median_Redundancy": group["Redundancy_Number"].median(),
        "Maximum_Redundancy": group["Redundancy_Number"].max(),
        "Count_Redundancy_Below_0.10": int((group["Redundancy_Number"] < 0.10).sum()),
        "Maximum_Absolute_Standardized_Residual": group["Standardized_Residual_A_Priori"].abs().max(),
        "Bonferroni_Significant_Count": int(group["Bonferroni_Significant"].sum()),
        "Minimum_MDB_80pct": group["MDB_80pct"].min(),
        "Median_MDB_80pct": group["MDB_80pct"].median(),
        "Maximum_MDB_80pct": group["MDB_80pct"].max()
    })
summary_rows.append({
    "Observation_Type": "Overall", "Count": n_observations,
    "Minimum_Redundancy": redundancy.min(), "Median_Redundancy": np.median(redundancy),
    "Maximum_Redundancy": redundancy.max(),
    "Count_Redundancy_Below_0.10": int((redundancy < 0.10).sum()),
    "Maximum_Absolute_Standardized_Residual": np.nanmax(np.abs(standardized)),
    "Bonferroni_Significant_Count": int(bonferroni_significant.sum()),
    "Minimum_MDB_80pct": np.nan, "Median_MDB_80pct": np.nan, "Maximum_MDB_80pct": np.nan
})
reliability_summary_df = pd.DataFrame(summary_rows)

statistics_df = pd.DataFrame([
    ["Direction observations", n_directions], ["Distance observations", n_distances],
    ["Total observations", n_observations], ["Free coordinate components", n_coordinates],
    ["Station orientation parameters", len(station_ids)], ["Total estimated parameters", n_parameters],
    ["Degrees of freedom", dof], ["Iterations", len(iteration_records)], ["Converged", converged],
    ["Direction standard deviation (rad)", sigma_dir],
    ["Direction standard deviation (arcsec)", sigma_dir * 180 / np.pi * 3600],
    ["Distance standard deviation (m)", sigma_dist],
    ["Weighted residual sum / chi-square statistic", weighted_residual_sum],
    ["A posteriori variance factor", ap_f], ["Chi-square lower critical value", chi2_lower],
    ["Chi-square upper critical value", chi2_upper], ["Two-sided p-value", p_value],
    ["Global model test", "PASSED" if passed else "FAILED"], ["Significance level", alpha],
    ["Fixed datum points", str(fixed_points)], ["Occupied stations", str(station_ids)],
    ["Sum of redundancy numbers", redundancy.sum()],
    ["Maximum absolute standardized residual", np.nanmax(np.abs(standardized))],
    ["Bonferroni critical value", critical_local],
    ["Bonferroni significant observations", int(bonferroni_significant.sum())],
    ["Observations with redundancy below 0.10", int((redundancy < 0.10).sum())]
], columns=["Statistic", "Value"])

parameter_cofactor_df = pd.DataFrame(Qxx, index=parameter_labels, columns=parameter_labels)
parameter_covariance_df = pd.DataFrame(Cov_parameters, index=parameter_labels, columns=parameter_labels)
coordinate_cofactor_df = pd.DataFrame(Q_coordinates, index=coordinate_labels, columns=coordinate_labels)
coordinate_covariance_df = pd.DataFrame(Cov_coordinates, index=coordinate_labels, columns=coordinate_labels)
W = np.diag(1.0 / sigmas ** 2)
design_matrix_df = pd.DataFrame(A, columns=parameter_labels)
misclosure_df = pd.DataFrame({"Misclosure": L})
weight_matrix_df = pd.DataFrame(W)
normal_matrix_df = pd.DataFrame(N, index=parameter_labels, columns=parameter_labels)
normal_vector_df = pd.DataFrame({"Normal_Equation_Vector": U}, index=parameter_labels)
iteration_df = pd.DataFrame(iteration_records)

# Network geometry
fig, ax = plt.subplots(figsize=(12, 10))
ax.set_title("2D Geodetic Network", fontsize=14, pad=20)
ax.set_xlabel("X (m)")
ax.set_ylabel("Y (m)")
ax.grid(True, linestyle="--", alpha=0.7)
ax.axis("equal")
for _, row in coords_df.iterrows():
    point, x, y = int(row["Point"]), row["X"], row["Y"]
    if point in fixed_points:
        ax.add_patch(patches.Rectangle((x - 0.35, y - 0.35), 0.5, 0.5,
                                       linewidth=2, edgecolor="green", facecolor="none"))
        ax.text(x + 0.5, y + 0.5, f"P{point}\n(Datum)", fontsize=10, color="blue", fontweight="bold")
    else:
        ax.plot(x, y, "go", markersize=8)
        ax.text(x + 0.5, y + 0.5, f"P{point}", fontsize=10)
for i, p1 in enumerate(points):
    for p2 in points[i + 1:]:
        ax.plot([coord_dict[p1]["X"], coord_dict[p2]["X"]],
                [coord_dict[p1]["Y"], coord_dict[p2]["Y"]],
                color="gray", linewidth=0.5, linestyle="--", alpha=0.6)
datum = coords_df[coords_df["Point"].isin(fixed_points)].sort_values("Point")[["X", "Y"]].to_numpy()
for i in range(3):
    j = (i + 1) % 3
    ax.plot([datum[i, 0], datum[j, 0]], [datum[i, 1], datum[j, 1]], color="red", linewidth=2)
legend_elements = [
    Line2D([0], [0], marker="o", color="w", label="Non-Datum Points", markerfacecolor="green", markeredgecolor="black", markersize=8),
    patches.Rectangle((0, 0), 1, 1, edgecolor="green", facecolor="none", linewidth=2, label="Datum Points"),
    Line2D([0], [0], color="red", lw=2, label="Datum Lines"),
    Line2D([0], [0], color="gray", lw=1, linestyle="--", label="Network Connections")
]
ax.legend(handles=legend_elements, loc="lower right", fontsize=9)
ax.set_xlim(coords_df["X"].min() - 5, coords_df["X"].max() + 5)
ax.set_ylim(coords_df["Y"].min() - 5, coords_df["Y"].max() + 5)
plt.tight_layout()
network_plot_path = os.path.join(OUTPUT_DIR, "Epoch_0_Network_Geometry.png")
plt.savefig(network_plot_path, dpi=300, bbox_inches="tight")
plt.close(fig)

# 95% error ellipses
fig, ax = plt.subplots(figsize=(10, 8))
for i, row in adjusted_df.iterrows():
    x, y = row["X_ref"], row["Y_ref"]
    a, b, angle = ellipse_parameters[i]
    point = int(row["Point"])
    if point in fixed_points:
        ax.add_patch(patches.Rectangle((x - 0.25, y - 0.25), 0.5, 0.5,
                                       linewidth=2, edgecolor="black", facecolor="none"))
    else:
        ax.plot(x, y, "ko")
    ax.text(x + 0.3, y + 0.3, f"P{point}", fontsize=9)
    if a > 0 and b > 0:
        ax.add_patch(patches.Ellipse((x, y), 2 * a * 20000, 2 * b * 20000,
                                     angle=np.degrees(angle), edgecolor="blue",
                                     facecolor="none", linewidth=1))
ax.set_title("95% Error Ellipses (Scaled ×20000)")
ax.set_xlabel("X (m)")
ax.set_ylabel("Y (m)")
ax.grid(True)
ax.axis("equal")
plt.tight_layout()
ellipse_plot_path = os.path.join(OUTPUT_DIR, "Epoch_0_Standard_Error_Ellipses.png")
plt.savefig(ellipse_plot_path, dpi=300, bbox_inches="tight")
plt.close(fig)

results_path = os.path.join(OUTPUT_DIR, "Epoch_0_Adjustment_Results.xlsx")
with pd.ExcelWriter(results_path, engine="openpyxl") as writer:
    adjusted_df.to_excel(writer, sheet_name="Adjusted_Coordinates", index=False)
    statistics_df.to_excel(writer, sheet_name="Statistical_Results", index=False)
    corrections_df.to_excel(writer, sheet_name="Coordinate_Corrections", index=False)
    orientations_df.to_excel(writer, sheet_name="Station_Orientations", index=False)
    reliability_df.to_excel(writer, sheet_name="Observation_Reliability", index=False)
    reliability_summary_df.to_excel(writer, sheet_name="Reliability_Summary", index=False)
    direction_residual_df.to_excel(writer, sheet_name="Direction_Residuals", index=False)
    distance_residual_df.to_excel(writer, sheet_name="Distance_Residuals", index=False)
    precision_df.to_excel(writer, sheet_name="Coordinate_Std_Dev", index=False)
    ellipses_df.to_excel(writer, sheet_name="95_Percent_Error_Ellipses", index=False)
    parameter_cofactor_df.to_excel(writer, sheet_name="Parameter_Cofactor")
    parameter_covariance_df.to_excel(writer, sheet_name="Parameter_Covariance")
    coordinate_cofactor_df.to_excel(writer, sheet_name="Coordinate_Cofactor")
    coordinate_covariance_df.to_excel(writer, sheet_name="Coordinate_Covariance")
    design_matrix_df.to_excel(writer, sheet_name="Design_Matrix_A", index=False)
    misclosure_df.to_excel(writer, sheet_name="Misclosure_Vector_L", index=False)
    weight_matrix_df.to_excel(writer, sheet_name="Weight_Matrix_W", index=False)
    normal_matrix_df.to_excel(writer, sheet_name="Normal_Matrix_N")
    normal_vector_df.to_excel(writer, sheet_name="Normal_Vector_U")
    iteration_df.to_excel(writer, sheet_name="Iteration_History", index=False)

print("\nEPOCH 0 ADJUSTMENT COMPLETED")
print(f"Converged: {converged} ({len(iteration_records)} iterations)")
print(f"Observations: {n_observations} ({n_directions} directions, {n_distances} distances)")
print(f"Estimated parameters: {n_parameters}; degrees of freedom: {dof}")
print(f"Direction precision: {sigma_dir:.12f} rad ({sigma_dir * 180 / np.pi * 3600:.6f} arcsec)")
print(f"Distance precision: {sigma_dist * 1000:.3f} mm")
print(f"Weighted residual sum: {weighted_residual_sum:.9f}")
print(f"Chi-square limits: {chi2_lower:.9f} to {chi2_upper:.9f}")
print(f"Two-sided p-value: {p_value:.9f}")
print(f"A posteriori variance factor: {ap_f:.9f}")
print(f"Global test: {'PASSED' if passed else 'FAILED'}")
print(f"Bonferroni significant observations: {int(bonferroni_significant.sum())} / {n_observations}")
print(f"Sum of redundancy numbers: {redundancy.sum():.9f}")
print("\nAdjusted coordinates:")
print(adjusted_df.to_string(index=False, float_format=lambda x: f"{x:.6f}"))
print("\nOutputs:")
print(results_path)
print(network_plot_path)
print(ellipse_plot_path)
