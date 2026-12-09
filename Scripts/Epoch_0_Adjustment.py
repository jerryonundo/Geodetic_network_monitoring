# @author: Jeremy

import os
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from scipy.stats import chi2
import math

# Project folder
PROJECT_ROOT = r"C:\Users\cw_21\OneDrive\Desktop\Projects\GEODESY\Deformation"
INPUT_DIR = os.path.join(PROJECT_ROOT, "Datasets", "Zero_epoch")
OUTPUT_DIR = os.path.join(PROJECT_ROOT, "Outputs", "Epoch_0")
os.makedirs(OUTPUT_DIR, exist_ok=True)

# Load Epoch 0 data
coordinates_path = os.path.join(INPUT_DIR, "epoch_0_approx_coord.xlsx")
directions_path = os.path.join(INPUT_DIR, "epoch_0_directions.xlsx")
distances_path = os.path.join(INPUT_DIR, "epoch_0_measured_distances.xlsx")
coords_df = pd.read_excel(coordinates_path)
directions_df = pd.read_excel(directions_path)
distances_df = pd.read_excel(distances_path)

# Plot the Stations
print("\nGenerating The Network Geometry...")
fig, ax = plt.subplots(figsize=(12, 10))
ax.set_title("2D Geodetic Network", fontsize=14, pad=20)
ax.set_xlabel("X (m)", fontsize=12)
ax.set_ylabel("Y (m)", fontsize=12)
ax.grid(True, linestyle='--', alpha=0.7)
ax.axis('equal')

# Plot all stations and connect them to form a network
for i, row in coords_df.iterrows():
    x, y = row['X'], row['Y']
    point_id = int(row['Point'])

    # Datum points (1, 4, 11)
    if point_id in [1, 4, 11]:
        ax.add_patch(
            patches.Rectangle(
                (x - 0.35, y - 0.35), 0.5, 0.5,
                linewidth=2, edgecolor='green', facecolor='none'
            )
        )
        ax.text(x + 0.5, y + 0.5, f"P{point_id}\n(Datum)", fontsize=10, color='blue', fontweight='bold')
    else:
        ax.plot(x, y, 'go', markersize=8)
        ax.text(x + 0.5, y + 0.5, f"P{point_id}", fontsize=10, color='black')

# Connect all points to form an interconnected network
for i, row1 in coords_df.iterrows():
    x1, y1 = row1['X'], row1['Y']
    for j, row2 in coords_df.iterrows():
        if j > i:
            x2, y2 = row2['X'], row2['Y']
            ax.plot([x1, x2], [y1, y2], color='gray', linewidth=0.5, linestyle='--', alpha=0.6)

# Highlight datum (points 1, 4, 11)
datum_coords = coords_df[coords_df['Point'].isin([1, 4, 11])].sort_values(by='Point')[['X', 'Y']]
x_datum = datum_coords['X'].values
y_datum = datum_coords['Y'].values
ax.plot([x_datum[0], x_datum[1]], [y_datum[0], y_datum[1]], color='red', linewidth=2, label='Datum Lines')
ax.plot([x_datum[1], x_datum[2]], [y_datum[1], y_datum[2]], color='red', linewidth=2)
ax.plot([x_datum[2], x_datum[0]], [y_datum[2], y_datum[0]], color='red', linewidth=2)

# Add legend
legend_elements = [
    Line2D([0], [0], marker='o', color='w', label='Non-Datum Points',
           markerfacecolor='green', markeredgecolor='black', markersize=8),
    patches.Rectangle((0, 0), 1, 1, edgecolor='green', facecolor='none',
                      linewidth=2, label='Datum Points'),
    Line2D([0], [0], color='red', lw=2, label='Datum Lines'),
    Line2D([0], [0], color='gray', lw=1, linestyle='--', alpha=0.6, label='Network Connections'),
]

ax.legend(handles=legend_elements, loc='lower right', fontsize=9)
ax.set_xlim(min(coords_df['X']) - 5, max(coords_df['X']) + 5)
ax.set_ylim(min(coords_df['Y']) - 5, max(coords_df['Y']) + 5)

plt.tight_layout()
network_plot_path = os.path.join(OUTPUT_DIR, "Epoch_0_Network_Geometry.png")
plt.savefig(network_plot_path, dpi=300, bbox_inches="tight")
plt.show()

# Prepare coordinate dictionary and point indexing
coord_dict = coords_df.set_index('Point')[['X', 'Y']].to_dict('index')
unique_points = sorted(coord_dict.keys())
point_index_map = {pt: i for i, pt in enumerate(unique_points)}
# Observation variances
sigma_dir = 0.00004848  # radians
sigma_dist = 0.0005     # meters
# Design Matrix A and Misclosure Vector L
A_list = []
L_list = []
# Track current station
current_station = None
station_first_obsr = None
station_first_calc = None
print("\n Processing Direction Observations:")
for idx, row in directions_df.iterrows():
    from_pt = row['Stand point']
    to_pt = row['Target point']
    theta_obsr = row['Direction']

    Xs, Ys = coord_dict[from_pt]['X'], coord_dict[from_pt]['Y']
    Xt, Yt = coord_dict[to_pt]['X'], coord_dict[to_pt]['Y']

    dx = Xt - Xs
    dy = Yt - Ys
    r2 = dx**2 + dy**2
    # computation of azimuth(theoretical)
    theta_calc = np.arctan2(dy, dx)
    if theta_calc < 0:
        theta_calc += (2 * np.pi)
    if from_pt != current_station:
        # New station
        current_station = from_pt
        station_first_obsr = theta_obsr
        station_first_calc = theta_calc
    # Relative differences
    relative_obs = (theta_obsr - station_first_obsr + 2*np.pi) % (2*np.pi)
    relative_calc = (theta_calc - station_first_calc + 2*np.pi) % (2*np.pi)
    delta_theta = (relative_obs - relative_calc)
    # Append misclosure
    L_list.append(delta_theta)
    # Partial derivatives (∂θ/∂X, ∂θ/∂Y for both station and target)
    dtheta_dXi = dy / r2
    dtheta_dYi = -dx / r2
    dtheta_dXj = -dy / r2
    dtheta_dYj = dx / r2
    # Build A matrix
    row_A = np.zeros(len(unique_points) * 2)
    i = point_index_map[from_pt]
    j = point_index_map[to_pt]
    row_A[2*i] = dtheta_dXi
    row_A[2*i+1] = dtheta_dYi
    row_A[2*j] = dtheta_dXj
    row_A[2*j+1] = dtheta_dYj
    A_list.append(row_A)
# Final matrices
A = np.array(A_list)
L = np.array(L_list).reshape(-1, 1)
# Distances
print("\nProcessing Distance Observations:")
for _, row in distances_df.iterrows():
    from_pt, to_pt, obs = row['Stand point'], row['Target point'], row['Distance']
    i, j = point_index_map[from_pt], point_index_map[to_pt]
    Xi, Yi = coord_dict[from_pt]['X'], coord_dict[from_pt]['Y']
    Xj, Yj = coord_dict[to_pt]['X'], coord_dict[to_pt]['Y']
    dx, dy = Xj - Xi, Yj - Yi
    dist_calcr = np.sqrt(dx**2 + dy**2)
    A_row = np.zeros(2 * len(unique_points))
    A_row[2*i] = -dx/dist_calcr
    A_row[2*i+1] = -dy/dist_calcr
    A_row[2*j] = dx/dist_calcr
    A_row[2*j+1] = dy/dist_calcr
    A_list.append(A_row)
    L_list.append([obs - dist_calcr])
# matrices
A = np.vstack(A_list)
L = np.vstack(L_list)
W = np.diag([1 / sigma_dir**2] * len(directions_df) + [1 / sigma_dist**2] * len(distances_df))
# Constrained adjustment
fixed_points = [1, 4, 11]
fixed_indices = []
for pt in fixed_points:
    idx = point_index_map[pt]
    fixed_indices.extend([2*idx, 2*idx+1])
all_indices = list(range(2 * len(unique_points)))
unknown_indices = [i for i in all_indices if i not in fixed_indices]
A_reduced = A[:, unknown_indices]
# Normal equations solution
N = A_reduced.T @ W @ A_reduced
U = A_reduced.T @ W @ L
delta_X = np.linalg.solve(N, U)
full_delta = np.zeros((2 * len(unique_points), 1))
for i, idx in enumerate(unknown_indices):
    full_delta[idx] = delta_X[i]
# Adjusted coordinates
ref = coords_df.copy()
ref['X_ref'] = ref.apply(lambda r: r['X'] + full_delta[2*point_index_map[r['Point']]][0], axis=1)
ref['Y_ref'] = ref.apply(lambda r: r['Y'] + full_delta[2*point_index_map[r['Point']]+1][0], axis=1)
# Residuals and Variance Factor
V = A @ full_delta - L
dof = len(L) - len(unknown_indices)
# Weighted residual sum and a posteriori variance factor
weighted_residual_sum = float((V.T @ W @ V)[0, 0])
ap_f = weighted_residual_sum / dof

# Global chi-square test of the a priori stochastic model
alpha = 0.05
chi2_lower = chi2.ppf(alpha / 2, dof)
chi2_upper = chi2.ppf(1 - alpha / 2, dof)

# Test the weighted residual sum directly. Dividing this quantity by
# ap_f would make the statistic equal to dof by construction.
test_statistic = weighted_residual_sum
passed = chi2_lower < test_statistic < chi2_upper

print("\n Chi-square lower critical value:")
print(chi2_lower)
print("\n Chi-square upper critical value:")
print(chi2_upper)
print("\n Weighted sum of squared residuals (test statistic):",
      round(test_statistic, 4))
print("\n A posteriori variance factor:", round(ap_f, 6))
print("Global model test:", "PASSED" if passed else "FAILED")
# Covariance Matrix of Unknowns
Qxx = np.linalg.inv(N)
Cov_unknowns = ap_f * Qxx
# Standard Deviations and Error Ellipses
std_X, std_Y, ellipses = [], [], []
for i in range(len(unique_points)):
    if i in [point_index_map[pt] for pt in fixed_points]:
        std_X.append(0)
        std_Y.append(0)
        ellipses.append((0, 0, 0))
    else:
        idx = unknown_indices.index(2*i)
        idy = unknown_indices.index(2*i+1)
        Q_sub = Cov_unknowns[[idx, idy], :][:, [idx, idy]]
        # Eigen decomposition for semi-major and semi-minor axes
        vals, vecs = np.linalg.eigh(Q_sub)
        a = np.sqrt(vals[1]) * 2.4477  # 95% confidence
        b = np.sqrt(vals[0]) * 2.4477
        angle = np.arctan2(vecs[1, 1], vecs[0, 1])
        std_X.append(np.sqrt(Q_sub[0, 0]))
        std_Y.append(np.sqrt(Q_sub[1, 1]))
        ellipses.append((a, b, angle))
# Ref DataFrame
ref['σX'] = std_X
ref['σY'] = std_Y
ref['RMSE_total'] = np.sqrt(ref['σX']**2 + ref['σY']**2)
# Output Results
print("\n Refence Network Adjusted Coordinates and Standard Deviations:")
print(ref[['Point', 'X_ref', 'Y_ref', 'σX', 'σY', 'RMSE_total']].to_string(index=False))
# Standard Error Ellipses plot
fig, ax = plt.subplots(figsize=(10, 8))
scale_factor = 200
for i, row in ref.iterrows():
    x, y = row['X_ref'], row['Y_ref']
    a, b, theta = ellipses[i]
    if row['Point'] in [1, 4, 11]:  # Datum points
        ax.add_patch(
            patches.Rectangle(
                (x - 0.25, y - 0.25), 0.5, 0.5,
                linewidth=2, edgecolor='black', facecolor='none'
            )
        )
        ax.text(x + 0.3, y + 0.3, f"P{int(row['Point'])}", fontsize=9, color='black')
    else:
        ax.plot(x, y, 'ko')
        ax.text(x + 0.5, y + 0.5, f"P{int(row['Point'])}", fontsize=9)

    if a > 0 and b > 0:
        ellipse = patches.Ellipse(
            (x, y),
            width=2 * a * scale_factor,
            height=2 * b * scale_factor,
            angle=np.degrees(theta),
            edgecolor='blue',
            facecolor='none',
            linewidth=1
        )
        ax.add_patch(ellipse)

ax.set_title("Standard Error Ellipses (Scaled ×200)")
ax.set_xlabel("X (m)")
ax.set_ylabel("Y (m)")
ax.grid(True)
ax.axis('equal')
plt.tight_layout()
plot_path = os.path.join(OUTPUT_DIR, "Epoch_0_Standard_Error_Ellipses.png")
plt.savefig(plot_path, dpi=300, bbox_inches="tight")
plt.show()

# Export all adjustment products already computed by the original script.
# This section only organises existing results; it does not alter the adjustment.

# Coordinate corrections
corrections_df = pd.DataFrame({
    "Point": unique_points,
    "dX": [full_delta[2 * point_index_map[p], 0] for p in unique_points],
    "dY": [full_delta[2 * point_index_map[p] + 1, 0] for p in unique_points]
})

# Observation residuals, retaining the original observation ordering.
direction_residual_df = pd.DataFrame({
    "Observation_Index": np.arange(1, len(directions_df) + 1),
    "Stand_point": directions_df["Stand point"].values,
    "Target_point": directions_df["Target point"].values,
    "Observed_Direction": directions_df["Direction"].values,
    "Residual": V[:len(directions_df), 0]
})
distance_residual_df = pd.DataFrame({
    "Observation_Index": np.arange(1, len(distances_df) + 1),
    "Stand_point": distances_df["Stand point"].values,
    "Target_point": distances_df["Target point"].values,
    "Observed_Distance": distances_df["Distance"].values,
    "Residual": V[len(directions_df):, 0]
})
residuals_df = pd.concat([
    direction_residual_df.assign(Observation_Type="Direction"),
    distance_residual_df.assign(Observation_Type="Distance")
], ignore_index=True, sort=False)

# Statistical summary: values are taken directly from the original calculations.
weighted_residual_sum = float((V.T @ W @ V)[0, 0])
statistics_df = pd.DataFrame([
    {"Statistic": "Epoch", "Value": "Epoch_0"},
    {"Statistic": "Direction observations", "Value": len(directions_df)},
    {"Statistic": "Distance observations", "Value": len(distances_df)},
    {"Statistic": "Total observations", "Value": len(L)},
    {"Statistic": "Unknown coordinate components", "Value": len(unknown_indices)},
    {"Statistic": "Degrees of freedom", "Value": dof},
    {"Statistic": "Weighted residual sum", "Value": weighted_residual_sum},
    {"Statistic": "A posteriori variance factor", "Value": ap_f},
    {"Statistic": "Weighted sum of squared residuals (chi-square test statistic)", "Value": float(test_statistic)},
    {"Statistic": "Lower chi-square critical value", "Value": float(chi2_lower)},
    {"Statistic": "Upper chi-square critical value", "Value": float(chi2_upper)},
    {"Statistic": "Global model test result", "Value": "PASSED" if passed else "FAILED"},
    {"Statistic": "Significance level", "Value": alpha},
    {"Statistic": "Direction standard deviation (rad)", "Value": sigma_dir},
    {"Statistic": "Distance standard deviation (m)", "Value": sigma_dist},
    {"Statistic": "Fixed datum points", "Value": str(fixed_points)}
])

# Cofactor and covariance matrices, with coordinate-component labels.
unknown_labels = []
for pt in unique_points:
    if pt not in fixed_points:
        unknown_labels.extend([f"P{pt}_X", f"P{pt}_Y"])
cofactor_df = pd.DataFrame(Qxx, index=unknown_labels, columns=unknown_labels)
covariance_df = pd.DataFrame(Cov_unknowns, index=unknown_labels, columns=unknown_labels)
cofactor_df.index.name = "Coordinate_Component"
covariance_df.index.name = "Coordinate_Component"

# Coordinate standard deviations and 95% error-ellipse parameters.
precision_df = pd.DataFrame({
    "Point": unique_points,
    "Sigma_X": std_X,
    "Sigma_Y": std_Y,
    "RMSE_total": np.sqrt(np.array(std_X)**2 + np.array(std_Y)**2)
})
ellipse_df = pd.DataFrame({
    "Point": unique_points,
    "Semi_major_95": [e[0] for e in ellipses],
    "Semi_minor_95": [e[1] for e in ellipses],
    "Orientation_rad": [e[2] for e in ellipses],
    "Orientation_deg": [np.degrees(e[2]) for e in ellipses]
})

# Export design and adjustment matrices as supplementary computational records.
design_matrix_df = pd.DataFrame(A)
misclosure_vector_df = pd.DataFrame({"Misclosure": L[:, 0]})
weight_matrix_df = pd.DataFrame(W)
normal_matrix_df = pd.DataFrame(N)
normal_vector_df = pd.DataFrame({"Normal_Equation_Vector": U[:, 0]})

results_path = os.path.join(OUTPUT_DIR, "Epoch_0_Adjustment_Results.xlsx")
with pd.ExcelWriter(results_path, engine="openpyxl") as writer:
    ref.to_excel(writer, sheet_name="Adjusted_Coordinates", index=False)
    statistics_df.to_excel(writer, sheet_name="Statistical_Results", index=False)
    corrections_df.to_excel(writer, sheet_name="Coordinate_Corrections", index=False)
    residuals_df.to_excel(writer, sheet_name="Observation_Residuals", index=False)
    direction_residual_df.to_excel(writer, sheet_name="Direction_Residuals", index=False)
    distance_residual_df.to_excel(writer, sheet_name="Distance_Residuals", index=False)
    cofactor_df.to_excel(writer, sheet_name="Cofactor_Matrix")
    covariance_df.to_excel(writer, sheet_name="Covariance_Matrix")
    precision_df.to_excel(writer, sheet_name="Coordinate_Std_Dev", index=False)
    ellipse_df.to_excel(writer, sheet_name="95_Percent_Error_Ellipses", index=False)
    design_matrix_df.to_excel(writer, sheet_name="Design_Matrix_A", index=False)
    misclosure_vector_df.to_excel(writer, sheet_name="Misclosure_Vector_L", index=False)
    weight_matrix_df.to_excel(writer, sheet_name="Weight_Matrix_W", index=False)
    normal_matrix_df.to_excel(writer, sheet_name="Normal_Matrix_N", index=False)
    normal_vector_df.to_excel(writer, sheet_name="Normal_Vector_U", index=False)

print("\\nEpoch 0 outputs saved:")
print(results_path)
print(network_plot_path)
print(plot_path)
