import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from scipy.stats import chi2

# Instrumental precisions and datum
SIGMA_DIR = 0.000004848  # 1 arcsecond, radians
SIGMA_DIST = 0.0005      # 0.5 mm, metres
FIXED_POINTS = [1, 4, 11]
ALPHA = 0.05
ELLIPSE_SCALE = 200


def azimuth_and_derivatives(coords, station, target):
    xs, ys = coords[station]
    xt, yt = coords[target]
    dx, dy = xt - xs, yt - ys
    r2 = dx*dx + dy*dy
    if r2 <= 0:
        raise ValueError(f'Zero-length direction sight: {station} -> {target}')
    az = np.arctan2(dy, dx) % (2*np.pi)
    # Derivative of absolute azimuth with respect to [Xs,Ys,Xt,Yt]
    row = np.zeros(2*len(POINTS))
    si, ti = POINT_INDEX[station], POINT_INDEX[target]
    row[2*si] = dy/r2
    row[2*si+1] = -dx/r2
    row[2*ti] = -dy/r2
    row[2*ti+1] = dx/r2
    return az, row


def angle_difference(a, b):
    return (a - b + np.pi) % (2*np.pi) - np.pi


def run_adjustment(epoch_label, coordinates_path, directions_path, distances_path, output_dir):
    global POINTS, POINT_INDEX
    os.makedirs(output_dir, exist_ok=True)
    coords_df = pd.read_excel(coordinates_path)
    directions_df = pd.read_excel(directions_path)
    distances_df = pd.read_excel(distances_path)

    required_coord = {'Point', 'X', 'Y'}
    required_dir = {'Stand point', 'Target point', 'Direction'}
    required_dist = {'Stand point', 'Target point', 'Distance'}
    for frame, required, label in [(coords_df, required_coord, 'coordinates'),
                                   (directions_df, required_dir, 'directions'),
                                   (distances_df, required_dist, 'distances')]:
        missing = required - set(frame.columns)
        if missing:
            raise ValueError(f'{label} workbook is missing columns: {sorted(missing)}')

    coords_df = coords_df.copy()
    coords_df['Point'] = pd.to_numeric(coords_df['Point'])
    POINTS = sorted(coords_df['Point'].tolist())
    POINT_INDEX = {p:i for i,p in enumerate(POINTS)}
    coords = {row.Point:(float(row.X), float(row.Y)) for row in coords_df.itertuples()}
    if any(p not in POINT_INDEX for p in FIXED_POINTS):
        raise ValueError(f'Fixed datum points {FIXED_POINTS} are not all present.')

    # Build relative-direction observations station by station.
    # The first direction at each station is the reference and is not itself an observation.
    A_dir, L_dir, direction_blocks = [], [], []
    for station, group in directions_df.groupby('Stand point', sort=False):
        rows = [r for _, r in group.iterrows()]
        if len(rows) < 2:
            continue
        ref = rows[0]
        ref_target = ref['Target point']
        ref_obs = float(ref['Direction'])
        ref_az, ref_deriv = azimuth_and_derivatives(coords, station, ref_target)
        block_rows, block_misclosures = [], []
        for obsrow in rows[1:]:
            target = obsrow['Target point']
            observed = float(obsrow['Direction'])
            az, deriv = azimuth_and_derivatives(coords, station, target)
            # Relative direction: (target azimuth - reference azimuth).
            block_rows.append(deriv - ref_deriv)
            observed_relative = angle_difference(observed, ref_obs)
            calculated_relative = angle_difference(az, ref_az)
            block_misclosures.append(angle_difference(observed_relative, calculated_relative))
        A_dir.extend(block_rows)
        L_dir.extend(block_misclosures)
        # Covariance of (d_i-d_ref): sigma^2 * (I + 11^T).
        m = len(block_rows)
        direction_blocks.append((len(A_dir)-m, len(A_dir),
                                 SIGMA_DIR**2 * (np.eye(m) + np.ones((m,m)))))

    A_dist, L_dist = [], []
    for _, row in distances_df.iterrows():
        s, t, observed = row['Stand point'], row['Target point'], float(row['Distance'])
        xs, ys = coords[s]
        xt, yt = coords[t]
        dx, dy = xt-xs, yt-ys
        dist = float(np.hypot(dx,dy))
        if dist <= 0:
            raise ValueError(f'Zero-length distance: {s} -> {t}')
        ar = np.zeros(2*len(POINTS))
        si, ti = POINT_INDEX[s], POINT_INDEX[t]
        ar[2*si], ar[2*si+1] = -dx/dist, -dy/dist
        ar[2*ti], ar[2*ti+1] = dx/dist, dy/dist
        A_dist.append(ar)
        L_dist.append(observed-dist)

    A_dir = np.asarray(A_dir, dtype=float)
    L_dir = np.asarray(L_dir, dtype=float).reshape(-1,1)
    A_dist = np.asarray(A_dist, dtype=float)
    L_dist = np.asarray(L_dist, dtype=float).reshape(-1,1)
    A = np.vstack([A_dir, A_dist])
    L = np.vstack([L_dir, L_dist])

    # Full weight matrix: correlated relative directions by station, independent distances.
    n_dir, n_dist = len(L_dir), len(L_dist)
    W = np.zeros((n_dir+n_dist, n_dir+n_dist), dtype=float)
    for start, end, covariance in direction_blocks:
        W[start:end, start:end] = np.linalg.inv(covariance)
    if n_dist:
        W[n_dir:, n_dir:] = np.eye(n_dist) / SIGMA_DIST**2

    fixed_indices = []
    for p in FIXED_POINTS:
        k = POINT_INDEX[p]
        fixed_indices.extend([2*k, 2*k+1])
    unknown_indices = [i for i in range(2*len(POINTS)) if i not in fixed_indices]
    A_reduced = A[:, unknown_indices]
    N = A_reduced.T @ W @ A_reduced
    U = A_reduced.T @ W @ L
    if np.linalg.matrix_rank(N) < N.shape[0]:
        raise np.linalg.LinAlgError('Reduced normal matrix is rank deficient.')
    delta = np.linalg.solve(N, U)
    full_delta = np.zeros((2*len(POINTS),1))
    full_delta[unknown_indices,0] = delta[:,0]

    adjusted = coords_df.copy()
    adjusted['X_adjusted'] = [float(coords[p][0] + full_delta[2*POINT_INDEX[p],0]) for p in adjusted['Point']]
    adjusted['Y_adjusted'] = [float(coords[p][1] + full_delta[2*POINT_INDEX[p]+1,0]) for p in adjusted['Point']]
    adjusted['dX'] = [float(full_delta[2*POINT_INDEX[p],0]) for p in adjusted['Point']]
    adjusted['dY'] = [float(full_delta[2*POINT_INDEX[p]+1,0]) for p in adjusted['Point']]

    V = A @ full_delta - L
    dof = len(L) - len(unknown_indices)
    if dof <= 0:
        raise ValueError(f'Non-positive degrees of freedom: {dof}')
    weighted_residual_sum = float((V.T @ W @ V)[0,0])
    variance_factor = weighted_residual_sum / dof
    chi_lower = float(chi2.ppf(ALPHA/2, dof))
    chi_upper = float(chi2.ppf(1-ALPHA/2, dof))
    test_passed = chi_lower <= weighted_residual_sum <= chi_upper

    Qxx = np.linalg.inv(N)
    Cov = variance_factor * Qxx
    std_rows, ellipse_rows = [], []
    ellipse_map = {}
    for p in POINTS:
        k = POINT_INDEX[p]
        if 2*k in unknown_indices:
            j = unknown_indices.index(2*k)
            sub = Cov[j:j+2,j:j+2]
            # Ensure the 2x2 block follows X,Y order.
            ix, iy = unknown_indices.index(2*k), unknown_indices.index(2*k+1)
            sub = Cov[np.ix_([ix,iy],[ix,iy])]
            vals, vecs = np.linalg.eigh(sub)
            vals = np.maximum(vals, 0)
            a = float(np.sqrt(vals[1]) * np.sqrt(chi2.ppf(0.95,2)))
            b = float(np.sqrt(vals[0]) * np.sqrt(chi2.ppf(0.95,2)))
            angle = float(np.arctan2(vecs[1,1], vecs[0,1]))
            sx, sy = float(np.sqrt(max(sub[0,0],0))), float(np.sqrt(max(sub[1,1],0)))
        else:
            sub = np.zeros((2,2)); a=b=angle=sx=sy=0.0
        ellipse_map[p] = (a,b,angle)
        std_rows.append({'Point':p,'Sigma_X':sx,'Sigma_Y':sy,'RMSE_total':float(np.hypot(sx,sy))})
        ellipse_rows.append({'Point':p,'Semi_major_95':a,'Semi_minor_95':b,'Orientation_rad':angle})

    residual_rows = []
    for i, val in enumerate(V[:,0]):
        residual_rows.append({'Observation_Index':i+1,'Type':'Direction' if i<n_dir else 'Distance',
                              'Residual':float(val)})
    stats = pd.DataFrame([
        {'Statistic':'Epoch','Value':epoch_label},
        {'Statistic':'Direction observations (independent relative)','Value':n_dir},
        {'Statistic':'Distance observations','Value':n_dist},
        {'Statistic':'Unknown coordinate components','Value':len(unknown_indices)},
        {'Statistic':'Degrees of freedom','Value':dof},
        {'Statistic':'Weighted residual sum (chi-square statistic)','Value':weighted_residual_sum},
        {'Statistic':'Lower chi-square critical value (2.5%)','Value':chi_lower},
        {'Statistic':'Upper chi-square critical value (97.5%)','Value':chi_upper},
        {'Statistic':'Global model test','Value':'PASSED' if test_passed else 'FAILED'},
        {'Statistic':'A posteriori variance factor','Value':variance_factor},
        {'Statistic':'Significance level','Value':ALPHA},
        {'Statistic':'Direction sigma (rad)','Value':SIGMA_DIR},
        {'Statistic':'Distance sigma (m)','Value':SIGMA_DIST},
        {'Statistic':'Fixed points','Value':str(FIXED_POINTS)},
    ])

    # Coordinate correction and residual tables.
    corrections = pd.DataFrame({'Coordinate_Component':[f'{p}_{axis}' for p in POINTS for axis in ('X','Y')],
                                'Correction':[float(full_delta[2*POINT_INDEX[p]+q,0]) for p in POINTS for q in (0,1)]})
    residual_df = pd.DataFrame(residual_rows)
    direction_residuals = residual_df[residual_df.Type=='Direction'].copy()
    distance_residuals = residual_df[residual_df.Type=='Distance'].copy()
    std_df = pd.DataFrame(std_rows)
    ellipse_df = pd.DataFrame(ellipse_rows)
    with pd.ExcelWriter(os.path.join(output_dir, f'{epoch_label}_Adjustment_Results.xlsx'), engine='openpyxl') as writer:
        adjusted.to_excel(writer, sheet_name='Adjusted_Coordinates', index=False)
        stats.to_excel(writer, sheet_name='Statistical_Results', index=False)
        corrections.to_excel(writer, sheet_name='Coordinate_Corrections', index=False)
        residual_df.to_excel(writer, sheet_name='Observation_Residuals', index=False)
        pd.DataFrame(Qxx).to_excel(writer, sheet_name='Cofactor_Matrix', index=False)
        pd.DataFrame(Cov).to_excel(writer, sheet_name='Covariance_Matrix', index=False)
        std_df.to_excel(writer, sheet_name='Coordinate_Std_Dev', index=False)
        ellipse_df.to_excel(writer, sheet_name='95_Percent_Error_Ellipses', index=False)
        direction_residuals.to_excel(writer, sheet_name='Direction_Residuals', index=False)
        distance_residuals.to_excel(writer, sheet_name='Distance_Residuals', index=False)

    # Standard error ellipse figure.
    fig, ax = plt.subplots(figsize=(10,8))
    for _, row in adjusted.iterrows():
        p = row['Point']; x=row['X_adjusted']; y=row['Y_adjusted']
        if p in FIXED_POINTS:
            ax.add_patch(patches.Rectangle((x-0.25,y-0.25),0.5,0.5,linewidth=2,edgecolor='black',facecolor='none'))
        else:
            ax.plot(x,y,'ko')
        ax.text(x+0.3,y+0.3,f'P{int(p)}',fontsize=9)
        a,b,ang=ellipse_map[p]
        if a>0 and b>0:
            ax.add_patch(patches.Ellipse((x,y),2*a*ELLIPSE_SCALE,2*b*ELLIPSE_SCALE,
                                         angle=np.degrees(ang),edgecolor='blue',facecolor='none',linewidth=1))
    ax.set_title(f'{epoch_label} Standard Error Ellipses (Scaled ×200)')
    ax.set_xlabel('X (m)'); ax.set_ylabel('Y (m)'); ax.grid(True); ax.axis('equal')
    plt.tight_layout()
    plot_path=os.path.join(output_dir,f'{epoch_label}_Standard_Error_Ellipses.png')
    plt.savefig(plot_path,dpi=300,bbox_inches='tight')
    plt.close(fig)

    print(f'\\n{epoch_label} completed.')
    print(f'Independent relative directions: {n_dir}; distances: {n_dist}; dof: {dof}')
    print(f'Weighted residual sum: {weighted_residual_sum:.8f}')
    print(f'A posteriori variance factor: {variance_factor:.8f}')
    print(f'Global model test: {"PASSED" if test_passed else "FAILED"}')
    print(f'Workbook: {os.path.join(output_dir, epoch_label + "_Adjustment_Results.xlsx")}')
    print(f'Ellipse plot: {plot_path}')


if __name__ == '__main__':
    PROJECT_ROOT = r"C:\Users\cw_21\OneDrive\Desktop\Projects\GEODESY\Deformation"
    INPUT_DIR = os.path.join(PROJECT_ROOT, 'Datasets', 'Zero_epoch')
    OUTPUT_DIR = os.path.join(PROJECT_ROOT, 'Outputs', 'Epoch_0')
    run_adjustment(
        'Epoch_0',
        os.path.join(INPUT_DIR, 'epoch_0_approx_coord.xlsx'),
        os.path.join(INPUT_DIR, 'epoch_0_directions.xlsx'),
        os.path.join(INPUT_DIR, 'epoch_0_measured_distances.xlsx'),
        OUTPUT_DIR
    )
