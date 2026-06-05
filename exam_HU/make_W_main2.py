#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
import numpy as np
import cvxpy as cp
import warnings

# 不要な警告を抑制
warnings.filterwarnings("ignore")

# ===================================================================
# Helper Functions
# ===================================================================

def load_grassmann_point(file_path):
    try:
        Y = np.load(file_path.strip())
        if Y.ndim != 2: raise ValueError("2次元配列ではありません")
        return Y
    except Exception as e:
        print(f"[Error] Loading {file_path}: {e}", file=sys.stderr)
        return None

# ===================================================================
# 1. LogMap
# ===================================================================

def log_map_grassmann_prop3_7(Y0: np.ndarray, Y1: np.ndarray) -> np.ndarray:
    n, k = Y0.shape
    try:
        Psi, s_vec_1, R_Vh = np.linalg.svd(Y1.T @ Y0, full_matrices=False)
        Phi = Psi @ R_Vh
        Y_tilde = Y1 @ Phi
        
        # 射影 (Y0直交成分)
        proj_orth = Y_tilde - Y0 @ (Y0.T @ Y_tilde)
        
        Q, s_vec_2, Vh_2 = np.linalg.svd(proj_orth, full_matrices=False)
        s_vec_2_clipped = np.clip(s_vec_2, -1.0, 1.0)
        Theta_vec = np.arcsin(s_vec_2_clipped)
        Theta_mat = np.diag(Theta_vec)

        Ydot = Q @ Theta_mat @ Vh_2
        return Ydot
    except Exception:
        return None

# ===================================================================
# 2. Sparse Weights (Alpha)
# ===================================================================

def solve_sparse_weights(x_i, X_neighbors, sigma_alpha, i=0):
    k = X_neighbors.shape[1]
    if k == 0: return None

    alpha = cp.Variable(k)
    if x_i.ndim == 1: x_i = x_i.reshape(-1, 1)
    
    x_i_matrix = np.tile(x_i, (1, k))
    distances = np.sqrt(np.sum((X_neighbors - x_i_matrix)**2, axis=0))
    l1_weights = np.exp(distances / sigma_alpha)

    reconstruction_error = cp.sum_squares(x_i.flatten() - X_neighbors @ alpha)
    l1_penalty = cp.sum(cp.multiply(l1_weights, cp.abs(alpha)))
    
    prob = cp.Problem(cp.Minimize(reconstruction_error + l1_penalty), [cp.sum(alpha) == 1])

    # ソルバーのフォールバック処理
    try:
        prob.solve(solver=cp.OSQP, verbose=False)
    except:
        try:
            prob.solve(solver=cp.SCS, verbose=False)
        except:
            return None

    if prob.status in [cp.OPTIMAL, cp.OPTIMAL_INACCURATE]:
        return alpha.value
    return None

# ===================================================================
# 3. PCA & Theta
# ===================================================================

def calculate_tangent_space_pca(tangent_vectors_list: list, n_components: int):
    try:
        V = np.hstack(tangent_vectors_list)
        N_s = V.shape[1]
        if N_s <= n_components: return None, None

        mean_vector = np.mean(V, axis=1, keepdims=True)
        V_centered = V - mean_vector
        
        # SVDで主成分分析
        U, S, Vh = np.linalg.svd(V_centered, full_matrices=False)
        return U[:, :n_components], mean_vector
    except:
        return None, None

def calculate_angle_to_subspace(vector: np.ndarray, subspace_basis: np.ndarray):
    proj = subspace_basis @ (subspace_basis.T @ vector)
    n_proj = np.linalg.norm(proj)
    n_vec = np.linalg.norm(vector)
    if n_vec < 1e-15: return 0.0
    return np.arccos(np.clip(n_proj / n_vec, -1.0, 1.0))

# ===================================================================
# Main
# ===================================================================

def main():
    # --- 1. 入力処理 (Stdin) ---
    if sys.stdin.isatty():
        print("Usage: ls *.npy | python unified_make_W_pipe.py [n_neighbors] [pca_dim] [sigma_alpha] [sigma_theta]", file=sys.stderr)
        sys.exit(1)

    file_paths = [line.strip() for line in sys.stdin if line.strip()]
    if not file_paths: sys.exit(1)

    # --- 2. パラメータ解析 (Args) ---
    # デフォルト値
    N_NEIGHBORS = -1
    PCA_COMPONENTS = 2
    SIGMA_ALPHA = 1.0
    SIGMA_THETA = 1.0

    # sys.argv[0] はスクリプト名。入力ファイル引数はなくなったので argv[1] からパラメータ
    if len(sys.argv) >= 2: N_NEIGHBORS = int(sys.argv[1])
    if len(sys.argv) >= 3: PCA_COMPONENTS = int(sys.argv[2])
    if len(sys.argv) >= 4: SIGMA_ALPHA = float(sys.argv[3])
    if len(sys.argv) >= 5: SIGMA_THETA = float(sys.argv[4])

    # --- 3. データロード ---
    all_data = []
    for fpath in file_paths:
        Y = load_grassmann_point(fpath)
        if Y is not None: all_data.append(Y)
    
    N_POINTS = len(all_data)
    if N_POINTS < 2: sys.exit(1)
    
    N_DIM, K_DIM = all_data[0].shape
    print(f"[Info] Loaded {N_POINTS} points (N={N_DIM}, K={K_DIM})", file=sys.stderr)
    print(f"[Params] k-NN={N_NEIGHBORS}, PCA={PCA_COMPONENTS}, SigA={SIGMA_ALPHA}, SigT={SIGMA_THETA}", file=sys.stderr)

    vec_dim = N_DIM * K_DIM
    all_alphas = np.zeros((N_POINTS, N_POINTS))
    all_thetas = np.zeros((N_POINTS, N_POINTS))

    # --- 4. 計算ループ ---
    for i in range(N_POINTS):
        print(f"[Progress] Point {i+1}/{N_POINTS}", file=sys.stderr, end="\r")
        Y_i = all_data[i]

        # 近傍選択 (簡易距離)
        target_indices = [j for j in range(N_POINTS) if j != i]
        if 0 < N_NEIGHBORS < N_POINTS - 1:
            sims = [(j, np.linalg.norm(Y_i.T @ all_data[j])) for j in target_indices]
            sims.sort(key=lambda x: x[1], reverse=True)
            target_indices = [x[0] for x in sims[:N_NEIGHBORS]]

        # LogMap
        tangents = []
        valid_idx = []
        for j in target_indices:
            v = log_map_grassmann_prop3_7(Y_i, all_data[j])
            if v is not None:
                tangents.append(v.flatten().reshape(-1, 1))
                valid_idx.append(j)

        if not tangents: continue

        # Sparse Coding
        X_mat = np.hstack(tangents)
        origin = np.zeros((vec_dim, 1))
        alpha = solve_sparse_weights(origin, X_mat, SIGMA_ALPHA, i)

        if alpha is not None:
            for k, real_j in enumerate(valid_idx):
                all_alphas[i, real_j] = alpha[k]

        # PCA & Theta
        # データ点数が少ない場合の安全策
        safe_pca_dim = min(PCA_COMPONENTS, len(valid_idx) - 1)
        if safe_pca_dim > 0:
            basis, _ = calculate_tangent_space_pca(tangents, safe_pca_dim)
            if basis is not None:
                for k, real_j in enumerate(valid_idx):
                    all_thetas[i, real_j] = calculate_angle_to_subspace(tangents[k], basis)

    print("", file=sys.stderr) # 改行

    # --- 5. W行列構築 ---
    W = np.zeros((N_POINTS, N_POINTS))
    for i in range(N_POINTS):
        for j in range(i + 1, N_POINTS):
            a_ij = all_alphas[i, j]
            a_ji = all_alphas[j, i]
            
            # 双方向ゼロならスキップ
            if abs(a_ij) < 1e-9 and abs(a_ji) < 1e-9: continue

            # Alpha項
            term_alpha = np.exp(np.abs(a_ij) + np.abs(a_ji))
            
            # Theta項 (存在する場合のみ)
            t_ij = all_thetas[i, j]
            t_ji = all_thetas[j, i]
            
            sum_theta = 0.0
            cnt = 0
            if t_ij > 1e-9: sum_theta += t_ij; cnt += 1
            if t_ji > 1e-9: sum_theta += t_ji; cnt += 1
            
            term_theta = 1.0
            if cnt > 0:
                term_theta = np.exp(-sum_theta / SIGMA_THETA)

            val = term_alpha * term_theta
            W[i, j] = val
            W[j, i] = val

    # --- 6. 出力 (標準出力へ数値のみ) ---
    np.savetxt(sys.stdout, W, fmt='%.8e')

if __name__ == '__main__':
    main()
