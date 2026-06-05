#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import sys
import numpy as np

def read_sparse_vectors(stream):
    """
    標準入力などのストリームから 'k j val' 形式のデータを読み込み、
    辞書形式 {(k, j): val} と次元情報を返す
    """
    data = {}
    k_indices = set()
    j_indices = set()

    for line in stream:
        # 空行やコメント行をスキップ
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        
        parts = line.split()
        if len(parts) < 3:
            continue

        try:
            # output format: k(vector_idx) j(dim_idx) val
            k = int(parts[0])
            j = int(parts[1])
            val = float(parts[2])

            data[(k, j)] = val
            k_indices.add(k)
            j_indices.add(j)
        except ValueError:
            continue

    return data, k_indices, j_indices

def main():
    if len(sys.argv) < 2:
        print("Usage: python approximated_matrix.py ... | python make_grassmann_point.py <output_file.npy>", file=sys.stderr)
        sys.exit(1)

    output_file = sys.argv[1]

    # 1. 標準入力からデータを読み込む
    # print("Reading input from stdin...", file=sys.stderr)
    data, k_set, j_set = read_sparse_vectors(sys.stdin)

    if not data:
        print("エラー: 有効なベクトルデータが見つかりませんでした。", file=sys.stderr)
        sys.exit(1)

    # 2. 行列の次元を決定
    # n: 空間の次元 (最大の j + 1)
    # r: ランク (ユニークな k の数)
    n_dim = max(j_set) + 1
    
    # k (ベクトルID) は飛び飛びの値（例: 0, 2, 5...）の可能性があるため、
    # 0 から始まるインデックス (0, 1, 2...) にマッピングする
    sorted_k_list = sorted(list(k_set))
    rank = len(sorted_k_list)
    k_map = {original_k: idx for idx, original_k in enumerate(sorted_k_list)}

    # 3. 密行列 A (n x r) を構築
    A = np.zeros((n_dim, rank))

    for (k, j), val in data.items():
        col_idx = k_map[k]
        A[j, col_idx] = val

    # 4. グラスマン多様体上の点へ変換 (正規直交化)
    # 入力の固有ベクトルは理論上は直交しているはずだが、
    # 数値誤差やデータ形式の問題に備え、QR分解で厳密に Y.T @ Y = I を保証する
    # reducedモード: (n, r) の行列 Q を返す
    Q, R = np.linalg.qr(A, mode='reduced')

    # 5. 結果を保存 (.npy形式)
    np.save(output_file, Q)

    # ログ出力
    print(f"--- Grassmann Point Created ---", file=sys.stderr)
    print(f"Original Rank (k count): {rank}", file=sys.stderr)
    print(f"Dimension (n): {n_dim}", file=sys.stderr)
    print(f"Saved to: {output_file}", file=sys.stderr)
    print(f"Matrix Shape: {Q.shape}", file=sys.stderr)
    
    # 直交性のチェック (確認用)
    ortho_check = np.linalg.norm(Q.T @ Q - np.eye(rank))
    print(f"Orthogonality Error: {ortho_check:.4e}", file=sys.stderr)

if __name__ == '__main__':
    main()
