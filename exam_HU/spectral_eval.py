import sys
import numpy as np
from sklearn.cluster import SpectralClustering
from sklearn.metrics import adjusted_rand_score
from scipy.optimize import linear_sum_assignment

def load_matrix(f):
    if f == '-':
        return np.loadtxt(sys.stdin)
    else:
        return np.loadtxt(f)

def calculate_accuracy(y_true, y_pred):
    """
    予測ラベルと正解ラベルの最適なマッチングを行い、正答率(Accuracy)を計算する。
    """
    y_true = y_true.astype(np.int64)
    y_pred = y_pred.astype(np.int64)
    assert y_pred.size == y_true.size

    # クラスIDの最大値を取得（次元数決定）
    D = max(y_pred.max(), y_true.max()) + 1
    
    # コスト行列（混同行列）を作成
    # w[i, j] = 予測ラベルが i で、正解ラベルが j であるデータの数
    w = np.zeros((D, D), dtype=np.int64)
    for i in range(y_pred.size):
        w[y_pred[i], y_true[i]] += 1
    
    # ハンガリアン法 (linear_sum_assignment) で最適な割り当てを計算
    # scipyの実装は「最小コスト」を探すため、最大化したい場合は負にするか最大値から引く
    # ここではコスト = (最大値 - 一致数) として、一致数を最大化する問題を解く
    cost_matrix = w.max() - w
    row_ind, col_ind = linear_sum_assignment(cost_matrix)
    
    # 最適な割り当てに基づき、正解数を合計
    # w[row, col] がマッチしたペアの数
    matched_count = w[row_ind, col_ind].sum()
    
    return matched_count / y_pred.size, row_ind, col_ind

def main():
    # 引数チェック
    if len(sys.argv) < 4:
        print("Usage: python spectral_eval.py <W_matrix_file or -> <n_clusters> <true_labels.txt>", file=sys.stderr)
        sys.exit(1)

    w_path = sys.argv[1]
    n_clusters = int(sys.argv[2])
    label_path = sys.argv[3]

    # データ読み込み
    W = load_matrix(w_path)
    true_labels = np.loadtxt(label_path, dtype=int)

    # スペクトラルクラスタリング実行
    sc = SpectralClustering(n_clusters=n_clusters, affinity='precomputed', 
                            assign_labels='discretize', random_state=42)
    pred_labels = sc.fit_predict(W)

    # 1. ARI (Adjusted Rand Index) の計算
    ari = adjusted_rand_score(true_labels, pred_labels)

    # 2. Accuracy (正答率) の計算
    acc, row_ind, col_ind = calculate_accuracy(true_labels, pred_labels)

    # --- 結果出力 ---
    print("-" * 30)
    print(f"Evaluation Metrics (N={len(true_labels)})")
    print("-" * 30)
    
    # クラスタ割り当て状況の表示
    print("Cluster Assignments:")
    for k in range(n_clusters):
        # このクラスタに属するメンバーのID
        members = np.where(pred_labels == k)[0]
        print(f"  Cluster {k}: {members.tolist()}")

    print("-" * 30)
    print(f"ARI Score : {ari:.4f}")
    print(f"Accuracy  : {acc:.4f} ({acc*100:.1f}%)")  # ここが最重要！
    print("-" * 30)

    # マッチング詳細（どのクラスタがどのラベルに対応したか）
    # 注: row_indが予測クラスタID、col_indが対応付けられた正解ラベル
    print("[Info] Label Matching (Pred -> True):")
    for r, c in zip(row_ind, col_ind):
        if r < n_clusters: # クラスタ数分だけ表示
            print(f"  Cluster {r} ==> True Label {c}")

if __name__ == '__main__':
    main()
