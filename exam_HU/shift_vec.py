#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from __future__ import annotations

import sys
import numpy as np
from typing import Any

from top_k_key import TopKKey


class ApproximatedMatrix():
    '''
    This class is to manage the information of approximated matrix.
    The approximated matrix is made from the eigenvalues and eigenvectors
    '''
    def __init__(self):
        self._n = -1
        self._eigs = []
        self._vecs = []
        self._used_indexes = set()
        self._rank = -1
        self._shift_val = -1
        # self._M_app = None

    def read_eigs(self, eig_file: str):
        eigs = dict()
        with open(eig_file, 'r') as f:
            for line in f.readlines():
                tok = line.split()
                if len(tok) < 2:
                    continue
                k = int(tok[0]) 
                lam = float(tok[1])
                eigs[k] = lam

        self._n = len(eigs)
        self._eigs = [0] * self._n
        for k in range(self._n):
            self._eigs[k] = eigs[k]

    def read_vecs(self, vec_file: str):
        assert self._n != -1
        self._vecs = [None] * self._n

        with open(vec_file, 'r') as f:
            for line in f.readlines():
                tok = line.split()
                if len(tok) < 3:
                    continue
                i = int(tok[0])
                j = int(tok[1])
                ele = float(tok[2])

                if self._vecs[i] is None:
                    # make zero column vector
                    self._vecs[i] = np.zeros((self._n, 1))

                self._vecs[i][j, 0] = ele

    def make_with(self, rank: int, shift_val: float):
        assert 0 < rank <= self._n
        assert shift_val >= 0

        self._rank = rank
        self._shift_val = shift_val
        self.set_used_indexes()

    def set_used_indexes(self):
        assert self._rank != -1
        assert self._shift_val != -1

        if self._rank == self._n:
            self._used_indexes = [i for i in range(self._n)]
        else:
            top_indexes = TopKKey(self._rank)
            for k in range(self._n):
                
                top_indexes.add_key(abs(self._eigs[k] - self._shift_val), k)
            self._used_indexes = top_indexes.get_keys()

    def print_eigs(self):
        # デバッグ用（必要に応じて使用）
        for k in range(self._n):
            if k in self._used_indexes:
                print("USED_EIG:", end=' ')
            else:
                print("UNUSED_EIG:", end=' ')
            print(
                f"k {k} lam {self._eigs[k]} |lam-c| {abs(self._eigs[k]-self._shift_val)}"
            )

    def print_selected_vectors(self):
        """
        選択された固有ベクトルを (k j val) 形式で出力する。
        入力ファイルのフォーマットと互換性を保つ。
        """
        # インデックス順にソートして出力（順序の一貫性のため）
        sorted_indexes = sorted(list(self._used_indexes))
        
        for k in sorted_indexes:
            vec = self._vecs[k]
            # ゼロベクトルでないか確認
            if vec is None:
                continue
                
            for j in range(self._n):
                val = vec[j][0]
                # スパース形式のため、0以外の値を出力
                # (浮動小数点の厳密な0判定に注意が必要であれば abs(val) > 1e-30 等にする)
                if val != 0.0:
                    # k: 固有ベクトルのインデックス (元のIDを維持)
                    # j: 次元のインデックス
                    # val: 値
                    print(f"{k} {j} {val:.18e}")

if __name__ == '__main__':
    # 引数のチェック
    if len(sys.argv) < 5:
        print("Usage: python approximated_matrix.py <eig_file> <vec_file> <rank> <shift_val>", file=sys.stderr)
        sys.exit(1)

    # 1. 引数の取得
    eig_file = sys.argv[1]
    vec_file = sys.argv[2]
    rank = int(sys.argv[3])
    shift_val = float(sys.argv[4])

    # 2. クラスの初期化と読み込み
    app_matrix = ApproximatedMatrix()
    app_matrix.read_eigs(eig_file)
    app_matrix.read_vecs(vec_file)

    # 3. 設定（シフト値に基づいてランク分のベクトルを選択）
    app_matrix.make_with(rank, shift_val)

    # 4. 結果を標準出力へ出力
    app_matrix.print_selected_vectors()
