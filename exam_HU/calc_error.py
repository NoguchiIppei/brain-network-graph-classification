#!/usr/bin/env python

import sys
import math


class EigenValues:
    def __init__(self, n: int):
        self._n = n  # 総固有値数
        self._eigs = None  # 固有値リスト

    def read_eigs(self, file_name: str):

        self._eigs = [0.0] * self._n

        # assume the data format (k \lambda_k)
        for line in open(file_name, "r"):
            tok = line.split()
            assert len(tok) >= 2

            k = int(tok[0])
            lam = float(tok[1])

            assert 0 <= k <= self._n - 1

            self._eigs[k] = lam

    def calc_error_of_approximated_matrix(self, N: int, c: float):

        assert self._eigs is not None

        eigs_c = [i - c for i in self._eigs]
        sorted_eigs_c = sorted(eigs_c, key=abs, reverse=True)
        eigs_c_unused = sorted_eigs_c[N:]
        squ_eigs_c_unused = [i * i for i in eigs_c_unused]
        error = math.sqrt(sum(squ_eigs_c_unused))

        return error


if __name__ == "__main__":
    n = int(sys.argv[1])  # number of nodes
    N = int(sys.argv[2])  # number of used eigenvalues
    eig_file = sys.argv[3]  # 固有値が保存されているファイルの名前
    c = float(sys.argv[4])  # 固有値をシフトする量

    eigs = EigenValues(n)
    eigs.read_eigs(eig_file)
    error = eigs.calc_error_of_approximated_matrix(N, c)

    print(error)  # 近似誤差
