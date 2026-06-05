#!/usr/bin/env python
# -*- coding: utf-8 -*-
from __future__ import annotations

import sys
import math
import scipy.io

from nstools.graph.graph import Graph
from nstools.stats.graph_stats import GraphStats
from nstools.stats.dat2dist import dat2hist

import numpy as np
from scipy.spatial import distance


class Person():
    def __init__(self, sid):
        self._sid = sid  # id of subject (seed)
        self._dtype = ""  # type of connectome data (aal or shen)
        self._mtype = ""  # type of fMRI(verio or trio or prisma)
        self._sex = ""  # male of female
        self._age = 0
        self._group_no = 0  # 1 or 2

        self._conn = None  # connectome data
        self._g = None  # graph of connectome

    def __lt__(self, other):

        if self._sex == other._sex:
            return self._age < other._age
        else:
            if self._sex == "male":
                return True
            else:
                return False

    def set_data(self, dtype: str, verio: int, trio: int, prisma: int,
                 sex: int, age: float, group_no: int, conn: list):

        assert dtype == "aal" or dtype == "shen", f"Error: {dtype} is invalid type of connectome data."
        self._dtype = dtype

        if verio == 1:
            self._mtype = "verio"
        else:
            if trio == 1:
                self._mtype = "trio"
            else:
                if prisma == 1:
                    self._mtype = "prisma"
                else:
                    assert False, f"Error: Does not specify the type of MRI."

        if sex == 0:
            self._sex = "male"
        elif sex == 1:
            self._sex = "female"
        else:
            assert False, f"Error: {sex} is invalid sex data."

        self._age = age

        assert group_no in (
            1, 2), f"Error, {group_no} is invalid group number data."
        self._group_no = group_no

        self._conn = conn.copy()

    def set_graph(self, th: float):

        # make graph by cutting the weak weak correlation in the connnectome
        linklist = []
        n = len(self._conn[0])
        self._g = Graph(0)
        for i in range(n):
            for j in range(n):
                if i != j and self._conn[i, j] * self._conn[i, j] >= th * th:
                    if self._conn[i, j] != self._conn[j, i]:
                        # NOTE: Sometimes, the correlation coefficient may be slightly asymmetric
                        w = abs(self._conn[i, j] + self._conn[j, i]) / 2
                    else:
                        w = abs(self._conn[i, j])
                    linklist.append((i, j, w))
                    #linklist.append((i, j, 1)))
        self._g.make_graph_from_linklist(linklist)

    def match(self, mtype: str, sex: str):

        if (mtype == self._mtype) and (sex == self._sex):
            return True
        elif (mtype == "all") and (sex == self._sex):
            return True
        elif (mtype == self._mtype) and (sex == "all"):
            return True
        elif (mtype == "all") and (sex == "all"):
            return True

        return False

    def calc_eigen_system(self):

        gs = GraphStats(self._g, set_matrix_flag=True)
        eigs = gs.calc_eigs('N')
        eig_vecs = gs.calc_eigvecs('N')

        return eigs, eig_vecs


class MRIData():
    def __init__(self):
        self._n = 0  # number of subjects

    def obtain_data_from_file(self, dfile_name: str,
                              mapfile_of_seed_to_sid: str, seed: int,
                              dtype: str):

        with open(mapfile_of_seed_to_sid, 'r') as f:
            map_of_seed_to_sid = dict()
            for line in f.readlines():
                tok = line.split()
                s = int(tok[1])
                sid = int(tok[0])
                map_of_seed_to_sid[s] = sid

        data = scipy.io.loadmat(dfile_name)

        # connectome data
        if dtype == "aal":
            conn = data['aal_rsfc']  # aal_rsfc  116 nodes
        elif dtype == "shen":
            conn = data['shen_rsfc']  # shen_rsfc 278 nodes
        else:
            assert False, f"Error: {dtype} is invalid type of connectome data."

        # type of MRI: 1 or 0
        verio = data['demo_info'][0][0][2][0]
        trio = data['demo_info'][0][0][3][0]
        prisma = data['demo_info'][0][0][4][0]

        sex = data['demo_info'][0][0][0][0]  # male:0, female:1
        age = data['demo_info'][0][0][1][0]  # age is float?

        group_no = data['demo_info'][0][0][5][0]  # group number: 1 or 0

        self._n = len(sex)

        assert 0 <= seed < self._n

        p = Person(seed)
        sid = map_of_seed_to_sid[seed]
        p.set_data(dtype, verio[sid], trio[sid], prisma[sid], sex[sid],
                   age[sid], group_no[sid], conn[:, :, sid])
        return p


if __name__ == '__main__':

    mri_data = MRIData()

    dfile_name = sys.argv[1]  # file name of MRI data
    mapfile_of_seed_to_sid = sys.argv[2]  # mapfile name of seed to sid
    seed = int(sys.argv[3])  # seed (0-origin)
    dtype = sys.argv[4]  # type of data (aal or shen)
    mtype = sys.argv[5]  # type of fMRI (all or verio or trio or prisma)
    sex = sys.argv[6]  # type of sex (all or male or female)
    th = float(sys.argv[7])  # threthold of the connection

    p = mri_data.obtain_data_from_file(
        dfile_name, mapfile_of_seed_to_sid, seed,
        dtype)  # obtain MRI data of subject ID as a Person object

    if p.match(mtype, sex):
        p.set_graph(th)

        print(f"P_INFO: age {p._age} sex {p._sex}")  # print age of the subject

        p._g.print_linklist()  # print the list of links of the graph
        #eigs, eig_vecs = p.calc_eigen_system()
        #for k in range(len(eigs)):
        #    print("EIG:", k, eigs[k]
        #          )  # print the eigenvalues of the normalized Laplacian matrix

        #for i in range(len(eigs)):
        #    for j in range(len(eigs)):
        #        print(
        #            "EIG_VEC:", i, j, eig_vecs[j, i]
        #        )  # print the eigenvectors of the normalized Laplacian matrix

    else:
        print("none")  # print "none" if the type is different
