#!/usr/bin/env python
from __future__ import annotations

import sys
import heapq


class TopKKey:
    '''
    This class is to manage the tok k keys
    '''
    def __init__(self, k: int) -> None:

        self._k = k  # number of managed keys
        self._heap = []  # list(heap) of top k keys

    def add_key(self, new_val: int, new_key: any) -> None:

        if len(self._heap) < self._k:
            heapq.heappush(self._heap, (new_val, new_key))
            return

        min_val = self._heap[0][0]
        if min_val < new_val:
            heapq.heappop(self._heap)
            heapq.heappush(self._heap, (new_val, new_key))
            return

    def get_keys(self) -> set[int]:
        keys = set()
        for val, key in self._heap:
            keys.add(key)
        return keys

    def get_items(self) -> dict[int, float]:
        items = dict()
        for val, key in self._heap:
            items[key] = val
        return items

    def read_data(self, dat_file: str) -> None:

        # read from stdin
        if dat_file == '-':
            lines = sys.stdin
        # read from file
        else:
            with open(dat_file, 'r') as f:
                lines = f.readlines()

        for line in lines:
            tok = line.split()
            if len(tok) < 3:
                continue
            i = int(tok[0])
            j = int(tok[1])
            val = float(tok[2])

            self.add_key(val, (i, j))  # add key with val

    def print(self) -> None:

        for val, key in self._heap:
            print(val, key)


if __name__ == '__main__':

    k = int(sys.argv[1])
    # Note: In data_file, each line contains three columns "i  j val"
    dat_file = sys.argv[2]

    top_k = TopKKey(k)
    top_k.read_data(dat_file)
    top_k.print()
