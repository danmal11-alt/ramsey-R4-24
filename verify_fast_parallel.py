"""Exhaustive parallel check (no symmetry assumed) of a graph given as a 0/1 matrix.

Checks that there is no clique of size r and no independent set of size s.
Splits by the smallest vertex v of the sought set: for each v it searches inside
N(v) restricted to vertices > v (bitset branch and bound with greedy-colouring bound, cliques.py).
Usage: python verify_fast_parallel.py R4_24_n367_adjacency.txt 4 24 [processes]
Requires numpy and numba.
"""
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cliques import matriz_bits, hay_clique  # noqa: E402

_M = {}


def _init(archivo):
    filas = [l.strip() for l in open(archivo, encoding='utf-8') if l.strip()]
    G = np.array([[c == '1' for c in f] for f in filas], dtype=bool)
    H = ~G
    np.fill_diagonal(H, False)
    _M['A'] = matriz_bits(G)
    _M['B'] = matriz_bits(H)


def _parte(args):
    cual, v, tam = args
    M = _M['A'] if cual == 'clique' else _M['B']
    P = M[v].copy()
    for j in range(v + 1):
        P[j >> 6] &= ~(np.uint64(1) << np.uint64(j & 63))
    ex, cl, nod, comp = hay_clique(M, P, tam - 1)
    return cual, v, bool(ex), bool(comp), int(nod), (None if cl is None else [v] + [int(x) for x in cl])


if __name__ == '__main__':
    archivo, r, s = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    procs = int(sys.argv[4]) if len(sys.argv) > 4 else 24
    n = sum(1 for l in open(archivo, encoding='utf-8') if l.strip())
    t = time.time()
    tareas = [('clique', v, r) for v in range(n)] + [('indep', v, s) for v in range(n)]
    malos, incompletos, nodos = [], 0, 0
    with Pool(procs, initializer=_init, initargs=(archivo,)) as pool:
        for cual, v, ex, comp, nod, cl in pool.imap_unordered(_parte, tareas):
            nodos += nod
            if ex:
                malos.append((cual, cl))
            if not comp and not ex:
                incompletos += 1
    print(f'vertices={n} search_nodes={nodos} time={time.time()-t:.0f}s')
    if malos:
        print('NOT VALID; counterexamples:', malos[:3])
    elif incompletos:
        print('INCOMPLETE', incompletos)
    else:
        print(f'VALID: no K{r} and no independent set of size {s} -> R({r},{s}) >= {n + 1}')
