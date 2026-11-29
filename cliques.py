"""Buscador de cliques con bitsets (numba), estilo MCQ de Tomita con cota por coloreo.

Funciones principales:
  matriz_bits(adj)                 -> arreglo (n, W) uint64
  hay_clique(A, P, k, faltan)      -> True si existe un clique de tamano 'faltan' dentro de P
  enumerar_cliques(A, P, faltan, maximo) -> lista de cliques (indices) de tamano 'faltan' en P
P es un bitset (W,) uint64 con los vertices candidatos.
"""
import numpy as np
from numba import njit

_DEBRUIJN = np.uint64(0x03F79D71B4CB0A89)
_TABLA = np.array([
    0, 47, 1, 56, 48, 27, 2, 60, 57, 49, 41, 37, 28, 16, 3, 61,
    54, 58, 35, 52, 50, 42, 21, 44, 38, 32, 29, 23, 17, 11, 4, 62,
    46, 55, 26, 59, 40, 36, 15, 53, 34, 51, 20, 43, 31, 22, 10, 45,
    25, 39, 14, 33, 19, 30, 9, 24, 13, 18, 8, 12, 7, 6, 5, 63], dtype=np.int64)


@njit(cache=True, inline='always')
def ctz(x):
    # indice del bit mas bajo (x != 0) usando bitscan de De Bruijn (x ^ (x-1))
    y = x ^ (x - np.uint64(1))
    return _TABLA[(y * _DEBRUIJN) >> np.uint64(58)]


@njit(cache=True, inline='always')
def popc(x):
    x = x - ((x >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return (x * np.uint64(0x0101010101010101)) >> np.uint64(56)


def matriz_bits(adj):
    adj = np.asarray(adj, dtype=bool)
    n = adj.shape[0]
    W = (n + 63) // 64
    A = np.zeros((n, W), dtype=np.uint64)
    for i in range(n):
        for j in np.nonzero(adj[i])[0]:
            A[i, j >> 6] |= np.uint64(1) << np.uint64(j & 63)
    return A


def bits_de(lista, n):
    W = (n + 63) // 64
    P = np.zeros(W, dtype=np.uint64)
    for j in lista:
        P[j >> 6] |= np.uint64(1) << np.uint64(j & 63)
    return P


@njit(cache=True)
def _colorear(A, P, W, orden, color):
    # coloreo voraz; devuelve cuantos vertices (orden/color con color no decreciente)
    Q = P.copy()
    R = np.zeros(W, dtype=np.uint64)
    m = 0
    c = 0
    while True:
        vacio = True
        for w in range(W):
            if Q[w]:
                vacio = False
                break
        if vacio:
            break
        c += 1
        for w in range(W):
            R[w] = Q[w]
        for w in range(W):
            while R[w]:
                b = ctz(R[w])
                v = w * 64 + b
                bit = np.uint64(1) << np.uint64(b)
                R[w] &= ~bit
                Q[w] &= ~bit
                for u in range(W):
                    R[u] &= ~A[v, u]
                orden[m] = v
                color[m] = c
                m += 1
    return m


@njit(cache=True)
def _buscar(A, P0, faltan, maximo, salida, limite_nodos):
    """Enumera cliques de tamano 'faltan' dentro de P0 (hasta 'maximo').
    Devuelve (encontrados, nodos, completo)."""
    n = A.shape[0]
    W = A.shape[1]
    D = faltan + 1
    Pst = np.zeros((D, W), dtype=np.uint64)
    ordst = np.zeros((D, n), dtype=np.int64)
    colst = np.zeros((D, n), dtype=np.int64)
    mst = np.zeros(D, dtype=np.int64)
    ist = np.zeros(D, dtype=np.int64)
    actual = np.zeros(D, dtype=np.int64)
    for w in range(W):
        Pst[0, w] = P0[w]
    mst[0] = _colorear(A, Pst[0], W, ordst[0], colst[0])
    ist[0] = mst[0] - 1
    d = 0
    encontrados = 0
    nodos = 0
    while d >= 0:
        i = ist[d]
        if i < 0 or d + colst[d, i] < faltan:
            d -= 1
            continue
        v = ordst[d, i]
        ist[d] = i - 1
        # quitar v de P en este nivel
        Pst[d, v >> 6] &= ~(np.uint64(1) << np.uint64(v & 63))
        actual[d] = v
        if d + 1 == faltan:
            if encontrados < maximo:
                for j in range(faltan):
                    salida[encontrados, j] = actual[j]
            encontrados += 1
            if encontrados >= maximo:
                return encontrados, nodos, False
            continue
        nodos += 1
        if limite_nodos > 0 and nodos > limite_nodos:
            return encontrados, nodos, False
        vacio = True
        for w in range(W):
            x = Pst[d, w] & A[v, w]
            Pst[d + 1, w] = x
            if x:
                vacio = False
        if vacio:
            continue
        d += 1
        mst[d] = _colorear(A, Pst[d], W, ordst[d], colst[d])
        ist[d] = mst[d] - 1
    return encontrados, nodos, True


def enumerar_cliques(A, P, faltan, maximo=50_000_000, limite_nodos=0):
    """Enumera; el bufer empieza chico y se agranda (repitiendo la busqueda) si no alcanza."""
    cap = 4096
    while True:
        cap = min(cap, maximo)
        salida = np.zeros((cap, max(faltan, 1)), dtype=np.int64)
        enc, nodos, completo = _buscar(A, P, faltan, cap, salida, limite_nodos)
        if enc < cap or cap >= maximo:
            return salida[:enc].copy(), enc, nodos, completo
        cap *= 8


def hay_clique(A, P, faltan, limite_nodos=0):
    salida = np.zeros((1, max(faltan, 1)), dtype=np.int64)
    enc, nodos, completo = _buscar(A, P, faltan, 1, salida, limite_nodos)
    return (enc > 0), (salida[0].copy() if enc else None), nodos, (completo or enc > 0)


def verificar_clique(adj, vs):
    vs = list(vs)
    return all(adj[a][b] for i, a in enumerate(vs) for b in vs[i + 1:])
