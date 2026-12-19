"""Pruebas del verificador en C contra networkx (independiente de herramientas/cliques.py).

Para gráficas al azar calcula omega y alfa con networkx y comprueba que el ejecutable
diga "no existe" para omega+1 / alfa+1 y "EXISTE" (con testigo comprobado) para omega / alfa.
Uso: python probar.py [cuantas]
"""
import os
import random
import subprocess
import sys
import tempfile

import networkx as nx

AQUI = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(AQUI, 'verificar.exe')


def correr(adj, r, s):
    with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as f:
        for fila in adj:
            f.write(''.join('1' if x else '0' for x in fila) + '\n')
        nombre = f.name
    try:
        out = subprocess.run([EXE, nombre, str(r), str(s)], capture_output=True, text=True, timeout=600).stdout
    finally:
        os.remove(nombre)
    hay_r = f'clique de {r}: EXISTE' in out
    hay_s = f'independiente de {s}: EXISTE' in out
    ok_testigos = out.count('comprobado=1') == hay_r + hay_s and 'comprobado=0' not in out
    return hay_r, hay_s, ok_testigos


def main():
    cuantas = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    rnd = random.Random(2026)
    errores = 0
    for i in range(cuantas):
        n = rnd.randint(12, 45)
        p = rnd.choice([0.2, 0.4, 0.5, 0.6, 0.8])
        G = nx.gnp_random_graph(n, p, seed=i)
        adj = nx.to_numpy_array(G, dtype=bool)
        w = max(map(len, nx.find_cliques(G)))
        a = max(map(len, nx.find_cliques(nx.complement(G))))
        r1, s1, t1 = correr(adj, w + 1, a + 1)   # deben no existir
        r2, s2, t2 = correr(adj, w, a)           # deben existir
        if r1 or s1 or not (r2 and s2) or not (t1 and t2):
            errores += 1
            print('ERROR', i, n, p, w, a, (r1, s1, t1), (r2, s2, t2))
    print(f'pruebas={cuantas} errores={errores}')


if __name__ == '__main__':
    main()
