"""Rebuild the 369-vertex (4,24)-graph from its definition and compare with the adjacency file.

Construction: vertices are Z_457 minus the 88 deleted elements listed in construction_data.json;
x ~ y  iff  x - y is a nonzero quartic residue modulo 457 (-1 is a quartic residue since 457 = 1 mod 8).
Pure Python, no dependencies.  Usage:  python construct_and_check.py
"""
import json

p = 457
data = json.load(open('construction_data.json'))
Q = {pow(x, 4, p) for x in range(1, p)}
assert sorted(Q) == data['connection_set_quartic_residues']
assert (p - 1) in Q
D = set(data['deleted_vertices'])
assert len(D) == 88
V = [x for x in range(p) if x not in D]
assert V == data['kept_vertices'] and len(V) == 369
rows = [l.strip() for l in open('R4_24_n369_adjacency.txt') if l.strip()]
for i, a in enumerate(V):
    for j, b in enumerate(V):
        expected = '1' if (i != j and (a - b) % p in Q) else '0'
        assert rows[i][j] == expected, (i, j)
print('OK: adjacency file equals the construction (369 vertices, quartic residues mod 457 minus 88 vertices)')
