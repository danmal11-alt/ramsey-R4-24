"""Independent check with igraph (Cliquer engine), in the style of google-research/ramsey_number_bounds verify_bounds.ipynb.

Usage:  pip install igraph ;  python verify_igraph.py
Single-threaded; the independence-number computation can take many hours.
"""
import igraph

rows = [l.strip() for l in open('R4_24_n367_adjacency.txt') if l.strip()]
n = len(rows)
edges = [(i, j) for i in range(n) for j in range(i + 1, n) if rows[i][j] == '1']
g = igraph.Graph(n=n, edges=edges, directed=False)
print('vertices', n, 'edges', len(edges))
print('no 4-clique:', len(g.cliques(min=4, max=4)) == 0, flush=True)
print('no independent set of size 24:', len(g.complementer(loops=False).cliques(min=24, max=24)) == 0)
