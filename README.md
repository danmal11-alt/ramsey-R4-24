# R(4,24) ≥ 370

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24642442.svg)](https://doi.org/10.5281/zenodo.24642442)

**Cite as:** D. Maldonado Félix, *A new lower bound for the Ramsey number R(4,24): R(4,24) ≥ 370*, Zenodo (2026), https://doi.org/10.5281/zenodo.24642442 (all versions; v1.1: 10.5281/zenodo.24651951, v1.0: 10.5281/zenodo.24642443)

**Author:** Daniel Maldonado Félix — Universidad Autónoma de Nayarit, Tepic, Nayarit, México — danmal11@gmail.com

A graph on **369 vertices** with no K4 and no independent set of order 24, hence **R(4,24) ≥ 370** (version 1.1; version 1.0 gave 368 with 90 deleted vertices).
The largest lower bound we found that follows from previously published graphs is **343**: the vertices not adjacent
to a fixed vertex of the 457-vertex Lindsay–Cain graph form a (4,24)-graph on 342 vertices. Published rules give
326–327. **Version 1.2 corrects versions 1.0 and 1.1**, which said 325 and overstated the search for earlier results
and one cross-check (details in the note, Section 5). We cannot rule out an earlier unpublished result.
R(4,24) is not listed in Radziszowski's survey *Small Ramsey Numbers* (DS1.18, April 2026).

## Construction

Vertices: Z_457 minus 88 deleted elements (see `construction_data.json` or the note).
x ~ y iff x − y is a nonzero quartic residue mod 457.
The parent graph is the quartic-residue Cayley graph of Lindsay and Cain (arXiv:1510.06102), with ω = 3 and α = 24.
The 88 deleted vertices meet all 104,196 independent sets of order 24 of the parent graph.

## Files

| File | Content |
|---|---|
| `R4_24_note.pdf` / `.tex` | Short note with the construction, method, verification and references |
| `R4_24_n369_adjacency.txt` | 369 × 369 adjacency matrix (rows of 0/1) |
| `construction_data.json` | p = 457, quartic residues, deleted and kept vertices |
| `construct_and_check.py` | Pure Python: rebuilds the graph and compares with the matrix |
| `verify_fast_parallel.py` + `cliques.py` | Exhaustive parallel check (numpy + numba), no symmetry assumed |
| `verificar.c`, `probar.py` | Second exhaustive checker, written separately in C with OpenMP, and its tests against networkx |
| `verify_igraph.py` | igraph/Cliquer check (single-threaded; never finished on our machine, not relied on) |

## Reproduce

```
python construct_and_check.py
pip install numpy numba
python verify_fast_parallel.py R4_24_n369_adjacency.txt 4 24 12
```
Expected: `VALID: no K4 and no independent set of size 24 -> R(4,24) >= 370`
(4.85 × 10^9 search nodes; about 12 minutes on 4 cores).

Second checker: `gcc -O3 -fopenmp -o verificar verificar.c` then `./verificar R4_24_n369_adjacency.txt 4 24`
(expected `VALIDA: R(4,24) >= 370`; 2.30 × 10^9 nodes, about 1 minute on 32 threads).

## Use of AI

The search strategy, code and a first draft of the note were developed with the assistance of the AI model
Claude (Anthropic), under the direction of the author. All results were verified by exhaustive computation;
the author takes responsibility for the content.

## Credits

Parent graph: M. Lindsay and J. W. Cain (arXiv:1510.06102). The same thinning idea was used earlier for R(4,21)
by M. Didin (doi:10.5281/zenodo.22112873). Verification style follows google-research/ramsey_number_bounds.

License: CC BY 4.0.
