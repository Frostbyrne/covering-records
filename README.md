# covering-records

**New upper bounds for locating-dominating codes in binary hypercubes Q<sub>7</sub>–Q<sub>10</sub>**, with
explicit certificates checked by two independently written verifiers.

## Headline results

γ<sup>LD</sup>(Q<sub>n</sub>) is the minimum size of a *locating-dominating code* in the binary hypercube
Q<sub>n</sub> (the binary Hamming space F<sub>2</sub><sup>n</sup>, radius 1). A set C of words is locating-dominating if
every word has a codeword within distance 1, and any two distinct non-codewords u, v have different
sets I(u) = N[u] ∩ C ≠ I(v) = N[v] ∩ C, where N[u] is the closed radius-1 neighbourhood of u.

| n | previous bounds | **new upper bound** | certificate |
|--:|:--|:--|:--|
| 7 | 28 – 32 | **30** | [`certs/hypercube/LD_Q7_30.txt`](certs/hypercube/LD_Q7_30.txt) |
| 8 | 50 – 61 | **56** | [`certs/hypercube/LD_Q8_56.txt`](certs/hypercube/LD_Q8_56.txt) |
| 9 | 91 – 112 | **108** | [`certs/hypercube/LD_Q9_108.txt`](certs/hypercube/LD_Q9_108.txt) |
| 10 | 171 – 208 | **203** | [`certs/hypercube/LD_Q10_203.txt`](certs/hypercube/LD_Q10_203.txt) |

The previous bounds are Table 1 of J. Junnila, T. Laihonen, T. Lehtilä, *Improved lower bound for
locating-dominating codes in binary Hamming spaces*, Designs, Codes and Cryptography (2021),
[arXiv:2102.05537](https://arxiv.org/abs/2102.05537). They are repeated in the M<sup>LD</sup> column of Table 1 of
P. Herva, T. Laihonen, T. Lehtilä, *Optimal local identifying and local locating-dominating codes*,
Fundamenta Informaticae 191 (2024), [arXiv:2302.13351](https://arxiv.org/abs/2302.13351). The upper bounds 32, 61, 112
and 208 come from Honkala–Laihonen–Ranto (2004), Ranto's thesis (2007) and identifying-code constructions.
As of 2026-12-07 we found **no later claim** for any n ≥ 7, after searching Zenodo, GitHub, arXiv,
OpenAlex and hexagonmath.org.

These are **upper bounds only**; the exact values remain open. The lower bounds above are not ours.

## Verify it yourself (standard-library Python, seconds)

A certificate is a whitespace-separated list of vertices, given as integers 0 … 2<sup>n</sup>−1 with bit i =
coordinate i.

```
python3 verify_hypercube/verify.py ld 10 certs/hypercube/LD_Q10_203.txt    # VALID ld n=10 size=203
python3 tools/check_idcode.py      ld 10 @certs/hypercube/LD_Q10_203.txt   # OK kind=ld n=10 size=203
python3 verify_hypercube/verify.py selftest
```

The two checkers were written separately. `verify_hypercube/verify.py` was written by an agent that never
saw the search code. Each one computes every trace I(u) explicitly and compares them, by brute force.

## How the codes were found

[`src/idls.c`](src/idls.c) is a weighted tabu local search over codes of fixed size, with constraint
weighting on violated vertices and pairs. It relies on one observation: two traces I(u), I(v) can only
coincide when d(u, v) ≤ 2. So flipping one vertex changes O(n³) constraints, which are re-scored
incrementally. Traces are compared through XOR hashes, and every result is re-checked exactly before it is
written. The search descends one size at a time. Runs used a few CPU-minutes on GitHub Actions runners
([`.github/workflows/idls.yml`](.github/workflows/idls.yml)).

The 30-word Q<sub>7</sub> code was also reached independently by integer programming
([`tools/idcodes.py`](tools/idcodes.py), HiGHS).

### Reproductions (not new)

With the same tools we reproduced values that 2026 preprints had already claimed:

- γ<sup>LD</sup>(Q<sub>6</sub>) = 16: H. C. Jung, Zenodo [10.5281/zenodo.24564408](https://doi.org/10.5281/zenodo.24564408).
- The local identifying numbers M<sup>L</sup>(6) = 14 and M<sup>L</sup>(7) = 24. Both are ILP-optimal here, and M<sup>L</sup>(6) also has a SAT/UNSAT cross-check. Earlier claims: Jung (as above), the NoahWLono GitHub "Exact Hypercube Codes Project", and Y. Kawakami, Zenodo [10.5281/zenodo.24724599](https://doi.org/10.5281/zenodo.24724599).

## Also in this repository: covering codes K<sub>q</sub>(n, R)

These search engines were built while attacking Kéri's covering-code tables. They reproduce many table
values, but they produced **no improvements** there:

- [`src/cov.c`](src/cov.c): weighted local search over mixed alphabets.
- [`src/wht.c`](src/wht.c): binary and quaternary matrix method, with tabu moves scored by Walsh–Hadamard transforms.
- [`src/wht3.c`](src/wht3.c): ternary matrix method, using a Fourier transform over Z<sub>3</sub><sup>m</sup>.
- [`src/wmix.c`](src/wmix.c): mixed ternary/binary matrix method.
- [`src/porb.c`](src/porb.c): permutation codes invariant under isometry groups.
- [`verify.py`](verify.py): exact covering-radius checker.

License: MIT. To cite, see [`CITATION.cff`](CITATION.cff).
