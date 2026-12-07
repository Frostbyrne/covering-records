---
title: New upper bounds for locating-dominating codes in binary hypercubes
---

# New upper bounds for locating-dominating codes in Q<sub>7</sub>–Q<sub>10</sub>

**Claim.** The binary hypercube Q<sub>n</sub> has locating-dominating codes of the following sizes:

| n | 7 | 8 | 9 | 10 |
|---|---|---|---|---|
| previous upper bound | 32 | 61 | 112 | 208 |
| new upper bound | **30** | **56** | **106** | **201** |
| known lower bound (not ours) | 28 | 50 | 91 | 171 |

The previous bounds are from Table 1 of Junnila, Laihonen and Lehtilä, *Designs, Codes and Cryptography*
(2021) ([arXiv:2102.05537](https://arxiv.org/abs/2102.05537)). They are also listed in Herva, Laihonen and
Lehtilä, *Fundamenta Informaticae* 191 (2024) ([arXiv:2302.13351](https://arxiv.org/abs/2302.13351)).

**Definition.** A set C ⊆ F<sub>2</sub><sup>n</sup> is *locating-dominating* when two conditions hold:

- Every word has a codeword within Hamming distance 1.
- Any two distinct non-codewords u, v satisfy N[u] ∩ C ≠ N[v] ∩ C, where N[u] is the closed radius-1 ball around u.

γ<sup>LD</sup>(Q<sub>n</sub>) is the minimum size of such a code.

**Evidence.** Each code is an explicit list of vertices, stored in the
[repository](https://github.com/Frostbyrne/covering-records/tree/master/certs/hypercube). Two separately
written brute-force checkers accept every code:
`python3 verify_hypercube/verify.py ld <n> <file>` and `python3 tools/check_idcode.py ld <n> @<file>`.
Checking a code takes seconds and needs only standard-library Python.

**Method.** The codes come from a weighted tabu local search ([`src/idls.c`](https://github.com/Frostbyrne/covering-records/blob/master/src/idls.c)).
It uses one observation: two traces N[u]∩C and N[v]∩C can coincide only when d(u,v) ≤ 2, so each move is
re-scored locally. The search ran for a few CPU-hours on free GitHub Actions runners. The Q<sub>7</sub> value
30 was also reached independently by integer programming (HiGHS).

**Limitations.**

- These are upper bounds only. The exact values remain open.
- We searched Zenodo, GitHub, arXiv, OpenAlex and hexagonmath.org on 2026-12-07 and found no other claim
  for n ≥ 7. We cannot rule out unpublished work.
- The local search is heuristic. Failing to find smaller codes says nothing about whether they exist.
- The results are not peer reviewed. The certificates exist so that no trust is needed.
