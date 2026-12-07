# Outreach log

Results: new upper bounds γ<sup>LD</sup>(Q<sub>7</sub>) ≤ 30, γ<sup>LD</sup>(Q<sub>8</sub>) ≤ 56, γ<sup>LD</sup>(Q<sub>9</sub>) ≤ 106 and γ<sup>LD</sup>(Q<sub>10</sub>) ≤ 201 for
locating-dominating codes in binary hypercubes. Previous values were 32, 61, 112 and 208 (DCC 2021,
Table 1). Each comes with a certificate checked by two independent verifiers. Repository:
https://github.com/Frostbyrne/covering-records

## Items

| # | target | channel | status | date |
|---|---|---|---|---|
| 1 | Bibliography of identifying / locating-dominating codes (maintained by Devin Jean) | GitHub issue https://github.com/dragazo/bibdom/issues/1 | filed, open | 2026-12-07 |
| 2 | Authors of the bounds table (V. Junnila, T. Laihonen, T. Lehtilä, University of Turku) | email to viljun@utu.fi, terolai@utu.fi, tuomoleh@gmail.com (addresses from the arXiv PDFs) | sent by monitor outreach fork | 2026-12-07 |
| 3 | GitHub release v1.0 + Pages write-up | https://github.com/Frostbyrne/covering-records/releases/tag/v1.0 , https://frostbyrne.github.io/covering-records/ | published | 2026-12-07 |
| 4 | Zenodo archive | concept DOI https://doi.org/10.5281/zenodo.24943354 (v1.0.2 record 10.5281/zenodo.24944083) | minted | 2026-12-07 |

### Email for item 2 (sent 2026-12-07 by the monitor outreach process; text below)

To: the corresponding authors of arXiv:2102.05537 / arXiv:2302.13351 (addresses on the papers)

Subject: New upper bounds for locating-dominating codes in Q_7–Q_10 (certificates attached)

Dear Professors Junnila, Laihonen and Lehtilä,

Table 1 of "Improved lower bound for locating-dominating codes in binary Hamming spaces" (DCC 2021)
lists the upper bounds γ^LD(F^7) ≤ 32, γ^LD(F^8) ≤ 61, γ^LD(F^9) ≤ 112 and γ^LD(F^10) ≤ 208. A
weighted local search finds locating-dominating codes of sizes 30, 56, 106 and 201 for n = 7, 8, 9
and 10. The explicit codes are at https://github.com/Frostbyrne/covering-records/tree/master/certs/hypercube,
listed as integers whose bit i is coordinate i. Two independently written checkers verify them by brute
force (verify_hypercube/verify.py and tools/check_idcode.py, standard-library Python). These are upper
bounds only; we make no claim about lower bounds.

We hope the codes are useful, and we would welcome any correction.

### Draft GitHub issue for item 1

Title: Possible bibliography addition: new upper bounds for locating-dominating codes in Q_7–Q_10

Body: The DCC 2021 table of Junnila–Laihonen–Lehtilä lists γ^LD(Q_n) ≤ 32, 61, 112, 208 for
n = 7..10. Explicit codes of sizes 30, 56, 106 and 201 are published with checkers at
https://github.com/Frostbyrne/covering-records (README → "Verify it yourself"). They are not peer
reviewed. They are offered in case the bibliography tracks such results; please close this issue if it
is out of scope.
