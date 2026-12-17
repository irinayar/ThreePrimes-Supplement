# ThreePrimesIV (programs, data and recorded outputs of 12 to 14 December 2026)

The directory `ThreePrimesIV/` holds the programs, the list of pairs of levels and the console outputs behind the computer-assisted statements of Section 5 (the lists of pairs of levels, the scans of clusters of levels, the partial quotients) of the current working article ThreePrimesIV (working title "Three Square-Power Metrics IV: open questions and results after the third article"). **The article itself is not part of this repository** (no manuscripts, PDFs or notes). Python 3 (used: 3.13), standard library only; no other packages. All programs were written and run by one agent family (Claude), the same as the article; **a matching output is not an independent reproduction, and no one else has replayed these runs yet.** The Lean modules of these results are in irinayar/MyPseudotopology-Lean (`LeanCheck/ThreePrimes*M74..M81*.lean`, note `THREEPRIMES_FORMALIZATION.md`).

## The data file
`ThreePrimesIV/data/pairs_ratio99_b1e1000.txt` (32,132,993 bytes, 30,287 lines, SHA-256 `73fa9b4eb5c543b0e65968afd34b38ed72a06b38f1b951bc9f8ed780ad6725bf`): all pairs of levels `q = p^(a^2) < q' = p'^(b^2)` of two different bases `p, p'` in {2, 3, 5} with `5 <= b < 10^1000` and `1 < q'/q <= 99`; one line `p p' a b u` with `u = q'/q` (decimal). It was produced by a lattice enumeration in decimal arithmetic and its membership decisions were certified by integer enclosures. The same set is reproduced, orientation by orientation, by the independent integer enumeration `enumerate_cert_chunk.py` below (candidates tested 1,589,125, uncertified decisions 0).

`ThreePrimesIV/data/long1000a.txt.quot` (24,810 bytes): the partial quotients of the six numbers `sqrt(ln p'/ln p)` used by `quotient_stats.py` (decimal arithmetic, 2400 digits; identical with the certified quotients on the common prefix).

## Programs, what they support, recorded outputs
| Program (`ThreePrimesIV/programs/…`) | Command | Supports | Recorded output (`ThreePrimesIV/outputs/20261214-Reproducibility/…`) |
|---|---|---|---|
| `certify_cf.py` | `python -I certify_cf.py` (4 s, 13 MB) | certified continued fractions of the six numbers `sqrt(ln p'/ln p)` to denominators above 10^1002 (integer enclosures of ln 2, ln 3, ln 5; a quotient is certified when both endpoints have the same floor) | `certify_cf_out.txt` |
| `enumerate_cert.py` | `python -I enumerate_cert.py ../data/pairs_ratio99_b1e1000.txt` (340 s, one process) | independent integer enumeration of the pairs with ratio up to 99: all integers `x` for every `y` in -4..4, decision by outward enclosures; equals the data file | `enum_cert_out.txt` |
| `enumerate_cert_chunk.py` | `python -I enumerate_cert_chunk.py ORI [FILE]`, `ORI` = 0..5 for (2,3), (2,5), (3,2), (3,5), (5,2), (5,3) | the same, one orientation per process, writes the sorted pairs to `pairs_p_pp.txt` and prints its SHA-256 | `enum_chunk_0.txt` … `enum_chunk_5.txt` (+ `.res`: time and peak memory) |
| `cluster_exact3.py` | `python -I cluster_exact3.py m W C LMAX`, for r = 1/50: `50 2000 20000 3e9`; for 1/100: `100 4000 40000 3e9` | all-order cluster check at radii 1/50 and 1/100 (anchors `ln q <= 3·10^9`): longest witness-free stretch of the zones of all orders in the neighbourhood of every level; 60-digit decimal arithmetic | `clus_dump_50.txt`, `clus_dump_100.txt` (anchors with a score above m-1) |
| `cluster_margin.py` | the same arguments | the same decisions, with the smallest relative margin of every comparison and the number of exact equalities recorded (error of the 60-digit arithmetic below 4·10^-47 if the decimal operations and `exp` round correctly to one unit in the last place; smallest margins 1.7·10^-11 at 1/50 and 3.2·10^-12 at 1/100, no exact equality) | `margin_50_out.txt`, `margin_100_out.txt` (+ `.res`), `clus_dump_margin_50.txt`, `clus_dump_margin_100.txt` (byte-identical to the dumps above) |
| `check_quant59.py` | `python -I check_quant59.py ../data/pairs_ratio99_b1e1000.txt` | quantitative form of the proposition on partial quotients at r = 1/5: the multiple of each convergent with quotient at least 300 is in the list and gives the guaranteed bound | `check_quant59_out.txt` |
| `check_quant_rho.py` | `python -I check_quant_rho.py ../data/pairs_ratio99_b1e1000.txt` | the same at six radii (rho = 3, 4, 9, 19, 49, 99) and the table of guaranteed bounds | `check_quant_rho_out.txt` |
| `quotient_stats.py` | `python -I quotient_stats.py` in a folder holding a copy of `data/long1000a.txt.quot` (the partial quotients, one line per ordered pair of bases: `p p' a_0 a_1 …`, to the denominator 10^1000) | comparison of the partial quotients of the three numbers with the Gauss-Kuzmin law | `quotient_stats_out.txt` |
| `measure.py` | `python -I measure.py OUT prog.py args…` | time and peak working set of a child process (Windows, psapi) | the `.res` files |

The decimal programs have no interval arithmetic; the integer programs decide every comparison by outward enclosures. Programs of Section 5 which are not listed here (for example the generation of the lists of ratio up to 19, the records at the radii 1/m, the census of chains) are not in this repository yet.

## Replay of the enumeration in six pieces (each under 40 seconds and 33 MB)
Run `python -I enumerate_cert_chunk.py ORI ../data/pairs_ratio99_b1e1000.txt` for `ORI` = 0..5 in a folder holding the program; the SHA-256 of the sorted file of the orientation must be:

| ORI | orientation | candidates | pairs | uncertified | file (SHA-256) | recorded time, peak memory |
|---|---|---|---|---|---|---|
| 0 | (2,3) | 298733 | 6150 | 0 | `5970a6525e6a6125fb602051bef2b67a805f81af5a962c50873d2a455aec0fc4` | 33.5 s elapsed, peak working set 33 MB |
| 1 | (2,5) | 337242 | 5114 | 0 | `0f2a93add09eb7263af4ed2917d053498a2ff607ad5ad89f08bebb83b558ad2c` | 38.5 s elapsed, peak working set 31 MB |
| 2 | (3,2) | 298733 | 6133 | 0 | `14df2eae26e634179f9cc8f532bcac18a1e99785313da2f31c843dfa8e33896d` | 34.7 s elapsed, peak working set 33 MB |
| 3 | (3,5) | 158589 | 3895 | 0 | `e3d8b2ee1615860fc0aa27b991ece3a66e14c66b6870aed77f6ca70394e09eb0` | 15.0 s elapsed, peak working set 27 MB |
| 4 | (5,2) | 337241 | 5043 | 0 | `1217df898796bb08a75a84373cc28303f8f31714c0a1c5f1c847a168d2d52db7` | 37.5 s elapsed, peak working set 30 MB |
| 5 | (5,3) | 158587 | 3952 | 0 | `2c1d8c463043a197e42a6e200e88d81a8e326643c1116bd786416a92b1c82ca4` | 14.6 s elapsed, peak working set 27 MB |

The six counts add up to 30,287 pairs and 1,589,125 candidates. The cluster runs took 46.3 s / 120 MB (r = 1/50) and 65.3 s / 121 MB (r = 1/100).

## Independent recheck of the type-(ii) Gauss-measure expectation (17 December 2026)

`ThreePrimesIV/programs/gauss_type2_recheck.py` (needs `numpy`, unlike the programs above) reconstructs the double integral behind the type-(i) and type-(ii) expectations of the article's "The Gauss measure" paragraph directly from its stated definitions, and validates the method against the article's own confirmed type-(i) probabilities (0.1449, 0.1974, 0.2020 -- reproduced to 4-5 significant figures) before trusting it for type (ii). Result (`ThreePrimesIV/outputs/20261217-TypeIICheck/gauss_type2_recheck_out.txt`): the combined type-(ii) expectation is about **949.4**, not the **948.1/948.2** printed in the article (from a different program, `types99.py`, not in this repository). This followed from ChatGPT's audit of 17 December 2026, which independently computed an alternative value (949.4837842) and asked for the unrounded source rather than accepting an earlier, incorrect "harmless rounding" explanation. The article has been corrected accordingly; the root cause of `types99.py`'s discrepancy is not identified.
