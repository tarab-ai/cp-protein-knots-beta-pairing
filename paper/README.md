# Paper: Straight antiparallel exits and knot suppression in proteins: linking and single-passage knot yields against bond-matched random chains

Files: `paper.tex`, `paper.pdf`. Code: `../code/`.

## Sources
All paths relative to claude-thinking-space. RB = reports/review-beta-pairing-2026-12-09.md; M1450 = reports/monitor-2026-12-09-1450.md; P2 = reports/review-beta/passage2/.

| paper item | source (file:line) |
|---|---|
| dataset: RCSB query, 2,500 sample, 1,553 parsed, 1,098 kept, 1,095 used, cluster counts | RB:28–34 |
| controls R2 (pair-count fit, Rg, bond, min distances) | 247-…:5–12 |
| R3 (bond midpoints), R4 (closest approach 3–7 Å) | 262-…:109–115, 236, 240–242 |
| deformation (DCT mode rotations), rms 2.4 / 5 Å | 238-…:7–8 |
| passage detection | 248-…:9 |
| closure (15 directions, majority, Alexander at −1 and 2) | 237-…:10–13; P2/PREDICTIONS.md:17 |
| cut, bridge, Gauss linking, passage weight | 258-…:22, 31–32; 262-…:9–14; RB:15 |
| bond typing (6.2 / 8.8 Å) | 258-…:101 |
| ladder detector | 266-…:9–10 |
| s6 definition | 266-…:102 |
| skein argument; 100% / 99.6% agreement at passage | 258-…:9–12, 137 |
| strand–strand by loop length vs R4 (Table 1); helix .80–.94 | M1450:16–27 |
| strand–strand pooled .487 [.455,.522]; anti .320; par .725 (Table 2 rows) | RB:21–23, 38–45 |
| cluster bootstrap, LOXO, LOCO | RB:50–61 |
| closures: radial .433 / .227 / .680; majority .425 | RB:73–79 |
| PROMOTIF precision/recall; labels .299/.674; 6.0/6.5 Å | RB:83–88 |
| antiparallel by loop length .22→.42; parallel by bin | RB:89–99 |
| same-protein 546 chains | RB:100–103 |
| CATH class, burial, chain length, direct standardisation | RB:104–119 |
| s6 confound, means 14.4 / 4.8 | RB:120 |
| reference-set comparison .242/.722; R2 .337/.809 | RB:127–140 |
| linked share vs s6 (R2 controls) | 266-…:117–124 |
| earlier R3 run (32 draws) | RB:160–163; P2/PREDICTIONS.md:6–7 |
| pre-registration timeline and hashes | RB:193–198; P2/PREDICTIONS.sha, score.sha |
| design, estimand, predictions P1–P4, stopping rule | P2/PREDICTIONS.md:11–55 |
| Table 3 counts, ratios, CIs; PROMOTIF secondary; half-widths | P2/score.out:5–15, 19–28, 54 |
| P1–P4 scoring | P2/score.out:48–51; RB:225–233 |
| post-hoc s6 shares and stratum table | RB:246–257; P2/posthoc_s6.out:1–16; P2/score.out:41–45 |
| formula-weighted vs observed strand–strand deficit | 258-…:335; 265-…:63 |

## Additions not in the notes
- Proposition 1 (skein relation) written as a statement with proof; the notes give it in words (248, 258).
- The comparison with Szafron & Soteros (lattice strand passage) is ours.

## Checks
Independent recompute, 2026-12-09, scripts in ../code/ (run with python3 + numpy on the review-beta files):
- code/rc_native.py on reports/review-beta/cuts.npz: 1,095 chains; strand–strand L≥20 .487 (vs R2 .515); antiparallel L≥30 .320 (.100/.311; vs R2 .337); parallel .725 (.297/.410; vs R2 .809); by loop bin strand–strand .224/.478/.416/.543/.488/.527, antiparallel (30+) .216/.247/.271/.420. All match RB and M1450.
- code/rc_pass.py on P2/rows_b*_4.csv: 25,822 classified rows from 973 chains; every count and ratio of Table 3, the PROMOTIF secondary and the post-hoc table reproduced exactly; bootstrap CIs (own seed) agree with score.out within ±.02 (e.g. Δ at ε .05 [.138, .436] vs [.145, .427]).
- Not recomputed here: cluster bootstraps, LOXO/LOCO, radial closure, strata (taken from RB, which ran them); the 258 skein-agreement figures (agent's notes).

## Prior-work search
2026-12-09, web search plus reading of abstracts/landing pages: Mansfield 1994; Lua & Grosberg 2006 (PMC1463020); Baiesi et al. 2019 Sci Rep 9:8426 (checked: no split by secondary structure of the closing contact); Petucci et al. JMB 437(19):169342 (2025) (PSU landing page: crossing residues enriched in β-strands; no random controls); Richardson PNAS 73:2619 (1976); Sternberg & Thornton JMB 105:367 (1976); Szafron & Soteros arXiv:1104.2855. Earlier search in RB:179–187 (Sułkowska, Virnau, Faísca, Yeates, Jackson, Taylor, O'Brien, lasso/GLN). Not read in full: Sułkowska-group work on knot-forming secondary structure, KnotProt statistics.

## Note 275 (Section "Two ways to knot at a parallel contact"), reviewed 2026-12-09 ~18:10 UTC
| paper item | source (file:line) | our recompute (code/rc275.py, an275.py, b275.py) |
|---|---|---|
| 96.2% of 3,729 linked → knotted; .77% of 22,093 | 275-…:139, 168; code/prot/slide5.out:1 | identical (own crossing-count linking) |
| two senses differ by one (97.7% of 10,777) | 275-…:67 (SL7) | not recomputed |
| T = 2n − k definition, safe/knotting rule | 275-…:181–184, 258 | definition; rule tested below |
| knotted by T class 743/759, 29/5352, 49/50; R4 663/682, 73/2373, 353/356 | 275-…:215; slide7.out | identical |
| T=+1 .894, skew neg .959, safe .880 (pairs); R4 .490/.502/.749 | 275-…:210–212 | draw level: .888/.963/.876; R4 .486/.504/.777 |
| knots at parallel ladders by T: 73.6/20.5/6.0%; R4 37.7/29.8/32.4% | 275-…:247 | identical |
| T=−1 by loop length 4.5% <60, 14–19% above | 275-…:237–243 | not recomputed |
| T_near test (75–84% local) | 275-…:303–317 | not recomputed |
| far-threaded share F = n − W8, 6–12 Å: par .310 [.19,.45], anti .354 [.23,.51]; 5 Å .103/.216 (D1, D2 missed) | 275 D section; code/prot/slide11.out | .310 [.191,.426] / .355; .103 / .216; Δ CIs [−.13,.24], [−.01,.26] |
| routes (post hoc): far .256/.230, local 1.05/.231 (2.5 Å); far .090/.210, local .82/.182 (5 Å) | 275 post-hoc section; slide12.out | identical point estimates (d275.py) |
| linked & far-threaded: par 216/809, anti 347/446; R4 722/1038, 745/977 | monitor-2026-12-09-1805.md; 275 'Bearing on the draft' item 4 | identical (R4 anti 745/977 vs 746/977 in slide11.out) |
| 14 local-route knots in 2,987 draws at s6 ≥ 12 | 275 post-hoc section | not recomputed |
| withdrawn: \|T\|≥3 vs linked comparison (.13/.05 vs .25/.22), B2 | 275 D section (agent's own correction) | not used |
| sign of T ↔ crossover handedness (saddle model) | 275-…:186 | not verified |

Note 274 is about exponential basis sets (physics), unrelated to this paper.
Line numbers of 275 are as of 18:10 UTC; the D and post-hoc sections were appended after that (cited by section). Note 275 was still being extended when reviewed (D1–D3 and the post-hoc route split appended ~18:10 UTC and used here; anything later is not used).
