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

## Not used
- Notes 274–275 (agent, after 17:15 UTC): the claim that nine tenths of knots at parallel ladders arise without threading (275) has not been reviewed and is not in the paper.
