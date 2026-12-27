# Protocol: published blood sepsis signatures against cardiogenic shock and other non-infectious critical illness

Version 1.0, 27 December 2026. Frozen by SHA-256 (BEKU.txt) before the locked expression data were opened.

## 1. Question
Do published host-response sepsis signatures, applied without retraining, separate sepsis from cardiogenic shock and other non-infectious critical illness, and where do they fail?

## 2. What had been seen before this protocol
- Seen, exploratory only: GSE131411, GSE131761, GSE28750, GSE302306. Pilot AUCs for the 11-gene score were 0.99, 0.79, 0.90 and 0.68.
- Partly seen: GSE65682. Its expression file was opened on 25 December 2026 in another project, for sepsis against healthy volunteers. Its non-infectious ICU groups were never analysed.
- Not opened: expression values of GSE134347, GSE236713 and GSE74224. Only sample metadata and group sizes were read.

## 3. Signatures
- Primary, 11-gene set of Sweeney et al. 2015 (10.1126/scitranslmed.aaa5993), often called the Sepsis MetaScore. Up: CEACAM1, ZDHHC19, NMRK1 (C9orf95), GNA15, BATF, C3AR1. Down: ATOSA (KIAA1370, FAM214A), TGFBI, MTCH1, RPGRIP1, HLA-DPB1. Score = geometric mean of up genes minus geometric mean of down genes on log2 values, unweighted, as in MetaIntegrator 2.1.3. If the matrix minimum is negative, |minimum| + 1 is added to all values.
- Secondary: PLAC8 minus PLA2G7 (10.3390/jcm13051194); PLAC8 - PLA2G7 + LAMP1 - CEACAM4 (10.1371/journal.pmed.1001916); PLAC8 - FCMR (FAIM3).
- Probes mapping to one gene are averaged; probes mapping to several genes are dropped. For the two Affymetrix whole-transcript arrays (GPL17586, GPL5175) the first listed gene assignment is used. The 11-gene score needs at least 9 genes, the others need all genes. A dataset below that is reported as not scorable.
- No coefficient, gene, direction or cut-off is changed.

## 4. Locked data and contrasts
| Dataset | Sepsis | Comparator | Role |
|---|---|---|---|
| GSE134347 (MARS) | 156 sepsis | 59 non-infectious ICU | primary |
| GSE65682 (MARS) | patients with an endotype label | no-cap plus ctrl_GI | primary |
| GSE236713 (ANEMONES), day 1, one sample per patient | pulmonary or abdominal sepsis | out-of-hospital cardiac arrest | primary, and the only purely cardiac comparator |
| GSE74224 | 74 sepsis | 31 post-surgical | sensitivity only: discovery cohort of PLAC8/PLA2G7, overlapping with GSE28750, a discovery cohort of the 11-gene set |

The locked cohorts enrolled sepsis, not only septic shock.

## 5. Primary outcome
Pooled AUC of the 11-gene score across the three primary datasets. DeLong variance per dataset, logit scale, REML random effects, Hartung-Knapp 95% CI with variance never below the classical one.
- H1 supported: lower limit above 0.50.
- "Potentially useful" is written only if the pooled AUC is at least 0.80 and the lower limit at least 0.70.
With three datasets the interval may be wide. That is accepted and will not be repaired by changing the method; the Wald interval is reported beside it.

## 6. Secondary hypotheses (Holm across H2 to H4)
- H2: AUC against cardiac arrest (GSE236713, day 1) above 0.50. Day 2 and day 5 are descriptive.
- H3: mean AUC across primary datasets exceeds that of 5,000 sets of 11 random genes matched on decile of mean and decile of SD, whose signs are learned in GSE131761. Signs assigned at random are reported too. Seed 20261227.
- H4: pooled AUC of the score after linear regression on neutrophil and lymphocyte marker scores above 0.50.

## 7. Sensitivity
Each primary dataset left out; the two MARS datasets as one cluster (mean AUC, larger variance), since shared patients cannot be excluded; GSE74224 added; arithmetic mean; the mistaken 5/6 weight of the pilot; pneumonia and abdominal subsets; cross-platform search for shared patients.

## 8. Descriptive
GSE131411 at days 1, 2 and 3; vasoplegia after cardiac surgery (GSE302306) as a boundary of use; GSE131761. Net benefit at the septic and cardiogenic proportions of the SOAP II trial (62% and 17%, 10.1186/s13054-024-05016-9), exploratory.

## 9. Limits known in advance
Only 11 patients with cardiogenic shock, no external cohort of pure cardiogenic shock, cardiac arrest is not cardiogenic shock, different platforms and sampling, no measured cell counts, an imperfect clinical reference standard for sepsis. No claim of readiness for clinical use will be made.

## 10. Rules
The locked analysis runs once (skrip/04_eksternal.py). Any later change goes to AMANDEMEN.md with a note on whether results were already known. A negative result is reported as such.
