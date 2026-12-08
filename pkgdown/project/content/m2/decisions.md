_Persistent: definitions and conclusions we have discussed and agreed, each with the date agreed. They change only by a new agreement; the change log keeps the earlier version._

## 1. Method inputs (agreed 2026-11-10)

*   Every method takes the same input: the TF's real ChIP-bound peaks (CraftGRN, AlphaGenome, Taiji and GRaNIE included). ChIP-free binding is a separate follow-up for the best methods.

## 2. Evaluation metrics (agreed 2026-11-10)

*   Per perturbation: AUROC and AUPRC of responders vs clearly unchanged genes (not a responder, absolute beta / se < 1.96, absolute shrunken effect in the bottom 50%).
*   Balanced Spearman: score vs absolute shrunken log2FC on all responders plus an equal number of random unchanged genes (20 seeded draws).
*   The all-gene Spearman is not used (every method scored about 0.03).

## 3. Truth-set QC (agreed 2026-11-11)

*   A truth set needs >= 50 responders; no replicate requirement (rows without replicates are kept and noted).
*   ChIP sanity check: own-ChIP median AUROC >= random-TF median - 0.001.
*   CRISPR KO rows are not filtered on the TF's own mRNA change.
*   HPAFII FOXA1 OE and Panc1 FOXA2 KO are removed from every report (no method works on them).

## 4. Method ranking (agreed 2026-11-12)

*   Rank on AUROC, AUPRC and balanced Spearman together, never AUROC alone: percentile rank per perturbation, mean of the three, median per dataset, order = average rank over datasets.
*   Direct-effect truth sets count one value per TF (median over its sets).

## 5. Report content (agreed 2026-11-12 and 2026-11-30)

*   PDFs report benchmarking only: no package-default text; every method shown states its inputs and score.
*   Short labels, one message per page, tables and plots over prose; scatter PDFs show one study per page.

## 6. Truth expansion data (agreed 2026-11-30 and 2026-12-01)

*   Processed RNA perturbation data only (count / DE tables, database tables, ARCHS4 / recount3 counts); raw RNA reads are not processed.
*   Loose ChIP-match sets (related line / same tissue) are ranked in their own groups, annotated by match type.
*   Missing methods are scored on new rows (like-for-like fill) after each merge.

## 7. One benchmark, no versions (agreed 2026-12-02)

*   One Module 2 benchmark, updated in place, named Module2_benchmark; no version numbers in folders, files or report text. Old copies are deleted, not archived.

## 8. AlphaGenome (agreed 2026-12-03)

*   AlphaGenome 2 is run for every TF where possible; AlphaGenome 1 is deleted from Module 2.

## Change log

*   2026-12-04: first version, collected from decisions recorded in the project notes (AGENTS.md).
