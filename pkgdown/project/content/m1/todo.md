_Working list; changes all the time. Open items are unticked. A finished item is ticked and gets a one-line result. Once its conclusion is discussed and agreed, the conclusion moves to Agreed decisions below and the item is removed from this list._

## A. Step 2b per-TF pages: tiers and layout

* [x] **A1. Show each TF's tiers next to its name** (tier definitions under Agreed decisions) and remove the "Why no row" cards. Result: done on the Step 2b pages (review folder 05), data as of 2026-12-04 after batch 5; page tiers match the tier table for every TF (human 1,639, mouse 1,585).
* [x] **A2. Number the training-data tier; a larger number means more is missing.** Result (agreed tiers 1–4, picks installed 2026-12-05): TFs per training-data tier 1 / 2 / 3 / 4: human 258 / 127 / 319 / 935 (of 1,639); mouse 121 / 41 / 135 / 1,288 (of 1,585).
* [x] **A3. Add a performance tier**, replacing the "flagged only (143)" box. Result (agreed tiers 1–5, combined score, cutoffs 0.55 / 0.65, best tier over the TF's inputs): TFs per performance tier 1 / 2 / 3 / 4 / 5: human 100 / 220 / 58 / 326 / 935; mouse 37 / 108 / 16 / 136 / 1,288. Tier 1 needs at least 6 folds, because with 5 folds the smallest possible p is 0.0625.
* [x] **A4. Replace the separate drop-down boxes with one tier selector**, each tier shown with its meaning. Drop the "1,643 TFs listed" count. Result: done.
* [x] **A5. Remove TF-list entries named AC… (e.g. AC008770.3)**; these are unnamed loci. Only the pages change; TF_simplified.txt stays as it is. Result: done; no AC loci on the pages
* [ ] 

## B. New experiments: cross-input tests (one separate HTML)

**For the paper**

* [x] **B1.** Give H3K27ac as input to the ATAC model.
* [x] **B2.** Give ATAC as input to the H3K27ac model.
* [x] **B3.** Give only H3K27ac, or only ATAC, to the ATAC + H3K27ac model.
* [x] **B4.** Run B1–B3 for every TF that has a model. Show the results in a separate HTML page. Result (2026-12-06, review folder 10): human: every cross-input use is usable; the ATAC model on H3K27ac peaks beats the H3K27ac model (0.598 → 0.618); the H3K27ac model on ATAC loses 0.04; the ATAC + H3K27ac model with one input missing loses ≤ 0.02. Mouse: the ATAC model on H3K27ac is usable and better (0.589 → 0.623); the H3K27ac model on ATAC and the ATAC + H3K27ac model without H3K27ac are worse; without ATAC is usable. A missing input given as 0 or as NaN gives identical results. Pages: [human HTML](https://craftgrn-setup.web.app/r/m1/Module1_cross_input_human.html), [mouse HTML](https://craftgrn-setup.web.app/r/m1/Module1_cross_input_mouse.html), [summary PDF](https://craftgrn-setup.web.app/r/m1/Module1_cross_input_summary.pdf).
* [ ] B5. Compare TFs that perform better with or without motif inputs; explain why in a pdf report
* [ ] B6. Compare cell type, tissue type, mismatched

## C. Coverage

* [x] **C1. Run the without-motif model for every TF that has training rows**, not only the TFs in the main grid. Result (2026-12-06, review folder 10): run for every remaining TF × input; + motif beats without motif in every species × input (TF-specific AUROC +0.01 to +0.17). Shown in the same pages as B4 (without-motif section): [human HTML](https://craftgrn-setup.web.app/r/m1/Module1_cross_input_human.html), [mouse HTML](https://craftgrn-setup.web.app/r/m1/Module1_cross_input_mouse.html), [summary PDF](https://craftgrn-setup.web.app/r/m1/Module1_cross_input_summary.pdf).

## D. AlphaGenome 2 (AG2)

* [x] **D1. When AG2 works well for a TF, highlight AG2 as the selected method.** The rule is written before the results: AG2 must beat our chosen model on folds not in AlphaGenome's training data. The affected TFs come to the user for a yes before the model choices change; AG2 is used only when a key is supplied. Result: AG2 is marked selected for 26 TF × input (human: CTCF, YY1, ZFX, ZNF143, GABPA, MYC, TBP, REST, CREB1, E2F1, ETS1, JUND, SPI1; mouse: CTCF, IRF4, MYC). Rule: at least 5 folds, exact Wilcoxon p < 0.05 and a gain of at least 0.005 on both AUROC and AUPRC. Model choices are not changed; this waits for the user's yes.
* [ ] **D2. For the paper: explain why AG2 beats our models for some TFs** (e.g. CTCF and similar factors). Interim: AG2 leads mainly for TFs that bind at promoters (rho +0.72), and only partly TF-specifically. Our models lead where the TF's motif is strong. CTCF is the exception. The final PDF is pending.

## E. Manuscript Figure 1

* [ ] **E1. Figure 1 draft (3 main pages) and panel E locus options** for the user to review. Status 2026-12-07: draft rebuilt in the measured style of module1_2_realigned.ai; panel E = the user's one-page loci (HPAF-II KLF5 PCK2 / LAMC2, AsPC1 HNF4A EPCAM / ELF3, HPAC FOSL2 MMP7 / CDH1), all held out; options gallery 47 human + 10 mouse loci with IDs. Panel 8 rerun on the frozen training set: same-tissue / same-cell rows still worse than all rows. [Draft](https://craftgrn-setup.web.app/r/m1/Module1_Fig1_draft.pdf), [panel E options](https://craftgrn-setup.web.app/r/m1/Module1_Fig1_panelE_options.pdf).
