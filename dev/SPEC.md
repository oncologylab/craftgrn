# CraftGRN v0.2 package spec (Module 1 / CraftTFBS) - maintainer document

## Public API (identical in R and Python)

| Function | Purpose |
|---|---|
| create_craftgrn_object(metadata, output_dir, base_dir) | validate the metadata table, write the project folder |
| load_craftgrn_object(dir) | reopen a project (metadata, predictions) |
| list_tfbs_models(genome, input, tfs) | one row per TF x input x model (ready-made, AlphaGenome, your stored models), best first, auto_pick flag |
| download_tfbs_models(genome, tfs, input, cache) | fetch the ready-made bundle ahead of time (not in the docs table) |
| remove_tfbs_model(name, genome) | delete one of your stored models |
| predict_tfbs(obj, tfs, samples, models, fasta, cache, model_dir, threads, target_precision, alphagenome_key, verbose) | score every region of every input sample; models argument > metadata assay = model rows > auto pick |
| train_local_tfbs_model(table, tf, name, config, ..., overwrite) | per-TF models from the user's own table (role training_label) saved in the model store as <TF>_<name> |
| evaluate_tfbs(obj, tfs, models, ...) | held-out TF-specific AUROC / AUPRC on ChIP with role evaluation |
| export_tfbs(obj, path, format, bound_only) | narrowPeak / BED per sample x TF |
| training_config(...) (R) / TrainingConfig (Python) | tuning grid and sampling settings |
CLI (Python): craftgrn init / models list|download|remove / tfbs predict|train|evaluate.

Metadata columns: sample_id, condition, cell_type, replicate, genome (hg38 | mm10), assay (ATAC, DNase, H3K27ac,
TF_ChIP, CUT&Tag, CUT&RUN, RNA, reference, model), tf, file_type (narrowPeak, bed, fasta, model or, on a model row,
the data type it holds for: ATAC | DNase | H3K27ac | ATAC+H3K27ac), path, role (input, training_label, evaluation). A
model row chooses the model of a TF (per TF and data type, never per sample: sample_id is ignored); two model rows
naming different models for the same TF and data type is an error. Output obj$tfbs / obj.tfbs: sample_id, tf, chrom, start, end, binding_score,
binding_call, model, input, source (craftgrn | alphagenome | fallback | the user's model name), chosen_by (auto | user).

## AlphaGenome 2 (shared/models/alphagenome_<genome>.tsv; dev/build_bundle.py --ag2, cutoffs dev/apply_cutoffs.py --ag2)
One line per (tf, input): use = default (picks.csv ag2_selected: AG2 beat the shipped model on held-out cell lines not in
AG training) or fallback (tier G / optional_fallback 'G:' rows: no trained model); factors + conditions = the TF's
CHIP_TF tracks in the AG2 panel (as the eval, episcope_test/tfbs_ag2_all_tfs_2026-11-30 frozen_7). Supersedes
models/ag2_fallback.csv (2026-11-27) and ag2_fallback_all_tfs.csv for the package. Used only with alphagenome_key /
ALPHAGENOME_API_KEY: a local model passed by the user wins; default lines replace the shipped model; fallback lines
replace only fallback / no-model kinds. Without a key: unchanged output + one message (count of TFs AG2 would score).
Held-out score (dev/alphagenome_heldout.py -> columns heldout_auprc / heldout_n / heldout_test): median ag2_mauprc_own
over the cell lines with in_ag_training false in the shipped Step 2b AG2 reference table
(metrics/ag2_reference_aud_audpickallN19.csv); hg38 154 / mm10 23 lines have one. choose.py / choose.R show it and
rank AlphaGenome against the user's own models by it; the AlphaGenome vs ready-made order stays the addendum 15
paired result (use = default just above the model, fallback below it) because the two medians are measured on
different cell lines (paired_place() / .paired_place; picks unchanged vs 0.3.0, checked over both registries).
Score (alphagenome.py, one file for R via reticulate and Python): 1 Mb windows tiled every 512 kb (central halves),
per 128 bp bin log1p(max(CHIP_TF, 0)) max over the TF's tracks as float16, per region max over its bins, then max over
the panel conditions; regions off chr1-22/19 + X -> NA. Cache <project>/alphagenome_cache/<genome>/<condition>/<chrom>/
w<start>.npz. Cutoffs: calibration/DECISION_RULE_ag2_20261214_171014.txt (same rule as the model cutoffs on the stored
AG2 eval scores of training rows not in AG training); run_ag2_20261214/ag2_cutoffs.csv: hg38 105 / mm10 22 lines with a
0.6 cutoff. Parity 2026-12-14: live API vs stored eval values (ATF2 ATAC, BMAL1 H3K27ac, CTCF H3K27ac; 900 regions)
r 0.99999, max |d| 0.027 (float16 steps; live vs live with another key: 0); R = Python max |d| 0.
binding_call = bound where binding_score >= the line's cutoff for target_precision (0.5 / 0.6 default / 0.7; registry
columns cutoff_p50 / cutoff_p60 / cutoff_p70 + cutoff_note). Cutoff = lowest score with precision >= t (and >= 50
called peaks) on the pooled held-out LOCO scores of the line's training rows (shipped recipe refit per fold; lines
without a LOCO fold: odd / even chromosome split; rule episcope_test/craftgrn_bundle_2026-12-10/calibration/
DECISION_RULE_20261210_041918.txt). NA cutoff -> binding_call NA (note 'no held-out score reaches precision t' or
'not yet calibrated'). Partial input reuses the native cutoff (note 'cutoff from native input'). Realised precision
depends on the bound share of the user's peaks (cutoffs reflect the training rows' prevalence).
Calibration run 2026-12-10 (calibration/run/cutoffs_final.csv; C8 reproduction vs stored Step 2b records: 183,028 / 183,028
identical). Lines with a cutoff at t = 0.5 / 0.6 / 0.7: 1,397 / 1,233 / 1,047 of 3,673 calibrated lines. By source (lines,
with a 0.6 cutoff, median prevalence, median recall at 0.6): LOCO refit 882, 597, 0.127, 0.10; chromosome split refit 996,
588, 0.095, 0.30; untrained fallback on training rows 1,795, 48, 0.190, 0.11 (1,717 fallback lines have no training row).
DNase, flagged-row (FX) and de novo (L2) lines: calibration/run/cutoffs_add67.csv (same rule, addenda 6-10a; reproduction
vs stored records exact on own and random-TF arms: FX 80,586 / 80,586 and 86,306 / 86,306); 1,323 lines, cutoff at
t = 0.5 / 0.6 / 0.7: 560 / 444 / 357 (lines, with a 0.6 cutoff, median prevalence, median recall at 0.6: DNase LOCO 153,
90, 0.061, 0.11; FX LOCO 424, 83, 0.048, 0.005; FX chromosome split 663, 220, 0.022, 0.37; de novo LOCO 14, 6, 0.136,
0.04; de novo chromosome split 62, 45, 0.129, 0.34); 7 de novo lines without a held-out unit stay 'not yet calibrated'.
Registry (all 4,996 lines): cutoff at t = 0.5 / 0.6 / 0.7 on 1,957 / 1,677 / 1,404; hg38 1,208 / 2,930 lines with a 0.6
cutoff, mm10 469 / 2,066 (mm10 fallback 1 / 1,240). Recall at 0.6 is low on LOCO lines (median 0.10): bound calls are
few but precise; use binding_score for ranking.

## Models (shared/models/registry_<genome>.tsv, built from episcope models/picks.csv)
One line per genome x TF x input (ATAC, DNase, H3K27ac, ATAC+H3K27ac): kind model (start / prior / blend scoring,
features f_atac f_k27 f_pwm f_dn f_prior) or fallback (untrained motif x signal, motif alone); archive + sha256.
Serving order: partial input (the TF's a16 pick model when serve_given_<input> = b, Step 4 cross-input rule; columns
serve_given_ATAC / serve_given_H3K27ac / serve_given_DNase (0.2.1), a missing column = empty) ->
native input -> subset
(DNase -> ATAC; ATAC+H3K27ac -> ATAC, then H3K27ac). AlphaGenome 2 (tier G) is NOT in v0.2.
hg38 2,932 lines (2,373 models, 559 fallbacks; 1,471 TFs); mm10 2,066 (823 models, 1,243 fallbacks; 1,135 TFs) (0.2.3).
0.2.1 registry: serve_given_* refreshed from picks.csv 8e0d2389 with `dev/build_bundle.py --serve-only <archive dir>`
(archives and sha256 unchanged, the 0.2.0 Zenodo bundles serve 0.2.1). A new 'b' on a part the archive does not score
with the matrices a full build would give it is left out (hg38 ASCL1 / CEBPA / RELA / TCF7L2 ATAC given H3K27ac keep
'c': the archive would need the TF's JASPAR K matrices); it needs a new archive in a later model release.
0.2.3 registry and archives: rebuilt from picks.csv ab80ac5e (shipped arm = highest median TF-specific AUPRC,
2026-12-11; data audit round 2, 2026-12-12); new Zenodo version with new bundles. 2,923 archives are byte-identical to 0.2.0,
194 changed, 79 new; the four 'c' lines above are now 'b'. Cutoffs: lines whose scoring is unchanged carry their 0.2.2
values exactly; 257 changed / new model lines are NA ("not yet calibrated ..."); retired models that became fallbacks
were recalibrated with the fallback recipe.
One .tar.gz per model, shipped as one uncompressed tar per genome (Zenodo, option A): craftgrn-models-0.2.3-<genome>.tar,
hg38 about 352 MB, mm10 about 92 MB, listed with sha256 / bytes in shared/models/bundles.tsv (dev/build_zenodo.py builds the
bundles, MANIFEST.md5 and zenodo_metadata.json OUTSIDE the repo). A genome's bundle is downloaded once, when a model of that
genome is first needed, to <cache>/bundles/<name>.part (Python resumes with an HTTP Range request, R retries cleanly), checked
by sha256 and only then renamed; a mismatch deletes the file and raises an error that says to rerun or use CRAFTGRN_MODEL_DIR.
Each model is unpacked from the bundle into a temporary folder, checked by its own sha256 and moved into place in one rename,
so an interrupted fetch never leaves a half-unpacked model. The bundles live in Zenodo record 25209877 (doi:10.5281/zenodo.25209877); CRAFTGRN_MODEL_URL overrides it ("{file}" = bundle name), CRAFTGRN_MODEL_DIR uses a local copy.
Licences: models: CC BY 4.0 (model files / bundles, zenodo_metadata.json); package code GPL-3 (R DESCRIPTION, Python
pyproject: code only).

## Feature engine (bit-compatible with the episcope training tables)
pct = average rank / n within the sample; peak union per file max, summed (ATAC / DNase) or max (H3K27ac);
ATAC + H3K27ac merged with bedtools merge -d 0 semantics; PWM log2(((c + 0.2) / (n + 0.8)) / 0.25), N = -1000,
max over positions / strands / matrices, -inf when shorter than the motif; prior bin = chrom index x 2e6 + mid // 200.
Motif matrices per model part: the library (HOCOMOCO v13 primary, else all JASPAR 2024 matrices of the TF) unless
the model card names `motif_parts` {A: ids, K: ids} with the matrices in the archive's motif.jaspar (the matrices its
training tables were scored with, found by dev/motif_scan.py; H3K27ac tables: JASPAR 2024 for 682 / 697 hg38 and
264 / 281 mm10 K parts outside the flagged-row sets). Registry columns
motif_A / motif_K record the matrix set scored per part ("HOCOMOCO:<id>", "JASPAR:<id>+<id>", "de novo"; fallbacks:
the library matrix on the input's part), motif_flags the models whose training tables disagree and the H3K27ac (K)
parts trained with a JASPAR matrix although the library has a HOCOMOCO matrix for the TF (user decision 2026-12-10, option
b: served with the trained matrix, note "K: trained with JASPAR matrix; HOCOMOCO retrain planned for a later release";
hg38 647 / mm10 252 lines, dev/k_jaspar_trained_lines.tsv, dev/k_jaspar_lines.py); list_models() shows
them in both languages (no motif_source column).
Speed: per sample the region sequences are read once and every TF's matrices are scanned in one pass
(threads: Python thread pool over 256 kb region chunks, R OpenMP over regions; float32 sums, results identical for
any thread count and between R and Python).

## Local training (cross-language deterministic)
ChIP capped at its 50,000 strongest peaks; label = pct of overlapping ChIP signal among bound regions; sampling by
sha256("sample_id|region") order (1,500 bound + 3,000 unbound); 2-fold grouped tuning over samples in hash order;
LightGBM regression, deterministic, force_row_wise, seed 0, grid num_leaves 7/31 x lr 0.05 x rounds 100/300 (the shipped models' grid);
held-out evaluation leave-one-cell-type-out (>= 2 cell types) else odd / even chromosomes.
