# CraftGRN v0.2 package spec (Module 1 / CraftTFBS) - maintainer document

## Public API (identical in R and Python)

| Function | Purpose |
|---|---|
| create_craftgrn_object(metadata, output_dir, base_dir) | validate the metadata table, write the project folder |
| load_craftgrn_object(dir) | reopen a project (metadata, predictions) |
| list_models(genome, input) / download_models(...) / load_model(path) / save_model(m, path) | shipped model registry and cache |
| predict_tfbs(obj, tfs, samples, models, fasta, cache, model_dir, threads, target_precision, verbose) | score every region of every input sample |
| train_tfbs_model(obj, tf, config, input, motif, evaluate) | local per-TF model from the user's ChIP (role training_label) |
| evaluate_tfbs(obj, tfs, models, ...) | held-out TF-specific AUROC / AUPRC on ChIP with role evaluation |
| combine_with_pretrained(local, ...) | 0.5 pct(local) + 0.5 pct(shipped) |
| export_tfbs(obj, path, format, bound_only) | narrowPeak / BED per sample x TF |
| training_config(...) (R) / TrainingConfig (Python) | tuning grid and sampling settings |
CLI (Python): craftgrn init / models list|download / tfbs predict.

Metadata columns: sample_id, condition, cell_type, replicate, genome (hg38 | mm10), assay (ATAC, DNase, H3K27ac,
TF_ChIP, TF_CUTandTag, TF_CUTandRUN, reference), tf, file_type (narrowPeak, bed, fasta), path, role (input,
training_label, evaluation). Output obj$tfbs / obj.tfbs: sample_id, tf, chrom, start, end, binding_score,
binding_call, model, input.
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
Registry: hg38 864 / 2,930 lines with a 0.6 cutoff, mm10 369 / 2,066 (mm10 fallback 1 / 1,240); DNase, flagged-row and
de novo lines 'not yet calibrated' (hg38 1,072, mm10 251). Recall at 0.6 is low on LOCO lines (median 0.10): bound calls
are few but precise; use binding_score for ranking.

## Models (shared/models/registry_<genome>.tsv, built from episcope models/picks.csv)
One line per genome x TF x input (ATAC, DNase, H3K27ac, ATAC+H3K27ac): kind model (start / prior / blend scoring,
features f_atac f_k27 f_pwm f_dn f_prior) or fallback (untrained motif x signal, motif alone); archive + sha256.
Serving order: partial input (the TF's a16 pick model when serve_given_<input> = b, Step 4 cross-input rule) ->
native input -> subset
(DNase -> ATAC; ATAC+H3K27ac -> ATAC, then H3K27ac). AlphaGenome 2 (tier G) is NOT in v0.2.
hg38 2,930 lines (2,375 models, 555 fallbacks; 1,469 TFs); mm10 2,066 (826 models, 1,240 fallbacks; 1,135 TFs).
Archives 354 MB (hg38) + 91 MB (mm10), one .tar.gz per model, downloaded on demand (hosting URL: placeholder).

## Feature engine (bit-compatible with the episcope training tables)
pct = average rank / n within the sample; peak union per file max, summed (ATAC / DNase) or max (H3K27ac);
ATAC + H3K27ac merged with bedtools merge -d 0 semantics; PWM log2(((c + 0.2) / (n + 0.8)) / 0.25), N = -1000,
max over positions / strands / matrices, -inf when shorter than the motif; prior bin = chrom index x 2e6 + mid // 200.
Motif matrices per model part: the library (HOCOMOCO v13 primary, else all JASPAR 2024 matrices of the TF) unless
the model card names `motif_parts` {A: ids, K: ids} with the matrices in the archive's motif.jaspar (the matrices its
training tables were scored with, found by dev/motif_scan.py; H3K27ac tables mostly JASPAR 2024). Registry columns
motif_A / motif_K record the matrix set scored per part ("HOCOMOCO:<id>", "JASPAR:<id>+<id>", "de novo"; fallbacks:
the library matrix on the input's part), motif_flags the models whose training tables disagree; list_models() shows
them in both languages (no motif_source column).
Speed: per sample the region sequences are read once and every TF's matrices are scanned in one pass
(threads: Python thread pool over 256 kb region chunks, R OpenMP over regions; float32 sums, results identical for
any thread count and between R and Python).

## Local training (cross-language deterministic)
ChIP capped at its 50,000 strongest peaks; label = pct of overlapping ChIP signal among bound regions; sampling by
sha256("sample_id|region") order (1,500 bound + 3,000 unbound); 2-fold grouped tuning over samples in hash order;
LightGBM regression, deterministic, force_row_wise, seed 0, grid num_leaves 7/15/31 x lr 0.05/0.1 x rounds 100/300;
held-out evaluation leave-one-cell-type-out (>= 2 cell types) else odd / even chromosomes.
