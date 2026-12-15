# Which model scores a TF (same rules as Python choose.py).
#
# Candidates per TF and input: the ready-made model ("craftgrn"), AlphaGenome 2 ("alphagenome", only with a key)
# and the models in your model store. The auto pick scores every candidate on your evaluation rows when you have
# them (highest TF-specific AUPRC wins); otherwise each candidate's stored held-out TF-specific AUPRC decides
# ("different tests"). AlphaGenome's stored score is the median TF-specific AUPRC over the cell lines of our test
# data that are not in AlphaGenome's own training (shared/models/alphagenome_<genome>.tsv, written by
# dev/alphagenome_heldout.py); it is shown and it orders AlphaGenome against your own models. It never decides
# AlphaGenome against the ready-made model: that was decided on the SAME held-out cell lines (a "default" line beat
# the model there and stays just above it, a "fallback" line stays below it), and the two stored medians come from
# different cell lines, so they are not a like-for-like comparison. The motif fallback is used only when there is no
# candidate.

.tier_num <- c(A = 1L, B = 2L, C = 3L, F = 4L)
.priority <- c("alphagenome default" = 0L, craftgrn = 1L, user = 2L, "alphagenome fallback" = 3L, fallback = 4L)
.ag_test <- "held-out cell lines (not in AlphaGenome training)"
.ag_not_paired <- "not the cell lines the ready-made model was tested on"

# AlphaGenome's held-out TF-specific AUPRC and the test it comes from: its stored score (heldout_auprc, median over
# the held-out cell lines that are not in AlphaGenome's training) when the line has one; otherwise its place by
# kind, as before any score was stored. Those cell lines are not the ones the ready-made model was tested on, so
# the two scores are not a like-for-like comparison (see .paired_place).
.ag_score <- function(al, cg_auprc, has_model) {
  a <- if ("heldout_auprc" %in% names(al)) .num(al$heldout_auprc) else NA_real_
  if (!is.na(a)) {
    n <- if ("heldout_n" %in% names(al)) as.character(al$heldout_n) else ""
    return(list(auprc = a, test = if (grepl("^[0-9]+$", n))
      sprintf("%s (n = %s; %s)", .ag_test, n, .ag_not_paired) else .ag_test))
  }
  if (al$use == "default" && has_model)
    return(list(auprc = cg_auprc, test = "beat the ready-made model (no stored score)"))
  list(auprc = NA_real_, test = "no stored score")
}

.cand <- function(name, kind, priority, auprc = NA_real_, test = "", line = NULL, how = "native", path = NULL,
                  model = NULL, card = NULL) {
  list(name = name, kind = kind, priority = unname(priority), auprc = auprc, test = test, line = line, how = how,
       path = path, model = model, card = card)
}

# Ready-made models' held-out TF-specific AUPRC by "TF upper|input": list(auprc, test, n).
.heldout_table <- function(genome) {
  key <- paste0("heldout_", genome)
  if (is.null(.reg_env[[key]])) {
    t <- utils::read.delim(.shared("models", paste0("heldout_", genome, ".tsv")), colClasses = "character",
                           na.strings = character(), quote = "", comment.char = "")
    a <- suppressWarnings(as.numeric(ifelse(t$tf_specific_auprc %in% c("", "NA"), NA, t$tf_specific_auprc)))
    n <- ifelse(grepl("^[0-9]+$", t$n_held_out), suppressWarnings(as.integer(t$n_held_out)), 0L)
    .reg_env[[key]] <- list(key = paste0(toupper(t$tf), "|", t$input), auprc = a, test = t$evaluation, n = n)
  }
  .reg_env[[key]]
}

.heldout_get <- function(genome, tf, input) {
  h <- .heldout_table(genome)
  i <- match(paste0(toupper(tf), "|", input), h$key)
  if (is.na(i)) NULL else list(auprc = h$auprc[i], test = h$test[i], n = h$n[i])
}

.num <- function(x) {
  if (is.null(x) || length(x) != 1L) return(NA_real_)
  v <- suppressWarnings(as.numeric(x))
  if (is.na(v)) NA_real_ else v
}

# Keep AlphaGenome's place against the ready-made model: a "default" line above it, a "fallback" line below it.
# That place was decided on the SAME held-out cell lines (AlphaGenome scored on the model's own test folds). The
# stored scores are medians over different cell lines, often very few of them, so they order AlphaGenome against
# your own models, where there is no such paired test, but never move this pair.
.paired_place <- function(cands) {
  kinds <- vapply(cands, function(c) c$kind, "")
  i <- which(kinds == "alphagenome")[1L]
  j <- which(kinds == "craftgrn")[1L]
  if (is.na(i) || is.na(j)) return(cands)
  default <- cands[[i]]$priority == .priority[["alphagenome default"]]
  if (default == (i < j)) return(cands)
  rest <- cands[-i]
  k <- which(vapply(rest, function(c) c$kind, "") == "craftgrn")[1L]
  append(rest, cands[i], after = if (default) k - 1L else k)
}

# Best first: candidates with a score by score (high first), then the rest; ties by priority, then name.
# AlphaGenome keeps its paired place against the ready-made model (.paired_place).
.order_cands <- function(cands) {
  if (!length(cands)) return(cands)
  a <- vapply(cands, function(c) c$auprc, 0)
  o <- order(is.na(a), ifelse(is.na(a), 0, -a), vapply(cands, function(c) c$priority, 0L),
             vapply(cands, function(c) c$name, ""), method = "radix")
  .paired_place(cands[o])
}

# craftgrn / alphagenome / fallback candidates of a TF for one input.
.ready_made_cands <- function(genome, tf, input, with_key) {
  out <- list()
  hit <- .resolve(genome, tf, input)
  cg <- NA_real_
  if (!is.null(hit) && hit$entry$kind == "model") {
    ho <- .heldout_get(genome, tf, hit$entry$input)
    cg <- if (is.null(ho)) NA_real_ else ho$auprc
    test <- if (is.null(ho)) "" else sprintf("%s (n = %d)", ho$test, ho$n)
    out[[1L]] <- .cand("craftgrn", "craftgrn", .priority["craftgrn"], cg, test, hit$entry, hit$how)
  } else if (!is.null(hit)) {
    out[[1L]] <- .cand("fallback", "fallback", .priority["fallback"], line = hit$entry, how = "fallback")
  }
  a <- .alphagenome_lines(genome)
  a <- a[toupper(a$tf) == toupper(tf) & a$input == input, , drop = FALSE]
  if (with_key && nrow(a)) {
    al <- a[1L, ]
    has_model <- length(out) && out[[1L]]$kind == "craftgrn"
    if (al$use == "default" || !has_model) {
      s <- .ag_score(al, cg, has_model)
      prio <- .priority[if (al$use == "default" && has_model) "alphagenome default" else "alphagenome fallback"]
      out[[length(out) + 1L]] <- .cand("alphagenome", "alphagenome", prio, s$auprc, s$test, al)
    }
  }
  out
}

.user_test <- function(card) {
  ho <- card$held_out
  if (length(ho)) sprintf("%s (n = %d)", ho[[1L]]$evaluation, length(ho)) else ""
}

# Your stored models of a TF (any input).
.user_cands <- function(genome, tf) {
  s <- .stored(genome)
  cards <- .stored_cards(genome)
  out <- list()
  for (nm in names(cards)) {
    card <- cards[[nm]]
    if (toupper(as.character(card$tf)) != toupper(tf)) next
    out[[length(out) + 1L]] <- .cand(nm, "user", .priority["user"], .num(card$held_out_auprc), .user_test(card),
                                     path = s[[nm]], card = card)
  }
  out
}

# A model fits a sample when the sample has the data types it reads, and a FASTA when it uses the motif.
.fits <- function(card, sr, fasta) {
  feats <- as.character(unlist(card$features))
  have <- c(if (!is.null(sr$atac)) "f_atac", if (!is.null(sr$k27)) "f_k27")
  if (!all(intersect(c("f_atac", "f_k27"), feats) %in% have)) return(FALSE)
  !(any(c("f_pwm", "f_dn") %in% feats) && is.null(fasta))
}

.load_cand <- function(c, genome) {
  if (!is.null(c$model)) return(c$model)
  m <- .read_model(c$path, genome = genome)
  if (is.null(m$card$name)) m$card$name <- c$name
  m
}

# Row order of a sorted model table, with AlphaGenome kept in its paired place per TF and data type (.paired_place).
.paired_place_rows <- function(d) {
  out <- integer()
  grp <- paste0(toupper(d$tf), "|", d$input)
  for (g in unique(grp)) {
    i <- which(grp == g)
    a <- i[d$.kind[i] == "AlphaGenome 2"][1L]
    c <- i[d$model[i] == "craftgrn"][1L]
    if (!is.na(a) && !is.na(c)) {
      default <- d$.prio[a] == .priority[["alphagenome default"]]
      if (default != (a < c)) {
        i <- i[i != a]
        k <- which(i == c)
        i <- append(i, a, after = if (default) k - 1L else k)
      }
    }
    out <- c(out, i)
  }
  out
}

.keep_rows <- function(t, keep) {
  if (!nrow(t)) return(logical())
  unname(mapply(keep, t$tf, t$input))
}

#' List the models that can score each TF
#'
#' Shows, for each transcription factor (TF) and data type, every model that can score it: the ready-made CraftGRN
#' model (`"craftgrn"`), AlphaGenome 2 (`"alphagenome"`, used only with an AlphaGenome API key), your own models
#' (made with [train_local_tfbs_model()]) and the simple motif score used when there is no model (`"fallback"`).
#' Within each TF and data type the rows are sorted best first by their held-out score, and the model
#' [predict_tfbs()] picks by itself is marked in `auto_pick`. Nothing is downloaded.
#'
#' @param genome `"hg38"` (human) or `"mm10"` (mouse).
#' @param input Show only one data type: `"ATAC"`, `"DNase"`, `"H3K27ac"` or `"ATAC+H3K27ac"`. Leave empty to show
#'   all.
#' @param tfs Show only these TFs, for example `c("CTCF", "GATA1")`. Leave empty to show all.
#' @return A table with one row per TF, data type and model. Columns:
#' * `tf`, `input`: the TF and the data type;
#' * `model`: `"craftgrn"`, `"alphagenome"`, `"fallback"` or the name of your model;
#' * `training_tier`: how much training data the model had: 1 = 3 or more cell types, 2 = 2, 3 = 1, 4 = no
#'   training (fallback); empty for AlphaGenome;
#' * `held_out_auprc`: the TF-specific AUPRC on data the model was not trained on (0.5 = no better than how open
#'   the regions are; higher is better). Empty when there is none;
#' * `held_out_test`: how that score was measured (for example `"held-out cell lines (n = 5)"`). Scores from
#'   different tests are not strictly comparable: AlphaGenome's score comes from other cell lines than the
#'   ready-made model's, and whether AlphaGenome or the ready-made model is used was decided on the same cell lines
#'   for both, not by these two numbers;
#' * `auto_pick`: `TRUE` for the model [predict_tfbs()] uses when you do not choose one and give no AlphaGenome key.
#'   With a key, an `"alphagenome"` row ranked above it is used instead. When your metadata has evaluation rows for
#'   the TF, [predict_tfbs()] tests the models on them and may pick another one;
#' * `features`: what the model looks at (`f_atac` / `f_k27` = peak signal, `f_pwm` = known DNA motif, `f_dn` =
#'   motif learned from the data);
#' * `cutoff_p50`, `cutoff_p60`, `cutoff_p70`: the `binding_score` cutoffs that [predict_tfbs()] uses for
#'   `target_precision` 0.5, 0.6 and 0.7 (empty = no cutoff; `cutoff_note` says why);
#' * `bytes`: download size of a ready-made model.
#' @examples
#' models <- list_tfbs_models("hg38", "ATAC", tfs = "CTCF")
#' models[1, c("tf", "model", "held_out_auprc", "auto_pick")]
#' @export
list_tfbs_models <- function(genome, input = NULL, tfs = NULL) {
  g <- .check_genome(genome)
  if (!is.null(input) && !input %in% .input_keys)
    stop("input must be one of ", paste(.input_keys, collapse = ", "), call. = FALSE)
  cc <- unname(.cutoff_cols)
  out_cols <- c("tf", "input", "model", "training_tier", "held_out_auprc", "held_out_test", "auto_pick", "features",
                cc, "cutoff_note", "bytes")
  want <- if (!is.null(tfs)) toupper(tfs)
  keep <- function(tf, i) (is.null(want) || toupper(tf) %in% want) && (is.null(input) || i == input)
  rows <- list()
  add <- function(tf, i, model, kind, tier, auprc, test, prio, features, cuts, note, bytes) {
    rows[[length(rows) + 1L]] <<- c(list(tf = tf, input = i, model = model, .kind = kind, training_tier = tier,
                                         held_out_auprc = auprc, held_out_test = test, .prio = prio,
                                         features = features), stats::setNames(as.list(cuts), cc),
                                    list(cutoff_note = note, bytes = bytes))
  }
  reg <- .registry(g)
  reg <- reg[.keep_rows(reg, keep), , drop = FALSE]
  has_model <- list()
  for (k in seq_len(nrow(reg))) {
    e <- reg[k, ]
    cuts <- unlist(e[cc])
    if (e$kind == "model") {
      h <- .heldout_get(g, e$tf, e$input)
      a <- if (is.null(h)) NA_real_ else h$auprc
      add(e$tf, e$input, "craftgrn", "model", unname(.tier_num[e$tier]), a,
          if (is.null(h)) "" else sprintf("%s (n = %d)", h$test, h$n), .priority[["craftgrn"]], e$features, cuts,
          e$cutoff_note, e$bytes)
      has_model[[paste0(toupper(e$tf), "|", e$input)]] <- a
    } else {
      add(e$tf, e$input, "fallback", "fallback", 4L, NA_real_, "", .priority[["fallback"]], e$features, cuts,
          e$cutoff_note, e$bytes)
    }
  }
  ag <- .alphagenome_lines(g)
  ag <- ag[.keep_rows(ag, keep), , drop = FALSE]
  for (k in seq_len(nrow(ag))) {
    a <- ag[k, ]
    key <- paste0(toupper(a$tf), "|", a$input)
    cuts <- unlist(a[cc])
    hm <- !is.null(has_model[[key]])
    default <- a$use == "default" && hm
    s <- .ag_score(a, if (hm) has_model[[key]] else NA_real_, hm)
    add(a$tf, a$input, "alphagenome", "AlphaGenome 2", NA_integer_, s$auprc, s$test,
        .priority[[if (default) "alphagenome default" else "alphagenome fallback"]], "", cuts, a$cutoff_note, 0)
  }
  cards <- .stored_cards(g)
  for (nm in names(cards)) {
    card <- cards[[nm]]
    i <- gsub(" + ", "+", as.character(card$input), fixed = TRUE)
    if (!keep(card$tf, i)) next
    nct <- length(unlist(card$training_cell_types))
    cuts <- vapply(cc, function(x) .num(card[[x]]), 0)
    has_cut <- any(vapply(cc, function(x) {
      v <- card[[x]]
      !is.null(v) && length(v) == 1L && !is.na(v) && !identical(v, 0) && !identical(v, 0L)
    }, TRUE))
    add(as.character(card$tf), i, nm, "your model", if (nct >= 3L) 1L else if (nct == 2L) 2L else 3L,
        .num(card$held_out_auprc), .user_test(card), .priority[["user"]],
        paste(unlist(card$features), collapse = ";"), cuts, if (has_cut) "" else "your model has no cutoff", 0)
  }
  if (!length(rows)) {
    out <- data.frame(matrix(nrow = 0L, ncol = length(out_cols)))
    names(out) <- out_cols
    return(out)
  }
  d <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  ii <- match(d$input, .input_keys)
  o <- order(toupper(d$tf), ii, is.na(d$held_out_auprc), -ifelse(is.na(d$held_out_auprc), 0, d$held_out_auprc),
             d$.prio, d$model, method = "radix")
  d <- d[o, , drop = FALSE]
  d <- d[.paired_place_rows(d), , drop = FALSE]
  keyless <- d$.kind != "AlphaGenome 2"
  grp <- paste0(toupper(d$tf), "|", d$input)
  d$auto_pick <- FALSE
  d$auto_pick[which(keyless)[!duplicated(grp[keyless])]] <- TRUE
  d$training_tier <- as.integer(d$training_tier)
  d$bytes <- as.numeric(d$bytes)
  d <- d[out_cols]
  rownames(d) <- NULL
  d
}

# A model you named: "craftgrn", "alphagenome", the name of a stored model, a model folder or a model. Returns the
# candidate (stored model / folder), or the string "craftgrn" / "alphagenome".
.resolve_user <- function(spec, genome) {
  if (inherits(spec, "craftgrn_tfbs_model")) {
    nm <- if (!is.null(spec$card$name)) spec$card$name else paste0(spec$card$tf, "_model")
    return(.cand(nm, "user", .priority["user"], model = spec))
  }
  s <- as.character(spec)
  if (tolower(s) %in% c("craftgrn", "alphagenome")) return(tolower(s))
  p <- .store_find(genome, s)
  if (!is.null(p)) return(.cand(basename(p), "user", .priority["user"], path = p))
  if (file.exists(file.path(s, "model.json"))) return(.cand(basename(normalizePath(s)), "user", .priority["user"],
                                                             path = s))
  nms <- sort(names(.stored(genome)), method = "radix")
  stop("model '", s, "' not found: give 'craftgrn', 'alphagenome', the name of one of your models",
       if (length(nms)) paste0(" (", paste(nms, collapse = ", "), ")") else
         " (you have none; see train_local_tfbs_model())", " or the folder of a model", call. = FALSE)
}

# Your choices, keyed "TF upper|data type": metadata rows with assay "model", then the `models` argument (wins). A
# model row's file_type names the data type it holds for; "" (file_type "model") holds for every data type, and so
# does every entry of the `models` argument.
.user_specs <- function(md, models, genome) {
  out <- list()
  if (!is.null(md) && "assay" %in% names(md)) {
    mr <- md[md$assay == "model", , drop = FALSE]
    for (k in seq_len(nrow(mr)))
      out[[paste0(toupper(mr$tf[k]), "|", .model_input(mr$file_type[k]))]] <- mr$path[k]
  }
  if (is.character(models) && length(models) == 1L && is.null(names(models))) {
    ms <- .load_model_dir(models, genome)
    for (k in names(ms)) out[[paste0(k, "|")]] <- ms[[k]]
  } else if (length(models)) {
    if (is.null(names(models)) || any(!nzchar(names(models))))
      stop("give models named by TF, for example c(GATA1 = \"GATA1_nutrient\")", call. = FALSE)
    for (k in names(models)) out[[paste0(toupper(k), "|")]] <- models[[k]]
  }
  out
}

# Your choice for a TF and data type: the row naming that data type, else the one that holds for every type.
.spec_for <- function(specs, tf, input) {
  s <- specs[[paste0(toupper(tf), "|", input)]]
  if (is.null(s)) specs[[paste0(toupper(tf), "|")]] else s
}

# TF of a spec key "TF upper|data type".
.spec_tf <- function(key) sub("\\|.*$", "", key)
