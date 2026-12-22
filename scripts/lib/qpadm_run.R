#!/usr/bin/env Rscript
# Run a set of qpAdm models with ADMIXTOOLS2 and write the results as TSV.
#
# What qpAdm adds over step 5: a model can be *rejected*. Step 5's admixture
# fit always returns percentages that sum to 100, whether or not the sources
# can actually produce the target. qpAdm computes a chi-square over the f4
# statistics relating the target to the outgroups, and a low p-value means no
# set of weights over these sources reproduces the target.
#
# Reading the output:
#   p > 0.05   the model is not rejected -- the sources *could* explain the
#              target. That is not proof they did.
#   p < 0.05   rejected. Something is missing or wrong, and the weights for
#              that model should not be quoted.
#   a weight outside [0, 1] is itself a sign the model is wrong, even if p is
#   comfortable.
#
# Usage: qpadm_run.R <plink_prefix> <models.tsv> <outdir> [maxmiss] [blgsize]

suppressWarnings(suppressMessages({
  lib <- Sys.getenv("R_LIBS_USER")
  if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
  ok <- requireNamespace("admixtools", quietly = TRUE)
}))
if (!ok) {
  cat("ERROR: the admixtools package is not installed.\n")
  cat("Install it with:  bash scripts/08_qpadm.sh -I\n")
  quit(status = 2)
}
suppressMessages(library(admixtools))
suppressMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: qpadm_run.R <prefix> <models.tsv> <outdir> [maxmiss] [blgsize]")
prefix  <- args[1]
modfile <- args[2]
outdir  <- args[3]
maxmiss <- if (length(args) >= 4) as.numeric(args[4]) else 0
blgsize <- if (length(args) >= 5) as.numeric(args[5]) else 0.05

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
stamp <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

models <- read.delim(modfile, stringsAsFactors = FALSE)
fam <- read.table(paste0(prefix, ".fam"), stringsAsFactors = FALSE)
target <- tail(fam$V1, 1)
present <- unique(fam$V1)

split_semi <- function(x) {
  if (is.na(x) || !nzchar(x)) character(0) else trimws(strsplit(x, ";")[[1]])
}

# Only keep models whose populations all made it into the dataset. A model
# silently missing a source would otherwise be reported as if it had been
# tested on the sources named.
keep <- rep(TRUE, nrow(models))
for (i in seq_len(nrow(models))) {
  pops <- c(split_semi(models$left[i]), split_semi(models$right[i]))
  absent <- setdiff(pops, present)
  if (length(absent)) {
    stamp("skipping model ", models$model[i], ": no individuals for ",
          paste(absent, collapse = ", "))
    keep[i] <- FALSE
  }
}
models <- models[keep, , drop = FALSE]
if (!nrow(models)) stop("no model has all of its populations in the dataset")

pops <- unique(c(target, unlist(lapply(models$left, split_semi)),
                 unlist(lapply(models$right, split_semi))))
stamp("target: ", target, "; ", length(pops), " populations; ",
      nrow(models), " model(s)")

f2dir <- file.path(outdir, "f2")
stamp("computing f2 blocks (this is the slow part)")
f2 <- extract_f2(prefix, f2dir, pops = pops, maxmiss = maxmiss,
                 blgsize = blgsize, overwrite = TRUE, verbose = FALSE)
nsnp <- tryCatch({
  cnt <- read_f2(f2dir, pops = pops, afprod = FALSE, counts = TRUE)
  round(mean(cnt[[2]][cnt[[2]] > 0], na.rm = TRUE))
}, error = function(e) NA_real_)
stamp("f2 blocks done", if (!is.na(nsnp)) paste0(" (~", nsnp, " SNPs per pair)") else "")

rows <- list(); wrows <- list()
for (i in seq_len(nrow(models))) {
  nm <- models$model[i]
  left <- split_semi(models$left[i])
  right <- split_semi(models$right[i])
  stamp("qpadm: ", nm, "  (", length(left), " sources, ", length(right), " outgroups)")
  res <- tryCatch(qpadm(f2dir, left = left, right = right, target = target,
                        verbose = FALSE),
                  error = function(e) { stamp("  failed: ", conditionMessage(e)); NULL })
  if (is.null(res)) {
    rows[[nm]] <- data.frame(model = nm, n_sources = length(left),
                             n_outgroups = length(right), p_value = NA_real_,
                             chisq = NA_real_, verdict = "did not run",
                             weights_in_range = NA, note = models$note[i])
    next
  }
  rd <- as.data.frame(res$rankdrop)
  this <- rd[rd$f4rank == length(left) - 1, , drop = FALSE]
  p <- if (nrow(this)) as.numeric(this$p[1]) else NA_real_
  chi <- if (nrow(this)) as.numeric(this$chisq[1]) else NA_real_

  w <- as.data.frame(res$weights)
  # Two tests, because either one alone gets a real case wrong.
  #
  # Against the standard error only: a source contributing nothing comes out a
  # little below zero and should not be called broken. That is why there is a
  # standard-error term at all.
  #
  # But a standard error can be enormous, and then it excuses anything. A model
  # with weights of 2.21 and -2.42 is not a model, however wide its error bars;
  # in fact huge error bars on absurd weights are the signature of sources so
  # collinear that the fit has come apart. So the grace period is capped: two
  # standard errors, but never more than 0.15 outside 0-1.
  se <- ifelse(is.na(w$se), 0, w$se)
  tol <- pmin(2 * se, 0.15)
  inrange <- all(w$weight >= -tol & w$weight <= 1 + tol, na.rm = TRUE)
  verdict <- if (is.na(p)) "no p-value" else if (p < 0.05) "rejected" else "not rejected"
  if (verdict == "not rejected" && !inrange) verdict <- "not rejected, weights out of range"

  rows[[nm]] <- data.frame(model = nm, n_sources = length(left),
                           n_outgroups = length(right), p_value = p, chisq = chi,
                           verdict = verdict, weights_in_range = inrange,
                           note = models$note[i])
  wrows[[nm]] <- data.frame(model = nm, source = w$left, weight = w$weight,
                            se = w$se, p_value = p, verdict = verdict)
  stamp("  p = ", signif(p, 3), "  -> ", verdict)
}

summary_df <- do.call(rbind, rows)
summary_df <- summary_df[order(-summary_df$p_value, na.last = TRUE), ]
write.table(summary_df, file.path(outdir, "models.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE, na = "")
if (length(wrows)) {
  write.table(do.call(rbind, wrows), file.path(outdir, "weights.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE, na = "")
}
writeLines(c(
  paste0("qpAdm (ADMIXTOOLS2 ", as.character(packageVersion("admixtools")), ")"),
  paste0("Target: ", target),
  paste0("SNPs per pair (mean): ", if (is.na(nsnp)) "unknown" else nsnp),
  paste0("maxmiss: ", maxmiss, "   block size: ", blgsize, " Morgans"),
  "",
  "A model with p < 0.05 is rejected: these sources cannot produce this",
  "genome. p > 0.05 means the model survives the test, not that it is true.",
  "Weights outside 0-1 mean the model is wrong even if p looks comfortable."
), file.path(outdir, "about.txt"))
stamp("wrote ", file.path(outdir, "models.tsv"))
