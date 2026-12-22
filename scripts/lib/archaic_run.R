#!/usr/bin/env Rscript
# Estimate Neanderthal ancestry by f4 ratio, with ADMIXTOOLS2.
#
#   alpha = f4(Altai, Chimp; X, Mbuti) / f4(Altai, Chimp; Vindija, Mbuti)
#
# Every population in the setup file's test list is estimated alongside the
# target, using the same statistic and the same SNPs. That is deliberate: the
# published anchors (French ~1.8-2.0%, East Asians above Europeans, Africans
# near zero) are the only practical check that the setup is right, and they
# also give the target's number something to be read against.
#
# Usage: archaic_run.R <plink_prefix> <setup.tsv> <outdir> [maxmiss] [blgsize]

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

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: archaic_run.R <prefix> <setup.tsv> <outdir> [maxmiss] [blgsize]")
prefix  <- args[1]
setup   <- args[2]
outdir  <- args[3]
maxmiss <- if (length(args) >= 4) as.numeric(args[4]) else 0
blgsize <- if (length(args) >= 5) as.numeric(args[5]) else 0.05

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
stamp <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# --- read the setup ---------------------------------------------------------
lines <- readLines(setup, warn = FALSE)
lines <- lines[nzchar(trimws(lines)) & !startsWith(trimws(lines), "#")]
cells <- strsplit(lines, "\t")
cells <- cells[lengths(cells) >= 3]
kind  <- trimws(vapply(cells, `[`, "", 1))
name  <- trimws(vapply(cells, `[`, "", 2))
value <- trimws(vapply(cells, `[`, "", 3))
note  <- vapply(cells, function(x) if (length(x) >= 5) trimws(x[5]) else "", "")

tests <- name[kind == "test"]
test_note <- setNames(note[kind == "test"], tests)
templates <- value[kind == "template"]
tpl_names <- name[kind == "template"]
tpl_note <- setNames(note[kind == "template"], tpl_names)
if (!length(templates)) stop("the setup file defines no template rows")

fam <- read.table(paste0(prefix, ".fam"), stringsAsFactors = FALSE)
target <- tail(fam$V1, 1)
present <- unique(fam$V1)

# The target is estimated first, then the anchors.
subjects <- c(target, setdiff(tests, target))
absent <- setdiff(subjects, present)
if (length(absent)) {
  stamp("not in the dataset, skipping: ", paste(absent, collapse = ", "))
  subjects <- setdiff(subjects, absent)
}

# --- build the ratio table --------------------------------------------------
rows <- list()
for (i in seq_along(templates)) {
  five <- trimws(strsplit(templates[i], ";")[[1]])
  if (length(five) != 5) {
    stamp("template ", tpl_names[i], " does not name five populations; skipped")
    next
  }
  fixed <- setdiff(five, "@TEST")
  gone <- setdiff(fixed, present)
  if (length(gone)) {
    stamp("template ", tpl_names[i], " needs ", paste(gone, collapse = ", "),
          ", which the dataset lacks; skipped")
    next
  }
  for (s in subjects) {
    rows[[length(rows) + 1]] <- data.frame(
      statistic = tpl_names[i], population = s,
      p1 = five[1], p2 = five[2],
      p3 = ifelse(five[3] == "@TEST", s, five[3]),
      p4 = five[4],
      p5 = ifelse(five[5] == "@TEST", s, five[5]),
      stringsAsFactors = FALSE)
  }
}
if (!length(rows)) stop("no ratio could be built from the setup file")
tab <- do.call(rbind, rows)

pops <- unique(c(as.matrix(tab[, c("p1", "p2", "p3", "p4", "p5")])))
stamp("target: ", target, "; ", length(subjects), " population(s) estimated; ",
      nrow(tab), " ratio(s) over ", length(pops), " populations")

f2dir <- file.path(outdir, "f2")
stamp("computing f2 blocks (the slow part)")
invisible(extract_f2(prefix, f2dir, pops = pops, maxmiss = maxmiss,
                     blgsize = blgsize, overwrite = TRUE, verbose = FALSE))
stamp("f2 blocks done")

stamp("computing f4 ratios")
res <- qpf4ratio(f2dir, as.matrix(tab[, c("p1", "p2", "p3", "p4", "p5")]),
                 blgsize = blgsize, verbose = FALSE)
res <- as.data.frame(res)

# Column names have moved between ADMIXTOOLS2 versions; find them by meaning
# rather than trusting a fixed position.
pick <- function(cands) { h <- intersect(cands, names(res)); if (length(h)) h[1] else NA_character_ }
a_col  <- pick(c("alpha", "est", "ratio"))
se_col <- pick(c("se", "stderr"))
z_col  <- pick(c("z", "zscore", "Z"))
if (is.na(a_col)) {
  stamp("unexpected qpf4ratio output; columns are: ", paste(names(res), collapse = ", "))
  stop("cannot find the estimate column in qpf4ratio output")
}

out <- data.frame(
  statistic = tab$statistic,
  population = tab$population,
  neanderthal_pct = 100 * res[[a_col]],
  se_pct = if (!is.na(se_col)) 100 * res[[se_col]] else NA_real_,
  z = if (!is.na(z_col)) res[[z_col]] else NA_real_,
  is_target = tab$population == target,
  note = ifelse(tab$population == target, "your genome",
                ifelse(tab$population %in% names(test_note),
                       test_note[tab$population], "")),
  stringsAsFactors = FALSE)
out$ci_low_pct <- out$neanderthal_pct - 1.96 * out$se_pct
out$ci_high_pct <- out$neanderthal_pct + 1.96 * out$se_pct

headline <- tpl_names[1]
main <- out[out$statistic == headline, ]
main <- main[order(-main$neanderthal_pct), ]
rest <- out[out$statistic != headline, ]
write.table(rbind(main, rest[order(rest$statistic, -rest$neanderthal_pct), ]),
            file.path(outdir, "neanderthal.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")

# --- plain-text summary -----------------------------------------------------
fmt <- function(r) sprintf("  %-14s %6.2f%%  (%.2f to %.2f)%s",
                           r$population, r$neanderthal_pct,
                           r$ci_low_pct, r$ci_high_pct,
                           if (isTRUE(r$is_target)) "   <- you" else "")
txt <- c(
  "Neanderthal ancestry, by f4 ratio",
  "=================================",
  "",
  paste0("Statistic: ", headline),
  paste0("Target: ", target),
  "",
  "Every population below was computed from the same statistic and the same",
  "SNPs, so they are comparable with each other. The absolute values are",
  "biased by the Human Origins array, which was designed from present-day",
  "human variation and so under-samples archaic sites. Read the ranking.",
  "",
  vapply(seq_len(nrow(main)), function(i) fmt(main[i, ]), ""),
  "",
  "A value near zero, or slightly below it, is what an African population",
  "should give: the statistic is measured against Mbuti, so another African",
  "has nothing extra to show and noise can carry it just under zero. It is a",
  "sign the statistic is behaving, not a person with negative ancestry.",
  "")

if (length(unique(out$statistic)) > 1) {
  second <- unique(out$statistic)[2]
  a <- main$neanderthal_pct[match(target, main$population)]
  b <- out$neanderthal_pct[out$statistic == second & out$population == target]
  if (length(b) == 1 && is.finite(a) && is.finite(b)) {
    txt <- c(txt,
      paste0("Cross-check with a different Neanderthal as the denominator (",
             second, "):"),
      sprintf("  %.3f%% against %.3f%% -- a difference of %.3f points.", a, b, abs(a - b)),
      if (abs(a - b) > 0.5)
        "  That is a larger gap than the two should show; treat both as soft."
      else
        paste("  The two agree. Both are late Neanderthals close to the population",
              "that\n  actually interbred with us, so near-identical answers are",
              "expected; what\n  this rules out is the result riding on one archaic",
              "genome's own drift."),
      "")
  }
}

afr <- main$neanderthal_pct[main$population %in% c("Yoruba", "Mbuti")]
eur <- main$neanderthal_pct[main$population %in% c("French", "Sardinian", "Basque")]
eas <- main$neanderthal_pct[main$population %in% c("Han", "Dai")]
checks <- c(
  if (length(afr) && length(eur))
    sprintf("  %s African below European (%.2f%% vs %.2f%%)",
            if (max(afr) < min(eur)) "PASS" else "FAIL", max(afr), min(eur)),
  if (length(eur) && length(eas))
    sprintf("  %s East Asian at or above European (%.2f%% vs %.2f%%)",
            if (mean(eas) >= mean(eur) - 0.1) "PASS" else "FAIL", mean(eas), mean(eur)),
  if (length(eur))
    sprintf("  %s European in the published 1-3%% range (%.2f%%)",
            if (mean(eur) > 1 && mean(eur) < 3) "PASS" else "CHECK", mean(eur)))
if (length(checks)) {
  txt <- c(txt, "Sanity checks against published expectations:", checks, "",
           "A FAIL here means the setup is wrong and every number above,",
           "including yours, should be discarded.", "")
}
writeLines(txt, file.path(outdir, "summary.txt"))
cat(paste(txt, collapse = "\n"), "\n")
stamp("wrote ", file.path(outdir, "neanderthal.tsv"))
