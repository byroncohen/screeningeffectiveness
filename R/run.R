# Running scenarios and blocks of scenarios, with per-scenario result files and resume.
#
# Vocabulary: a "scenario" is one row of a design (one set of input values); a "run" is one
# simulation of it (one call of sim_lai()); a "block" is a set of scenarios run with the same
# settings, e.g. "main" (625 scenarios x 1,000 runs) or "hub" (125 scenarios x 200 runs, lab
# workers on the hub nodes). Each scenario's runs are saved in their own file,
# output/<block>/scn_0001.rds etc., so a long job can stop and resume where it left off.

# All runs of one scenario. Run j: set.seed(j); network ((j-1) %% K) + 1; lab workers drawn
# at random (placement "random") or rows 1:20 ("hub").
# (Rows 1:20 are the 20 oldest nodes of the Barabasi-Albert network, which are among its most
# connected.) overrides: parameter values that replace the design's, e.g. list(sigma = 0.6)
# for a sensitivity block. Returns one row per run (the columns of summarize_run()) plus
# scenario_id, run, network_id and placement.
run_scenario <- function(row, networks, nsim, placement = c("random", "hub"), t_max = 100L,
                         fixes = fixes_all(), overrides = list()) {
  placement <- match.arg(placement)
  # Pin the RNG so results never depend on the session's (or an .Rprofile's) RNG settings
  old_rng <- RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  on.exit(suppressWarnings(do.call(RNGkind, as.list(old_rng))), add = TRUE)
  # Parameters for this scenario: the design row, with any overrides applied.
  p <- as.list(row); p[names(overrides)] <- overrides
  # Sparse copies of the networks make the daily matrix product in sim_lai() fast.
  nets <- lapply(networks, function(m) if (inherits(m, "sparseMatrix")) m else Matrix::Matrix(unclass(m), sparse = TRUE))
  N <- nrow(nets[[1]])
  res <- lapply(seq_len(nsim), function(j) {
    # Run j always uses seed j and network k, so every scenario shares the same seeds and
    # networks (common random numbers; see the bootstrap in analysis/R/bootstrap.R).
    set.seed(j)
    k <- ((j - 1L) %% length(nets)) + 1L
    lw <- if (placement == "random") sample_lw(N) else 1:20
    s <- sim_lai(nets[[k]], p, lw = lw, fixes = fixes, t_max = t_max)
    s$scenario_id <- row$scenario_id; s$run <- j; s$network_id <- k; s$placement <- placement
    s
  })
  out <- do.call(rbind, res); rownames(out) <- NULL
  out
}

# File-handling helpers.
scenario_file <- function(dir, id) file.path(dir, sprintf("scn_%04d.rds", as.integer(id)))  # e.g. scn_0007.rds
tmp_name <- function(fn) paste0(fn, ".", Sys.getpid(), ".tmp")      # process-specific temp file
# Rename a finished temp file to its final name, and stop if that fails.
safe_rename <- function(from, to) {
  ok <- suppressWarnings(file.rename(from, to))
  if (!isTRUE(ok)) stop("could not rename ", from, " to ", to)
  invisible(TRUE)
}

# md5 of the model code (all R/*.R files): identifies the code version that produced results.
# It hashes each file's code tokens in order, so comments, blank lines and spacing leave it
# unchanged but any change to the code itself changes it.
code_fingerprint <- function(code_dir) {
  files <- sort(list.files(code_dir, "\\.R$", full.names = TRUE))
  # code_tokens(f): the file's code as a list of tokens (names, numbers, strings, operators),
  # read by R's own parser; comment tokens are dropped.
  code_tokens <- function(f) {
    pd <- utils::getParseData(parse(f, keep.source = TRUE, encoding = "UTF-8"), includeText = TRUE)
    pd <- pd[pd$terminal & pd$token != "COMMENT", ]
    paste(pd$text[order(pd$line1, pd$col1)], collapse = " ")
  }
  # One line per file ("name tokens"), written to a temp file and hashed as a whole.
  tf <- tempfile(); on.exit(unlink(tf))
  writeLines(paste(basename(files), vapply(files, code_tokens, "")), tf, useBytes = TRUE)
  unname(tools::md5sum(tf))
}
# md5 of the code fingerprint plus the run settings: two blocks with the same value were made
# by the same code with the same settings.
settings_fingerprint <- function(code_md5, args) {
  tf <- tempfile(); on.exit(unlink(tf))
  writeLines(c(code_md5, deparse(args[c("nsim", "placement", "t_max", "fixes", "overrides")])), tf)
  unname(tools::md5sum(tf))
}

# Run one scenario and write its file atomically (process-specific .tmp, then checked rename).
# The file's "run_info" attribute records how it was made (code fingerprint, settings, RNG,
# R and Matrix versions, finish time); analysis/R/load.R checks these when loading.
run_scenario_to_file <- function(row, dir, networks, args) {
  res <- run_scenario(row, networks, nsim = args$nsim, placement = args$placement,
                      t_max = args$t_max, fixes = args$fixes, overrides = args$overrides)
  attr(res, "run_info") <- c(args[c("code_md5", "nsim", "placement", "t_max", "fixes", "overrides")],
                             list(rng = c("Mersenne-Twister", "Inversion", "Rejection"),
                                  R = R.version.string, Matrix = as.character(utils::packageVersion("Matrix")),
                                  finished = Sys.time()))
  # Write to a temp name first, then rename: an interrupted job never leaves a partial .rds.
  fn <- scenario_file(dir, row$scenario_id); tmp <- tmp_name(fn)
  saveRDS(res, tmp)
  safe_rename(tmp, fn)
  cat(sprintf("[%s] scenario %d done\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), as.integer(row$scenario_id)),
      file = file.path(dir, "_progress.log"), append = TRUE)
  fn
}

# Run every scenario of a design into output/<block>/, skipping scenarios already done.
#   design    data frame of scenarios (from make_design(), subsample_design() or make_profiles())
#   block     name of the block, e.g. "main" or "sig060"; results go to out_dir/block
#   nsim      runs per scenario (1,000 for the main block, 200 for sensitivity blocks)
#   placement "random" or "hub" (where the lab workers sit in the network)
#   overrides parameter values to change for every scenario of the block
#   cores     number of parallel R processes
# Returns the paths of the files written in this call.
run_block <- function(design, block, out_dir = "output", nsim, placement = "random", t_max = 100L,
                      overrides = list(), cores = 1L, networks = build_networks(),
                      code_dir = getOption("lai.code_dir", "R"), fixes = fixes_all()) {
  dir <- file.path(out_dir, block)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  unlink(list.files(dir, "\\.tmp$", full.names = TRUE))     # remove temp files left by an interrupted job
  code_md5 <- code_fingerprint(code_dir)
  args <- list(nsim = nsim, placement = placement, t_max = t_max, fixes = fixes, overrides = overrides,
               code_md5 = code_md5)
  # Refuse to mix results made by different code or settings in one block
  fp <- settings_fingerprint(code_md5, args); fp_file <- file.path(dir, "_fingerprint.txt")
  done_files <- list.files(dir, "^scn_\\d+\\.rds$")
  if (file.exists(fp_file) && length(done_files) && !identical(readLines(fp_file, warn = FALSE)[1], fp))
    stop("block '", block, "' in ", dir, " already has results from a different code version or settings. ",
         "Use a new block name or output folder (or move the old results away) before running.")
  writeLines(fp, fp_file)
  # Scenarios still to run: those without a result file.
  todo <- which(!file.exists(scenario_file(dir, design$scenario_id)))
  # Record this session (settings, git commit, R session info) in its own _meta_<time>_<pid>.rds
  # file; earlier sessions' meta files are never overwritten.
  git <- tryCatch(suppressWarnings(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE, stderr = FALSE)),
                  error = function(e) character())
  meta_file <- file.path(dir, sprintf("_meta_%s_%d.rds", format(Sys.time(), "%Y%m%d-%H%M%S"), Sys.getpid()))
  meta <- list(block = block, nsim = nsim, placement = placement, t_max = t_max, overrides = overrides,
               fixes = fixes, code_md5 = code_md5, settings_md5 = fp, rng = c("Mersenne-Twister", "Inversion", "Rejection"),
               n_scenarios = nrow(design), n_todo_at_start = length(todo), cores = cores,
               start = Sys.time(), end = NA, git = if (length(git) && nzchar(git[1])) git[1] else NA,
               session = sessionInfo())
  saveRDS(meta, meta_file)
  cat(sprintf("[%s] block '%s': %d of %d scenarios to run, %d core(s). Progress: %s\n",
              format(Sys.time(), "%H:%M:%S"), block, length(todo), nrow(design), cores,
              file.path(dir, "_progress.log")))
  written <- character()
  if (length(todo)) {
    nets <- lapply(networks, function(m) if (inherits(m, "sparseMatrix")) m else Matrix::Matrix(unclass(m), sparse = TRUE))
    rows <- lapply(todo, function(i) design[i, , drop = FALSE])
    t0 <- Sys.time()
    if (cores > 1L) {
      # Parallel: start `cores` R processes, load the model code and networks into each, then
      # hand out scenarios one at a time.
      cl <- parallel::makePSOCKcluster(cores)
      on.exit(parallel::stopCluster(cl), add = TRUE)
      parallel::clusterCall(cl, function(cd, nets, args) {
        for (f in list.files(cd, "\\.R$", full.names = TRUE)) source(f)
        assign(".lai_nets", nets, envir = globalenv()); assign(".lai_args", args, envir = globalenv())
        NULL
      }, normalizePath(code_dir), nets, args)
      worker <- function(row, dir) run_scenario_to_file(row, dir, .lai_nets, .lai_args)
      environment(worker) <- globalenv()
      # one load-balanced pass: each worker takes the next scenario as soon as it is free
      written <- unlist(parallel::parLapplyLB(cl, rows, worker, dir = dir, chunk.size = 1L))
    } else {
      # One process: run the scenarios in turn.
      for (r in rows) written <- c(written, run_scenario_to_file(r, dir, nets, args))
    }
    cat(sprintf("[%s] block '%s': %d scenarios finished in %.1f min\n", format(Sys.time(), "%H:%M:%S"), block,
                length(written), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  meta$end <- Sys.time(); saveRDS(meta, meta_file)
  invisible(written)
}

# Read back every scenario file of a block and stack them into one data frame (one row per run).
# (The analysis uses load_block() in analysis/R/load.R, which also checks the files.)
collect_block <- function(out_dir, block) {
  f <- sort(list.files(file.path(out_dir, block), "^scn_\\d+\\.rds$", full.names = TRUE))
  out <- do.call(rbind, lapply(f, readRDS)); rownames(out) <- NULL
  out
}
