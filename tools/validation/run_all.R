# Runs every validation script and writes tools/validation/RESULTS.md: each script's checks passed and failed, the
# randomized sweep's table and the simulation summary, with the date, versions and machine. The validation article
# shows that file. Run from the package root:
#   OPENBLAS_NUM_THREADS=1 Rscript tools/validation/run_all.R [sweep draws] [simulation replicates]
# (defaults 1000 and 300; OMNIREG_LIB=<library> puts a development build first on the library path; each script's
# output is kept in VALIDATION_LOGS, default a temporary folder).
args <- commandArgs(TRUE)
ndraw <- if (length(args) >= 1) as.integer(args[1]) else 1000L
nsim <- if (length(args) >= 2) as.integer(args[2]) else 300L
lib <- Sys.getenv("OMNIREG_LIB")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
logs <- Sys.getenv("VALIDATION_LOGS", file.path(tempdir(), "validation-logs")); dir.create(logs, showWarnings = FALSE, recursive = TRUE)
reuse <- strsplit(Sys.getenv("VALIDATION_REUSE"), ",")[[1]]     # scripts whose existing logs are read instead of rerun
run <- function(script, extra = character(0)) {
  out <- file.path(logs, paste0(script, ".txt"))
  if (script %in% reuse && file.exists(out)) {
    x <- readLines(out, warn = FALSE); res <- utils::tail(grep("^failed: [0-9]+ of [0-9]+", x, value = TRUE), 1)
    return(list(lines = x, result = if (length(res)) sub("^failed: ", "", res) else "ran", minutes = NA_real_, rc = 0L))
  }
  t0 <- proc.time()[["elapsed"]]
  env <- if (nzchar(lib)) paste0("R_LIBS=", lib, if (nzchar(Sys.getenv("R_LIBS"))) paste0(":", Sys.getenv("R_LIBS")))
  rc <- system2(file.path(R.home("bin"), "Rscript"), c(file.path("tools", "validation", paste0(script, ".R")), extra),
                stdout = out, stderr = out, env = env)
  x <- readLines(out, warn = FALSE)
  res <- utils::tail(grep("^failed: [0-9]+ of [0-9]+", x, value = TRUE), 1)
  list(lines = x, result = if (length(res)) sub("^failed: ", "", res) else if (rc == 0) "ran" else paste("error, exit", rc),
       minutes = (proc.time()[["elapsed"]] - t0) / 60, rc = rc)
}
scripts <- c("ref_datasets", "invariance", "boundary", "glm_numerics", "covstruct_nlme", "design", "inference",
             "predict_simulate", "optimizer", "output_consistency", "survey_mixed")
res <- lapply(scripts, run)
names(res) <- scripts
sw <- run("random_sweep", as.character(ndraw))
sim <- run("sim_known_truth", as.character(nsim))
mins <- function(m) ifelse(is.na(m), "", sprintf("%.1f", m))
commit <- tryCatch(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE, stderr = FALSE), error = function(e) "", warning = function(w) "")
ver <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed")
tab <- c("| script | failed of checks | minutes |", "|---|---|---|",
         sprintf("| `%s.R` | %s | %s |", scripts, vapply(res, `[[`, "", "result"), mins(vapply(res, `[[`, 0, "minutes"))),
         sprintf("| `random_sweep.R` (%d random models) | %s | %s |", ndraw, sw$result, mins(sw$minutes)))
section <- function(lines, from, to = NULL) {
  a <- grep(from, lines)[1]; if (is.na(a)) return(character(0))
  b <- if (is.null(to)) length(lines) else { z <- grep(to, lines); z <- z[z > a]; if (length(z)) z[1] - 1 else length(lines) }
  lines[a:b]
}
out <- c("# Validation results", "",
         sprintf("Run %s on %s with R %s, omnireg %s%s, lme4 %s, glmmTMB %s, nlme %s. Each row is a script of `tools/validation`;",
                 format(Sys.Date()), utils::sessionInfo()$running, getRversion(), ver("omnireg"),
                 if (length(commit) && nzchar(commit[1])) paste0(" (commit ", commit[1], ")") else "", ver("lme4"), ver("glmmTMB"), ver("nlme")),
         "\"failed of checks\" counts the comparisons outside their tolerance. Known differences, and why they arise, are in",
         "the discrepancy log below. The weekly GitHub Actions run repeats these scripts; its job summary has the latest numbers.", "",
         tab, "", "### Randomized sweep", "", "```", section(sw$lines, "^Randomized sweep", "^failed:"), "```", "",
         sprintf("### Simulation with known truth (%d replicates)", nsim), "", "```", utils::tail(sim$lines, 60), "```")
writeLines(out, file.path("tools", "validation", "RESULTS.md"))
cat(out, sep = "\n")
