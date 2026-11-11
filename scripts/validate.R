# Run with source("scripts/validate.R") or Rscript scripts/validate.R.
# Only the named runner is retained in the caller; analysis variables stay local.
run_validation <- local({
  entry_name <- "validate.R"
  source_files <- as.character(unlist(lapply(sys.frames(), function(frame) {
    path <- frame$ofile
    # source(chdir = TRUE) retains its original working directory in this frame.
    if (length(path) && !grepl("^(/|[A-Za-z]:|~)", path) && length(frame$owd))
      path <- file.path(frame$owd, path)
    path
  }), use.names = FALSE))
  matching <- source_files[basename(source_files) == entry_name]
  direct <- !length(source_files)
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  args <- gsub("~+~", " ", args, fixed = TRUE) # Rscript encodes spaces in --file.
  entry <- if (length(matching)) tail(matching, 1L) else if (direct && length(args) == 1L &&
    basename(sub("^--file=", "", args)) == entry_name) sub("^--file=", "", args) else NULL
  # Bootstrap the shared path checks without relying on the caller's working directory.
  candidate <- if (length(entry)) dirname(dirname(normalizePath(entry, mustWork = TRUE))) else getwd()
  support <- file.path(candidate, "R/workflow.R")
  if (!file.exists(support)) stop("Cannot locate the project. Open its RStudio project or source the entry script by absolute path.")
  sys.source(support, envir = environment())
  project_root <- workflow_root(candidate)
  cli_original <- if (direct) commandArgs(TRUE) else character()
  function(root = project_root, original = NULL) {
    if (length(original)) original <- normalizePath(original[1], mustWork = TRUE)
    root <- workflow_root(root)
    previous_wd <- setwd(root)
    on.exit(setwd(previous_wd), add = TRUE)
    source("R/normal_ambiguity_functions.R", local = TRUE)
    source("R/sequential_amb_functions.R", local = TRUE)
    checks <- list()
    check <- function(name, condition) {
      checks[[name]] <<- isTRUE(condition)
      if (!isTRUE(condition)) stop("Failed: ", name)
    }
    equal <- function(a,b) isTRUE(all.equal(a,b,tolerance=1e-12))
    if (!file.exists("results/normal_report.rds") || !file.exists("results/log_return_report.rds"))
      stop("Missing analysis outputs. Run source(\"scripts/reproduce_all.R\") before validation.")
    normal <- readRDS("results/normal_ambiguity.rds")
    check("normal invariants", all(validate_normal_ambiguity(normal$data)$passed))
    run <- "2000-01-04_to_2018-02-07_step_1_N4553_no_intercept_rolling_sim"
    analysis_files <- file.path("results/ar1_windows",run,paste0("n",c(51,101,151)),
                               "sequential_amb_sp500_ar1.rds")
    analyses <- lapply(analysis_files, readRDS)
    for (i in seq_along(analyses)) {
      x <- analyses[[i]]; n <- x$config$n
      check(paste(n,"analysis invariants"),all(validate_sequential_amb(x)$passed))
      check(paste(n,"paper sample counts"),nrow(x$raw_returns)==4554L &&
              nrow(x$returns)==4553L && nrow(x$windows)==4553L-n+1L)
      check(paste(n,"no intercept"),identical(x$preprocessing$include_intercept,FALSE))
      check(paste(n,"common observed frequency grid"),identical(x$config$t,analyses[[1]]$config$t))
    }
    mcfile <- file.path("results/paper_mc",run,"seed20260916/B100_level95_assessment.rds")
    mc <- readRDS(mcfile)
    check("MC invariants",all(as.matrix(mc$validation[-1])))
    check("MC dimensions",nrow(mc$spectra)==3L*100L*2L*2L*61L)
    check("quantile ordering",all(mc$summary$lower<=mc$summary$median & mc$summary$median<=mc$summary$upper))
    check("MC origin",all(mc$spectra$ambiguity_value[mc$spectra$frequency==0]==0))
    check("MC bounds",all(mc$spectra$ambiguity_value>=0 & mc$spectra$ambiguity_value<=2))
    innov <- readRDS("data/standard_normal_B100_N4553_seed20260916.rds")
    for (x in analyses) {
      n <- x$config$n; key <- as.character(n); h <- (n-1)/2
      v <- mc$rolling_variance_paths[[key]]
      check(paste(n,"profile interior"),identical(v[(h+1):(4553-h)],x$windows$variance))
      check(paste(n,"profile endpoints"),all(head(v,h)==v[h+1]) && all(tail(v,h)==v[4553-h]))
      check(paste(n,"saved innovation scaling"),identical(mc$simulated_paths[[key]],
        sweep(innov$Z,2L,sqrt(v),`*`)))
    }
    stems <- c("normal_expectation_strips",paste0("amb_spec_sp500_ar1_w",c(50,100,150)),
     paste0("amb_spec_sp500_ar1_mc_w",c(50,100,150),"_B100_level95"),
     "amb_spec_sp500_ar1_rolling_diagnostic_n101_b1")
    check("all eight PDF/PNG exports",all(file.exists(file.path("figures",c(paste0(stems,".pdf"),paste0(stems,".png"))))))
    if (length(original)) {
      original <- normalizePath(original[1],mustWork=TRUE)
      env <- new.env(); load(file.path(original,"data/normal_ambiguity_data.RData"),envir=env)
      check("original normal expectations",equal(normal$data,env$normal_ambiguity_data))
      check("original normal refinement",equal(normal$refinement,env$normal_ambiguity_refinement))
      for (i in seq_along(analyses)) {
        old <- readRDS(file.path(original,sub("^results/","data/",analysis_files[i])))
        x <- analyses[[i]]
        for (field in c("returns","preprocessing","windows","global_variance","variance_interval","summary","empirical","g_normal"))
          check(paste(x$config$n,"original",field),equal(x[[field]],old[[field]]))
      }
      old <- readRDS(file.path(original,sub("^results/","data/",mcfile)))
      for (field in c("spectra","summary","observed","rolling_variance_paths","rolling_sd_paths","simulated_paths","dates"))
        check(paste("original MC",field),equal(mc[[field]],old[[field]]))
    }
    result <- data.frame(check=names(checks),passed=unlist(checks),row.names=NULL)
    write.csv(result,"results/validation.csv",row.names=FALSE)
    print(result,row.names=FALSE)
  }
})
run_validation(original = environment(run_validation)$cli_original)
