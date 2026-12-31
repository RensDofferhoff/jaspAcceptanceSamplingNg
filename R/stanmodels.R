# Precompiled Stan model loader for `jaspAcceptanceSamplingNg` (`BayesianSSMforAS`).
# Loads the compiled Rcpp modules (`stan_fit4simple_mod` / `stan_fit4complex_mod`)
# registered in `PACKAGE = "jaspAcceptanceSamplingNg"` without runtime compilation.

.as_stan_cpp_module_factory <- function(module_name, class_name) {
  force(module_name)
  force(class_name)
  function(x) {
    mod <- Rcpp::Module(module_name, PACKAGE = "jaspAcceptanceSamplingNg", mustStart = TRUE)
    eval(substitute(M$X, list(M = mod, X = as.name(class_name))))
  }
}

.as_get_stan_model <- local({
  cache <- new.env(parent = emptyenv())

  get_stan_file <- function(model_name) {
    path <- system.file("stan", paste0(model_name, ".stan"), package = "jaspAcceptanceSamplingNg")
    if (!nzchar(path)) {
      pkg_dir <- tryCatch(getNamespaceInfo("jaspAcceptanceSamplingNg", "path"), error = function(e) "")
      if (nzchar(pkg_dir)) {
        cand <- file.path(pkg_dir, "inst", "stan", paste0(model_name, ".stan"))
        if (file.exists(cand)) path <- cand
      }
    }
    if (!nzchar(path) || !file.exists(path)) {
      stop("Stan model file not found for model: ", model_name, call. = FALSE)
    }
    path
  }

  load_precompiled <- function(model_name, stan_file) {
    expected_suffix <- paste0("_", model_name, "_mod")
    module_candidates <- paste0("stan_fit4", model_name, "_mod")

    dlls <- getLoadedDLLs()
    dll_hits <- dlls[names(dlls) == "jaspAcceptanceSamplingNg"]
    reg <- tryCatch(
      if (length(dll_hits) > 0L) {
        getDLLRegisteredRoutines(dll_hits[[length(dll_hits)]])
      } else {
        getDLLRegisteredRoutines("jaspAcceptanceSamplingNg")
      },
      error = function(e) NULL
    )
    if (!is.null(reg) && !is.null(reg[[".Call"]])) {
      call_names <- names(reg[[".Call"]])
      boot_names <- grep("^_rcpp_module_boot_.*_mod$", call_names, value = TRUE)
      if (length(boot_names) > 0L) {
        discovered <- sub("^_rcpp_module_boot_", "", boot_names)
        discovered <- discovered[endsWith(discovered, expected_suffix)]
        if (length(discovered) > 0L) {
          module_candidates <- unique(c(discovered, module_candidates))
        }
      }
    }

    module_obj <- NULL
    module_class <- NULL
    chosen_module <- NULL
    chosen_class <- NULL

    for (module_name in module_candidates) {
      class_name <- NULL
      module_obj <- tryCatch(
        Rcpp::Module(module_name, PACKAGE = "jaspAcceptanceSamplingNg", mustStart = TRUE),
        error = function(e) NULL
      )
      if (is.null(module_obj)) next

      module_print <- utils::capture.output(print(module_obj))
      class_line <- grep("^\\s*\\d+\\s+classes\\s*:\\s*$", module_print)
      if (length(class_line) > 0L) {
        after <- trimws(module_print[(class_line[1L] + 1L):length(module_print)])
        after <- after[nzchar(after)]
        if (length(after) > 0L) class_name <- after[1L]
      }
      if (is.null(class_name) || !nzchar(class_name)) {
        class_name <- paste0("rstantools_model_", model_name)
      }

      module_class <- tryCatch(
        eval(substitute(M$X, list(M = module_obj, X = as.name(class_name)))),
        error = function(e) NULL
      )
      if (!is.null(module_class)) {
        chosen_module <- module_name
        chosen_class <- class_name
        break
      }
    }

    if (is.null(module_class)) {
      stop("Precompiled Stan module class not available for model: ", model_name, call. = FALSE)
    }

    stanfit <- rstan::stanc_builder(
      stan_file,
      allow_undefined = TRUE,
      obfuscate_model_name = FALSE
    )
    stanfit$model_cpp <- list(
      model_cppname = stanfit$model_name,
      model_cppcode = stanfit$cppcode
    )

    methods::new(
      Class = "stanmodel",
      model_name = stanfit$model_name,
      model_code = stanfit$model_code,
      model_cpp = stanfit$model_cpp,
      mk_cppmodule = .as_stan_cpp_module_factory(chosen_module, chosen_class)
    )
  }

  function(model_name) {
    if (!model_name %in% c("complex", "simple")) {
      stop("Unknown Stan model: ", model_name, call. = FALSE)
    }
    if (exists(model_name, envir = cache, inherits = FALSE)) {
      return(get(model_name, envir = cache, inherits = FALSE))
    }
    stan_file <- get_stan_file(model_name)
    model <- load_precompiled(model_name, stan_file)
    assign(model_name, model, envir = cache)
    model
  }
})
