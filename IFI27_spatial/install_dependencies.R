args <- commandArgs(trailingOnly = FALSE)
script_arg <- sub("^--file=", "", args[grepl("^--file=", args)][1])
project <- normalizePath(file.path(dirname(script_arg), ".."), winslash = "/", mustWork = TRUE)
local_library <- file.path(project, "r_packages")
dir.create(local_library, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(local_library, .libPaths()))
required <- c("hdf5r", "png", "msigdbr")
direct_imports <- c("R6", "bit", "bit64", "assertthat", "babelgene", "curl",
                    "dplyr", "lifecycle", "rlang", "tibble", "tidyselect",
                    "glue", "generics", "magrittr", "pillar", "vctrs", "utf8",
                    "cli", "withr", "pkgconfig", "cpp11")
to_install <- unique(c(required, direct_imports))
already_installed <- rownames(utils::installed.packages(lib.loc = local_library))
missing <- setdiff(to_install, already_installed)
if (length(missing)) {
  install.packages(missing, lib = local_library, repos = "https://cloud.r-project.org",
                   dependencies = c("Depends", "Imports", "LinkingTo"))
}
still_missing <- to_install[!vapply(to_install, requireNamespace, logical(1), quietly = TRUE)]
if (length(still_missing)) {
  stop("Could not install required packages: ", paste(still_missing, collapse = ", "))
}
cat("Required packages are available in the project-local R library.\n")
