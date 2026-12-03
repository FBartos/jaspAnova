# Run from the jaspAnova checkout. Restore the analysis and example dependencies.
# jaspTools writes HTML containing Unicode model labels and mathematical symbols.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]])
  Sys.setlocale("LC_CTYPE", ".UTF-8")
if (!identical(Sys.getenv("JASP_MI_USE_INSTALLED"), "true")) {
  if (!identical(Sys.getenv("RENV_PROJECT"), normalizePath(".", winslash = "/")))
    source("renv/activate.R")
  (function() {
    # Use the lockfile's GitHub SHAs even when a module lists an unpinned Remote.
    previous <- options(renv.config.install.remotes = FALSE)
    on.exit(options(previous))
    lock <- renv::lockfile_read("renv.lock")
    overlay <- renv::lockfile_read("inst/examples/mi-dependencies.json")
    lock$Packages[names(overlay$Packages)] <- overlay$Packages
    imports <- read.dcf("DESCRIPTION", fields = "Imports")[1]
    packages <- sub("[[:space:]]*\\(.*$", "", trimws(strsplit(imports, ",")[[1L]]))
    # Restore the overlay pins explicitly, including their transitive dependencies.
    packages <- unique(c(packages, names(overlay$Packages), "testthat"))
    renv::restore(lockfile = lock, packages = packages, prompt = FALSE)
  })()
} else if (package_version(read.dcf(file.path(find.package("restriktor"), "DESCRIPTION"), fields = "Version")[1L]) == "0.3-500") {
  warning("restriktor 0.3-500 fails in the native order-restriction comparison. Use the branch lockfile (0.6-50) to exercise all tables.",
          call. = FALSE)
}

# Initialize jaspTools resources once. renv already installed its R dependencies.
if (!jaspTools:::.isSetupComplete())
  jaspTools::setupJaspTools(pathJaspDesktop = NULL, installJaspModules = FALSE,
                            installJaspCorePkgs = FALSE, jaspVersion = "development")

# Run examples against the ANOVA sources from this checkout.
local({
  moduleLibrary <- file.path(tempdir(), "jasp-mi-module")
  dir.create(moduleLibrary, showWarnings = FALSE)
  .libPaths(c(moduleLibrary, .libPaths()))
  utils::install.packages(normalizePath("."), lib = moduleLibrary, repos = NULL, type = "source", quiet = TRUE)
  if (!dir.exists(file.path(moduleLibrary, "jaspAnova"))) stop("Could not install the local jaspAnova checkout.")
})
library(jaspTools)
jaspTools::setPkgOption("module.dirs", normalizePath("."))
jaspTools::setPkgOption("reinstall.modules", FALSE)
library(mice)
