# =============================================================================
# zzz.R
# Package load hook
# =============================================================================

.onLoad <- function(libname, pkgname) {
  defaults <- dreg_default_options()
  for (nm in names(defaults)) {
    opt_name <- paste0("dreg.", nm)
    if (is.null(getOption(opt_name))) {
      options(stats::setNames(list(defaults[[nm]]), opt_name))
    }
  }
}
