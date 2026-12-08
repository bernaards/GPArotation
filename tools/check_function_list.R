## Check that every function defined in R/ is listed in man/00.GPArotation.Rd.
## Run before a release, from any folder:
##   Rscript path/to/GPArotation/tools/check_function_list.R
## Not part of the built package (tools/ is in .Rbuildignore).

## The package folder is the parent of the folder of this script.
arg  <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- if (length(arg)) dirname(dirname(normalizePath(sub("^--file=", "", arg)))) else "."
setwd(root)

rd <- paste(readLines("man/00.GPArotation.Rd", warn = FALSE), collapse = "\n")
missing <- character(0)
for (f in list.files("R", pattern = "[.][Rr]$", full.names = TRUE)) {
  x  <- readLines(f, warn = FALSE)
  fn <- sub("^([.A-Za-z][A-Za-z0-9._]*) *(<-|=) *function.*$", "\\1",
            grep("^[.A-Za-z][A-Za-z0-9._]* *(<-|=) *function", x, value = TRUE))
  for (n in fn)
    if (!grepl(paste0("\\code{", n, "}"), rd, fixed = TRUE) &&
        !grepl(paste0("\\link{", n, "}"), rd, fixed = TRUE))
      missing <- c(missing, paste0(basename(f), ": ", n))
}
if (length(missing)) {
  cat("Not listed in man/00.GPArotation.Rd:\n")
  cat(paste0("  ", missing), sep = "\n")
} else {
  cat("All functions in R/ are listed in man/00.GPArotation.Rd.\n")
}
