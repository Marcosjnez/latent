# From the project root, run source("vignettes/build_manual.R").
# From a terminal, run Rscript vignettes/build_manual.R.
# Requires Pandoc (included with RStudio or Quarto) and pdflatex.

build_manual <- function(directory = if (dir.exists("vignettes")) "vignettes" else ".") {
  old <- setwd(directory)
  on.exit(setwd(old))

  # Prefer Pandoc on PATH, then the copy supplied by RStudio or Quarto.
  binary <- if (.Platform$OS.type == "windows") "pandoc.exe" else "pandoc"
  candidates <- c(Sys.which("pandoc"), file.path(Sys.getenv("RSTUDIO_PANDOC"), binary),
                  file.path(Sys.getenv("ProgramFiles"), "RStudio/resources/app/bin/quarto/bin/tools", binary))
  pandoc <- candidates[file.exists(candidates)][1L]
  args <- character()
  if (is.na(pandoc)) {
    pandoc <- Sys.which("quarto")
    if (!nzchar(pandoc)) stop("Install Pandoc or Quarto, or run this script in RStudio.")
    args <- "pandoc"
  }

  # Compile beside the existing PDF and replace it only after a successful build.
  pages <- list.files(pattern = "\\.qmd$", recursive = TRUE)
  pdf <- tempfile("latent-manual-", tmpdir = ".", fileext = ".pdf")
  on.exit(unlink(pdf), add = TRUE, after = FALSE)
  args <- c(args, "--defaults=_manual/pdf.yml", "--output", pdf, pages)
  status <- system2(pandoc, shQuote(args))
  if (status != 0L) stop("The manual could not be compiled. See the Pandoc message above.")
  if (!file.rename(pdf, "latent-vignettes.pdf")) stop("Could not replace latent-vignettes.pdf.")
  message("Built ", normalizePath("latent-vignettes.pdf", winslash = "/"))
}

# source() records the script path in its call frame. Rscript supplies --file.
local({
  scripts <- unlist(lapply(sys.frames(), function(frame) frame$ofile))
  if (!length(scripts)) scripts <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  directory <- dirname(tail(scripts, 1L))
  if (length(directory) && file.exists(file.path(directory, "_manual/pdf.yml"))) {
    build_manual(directory)
  } else {
    build_manual()
  }
})
