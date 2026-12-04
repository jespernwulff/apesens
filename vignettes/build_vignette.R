## build_vignette.R
##
## One-shot rebuild for the apesens vignette without needing pandoc.
## Steps:
##   1. knitr::knit() the .Rmd -> .md (no pandoc needed; runs all R chunks).
##   2. markdown::markdownToHTML() .md -> .html (no pandoc needed).
##   3. patch_mathjax.R: swap the broken bootcss MathJax CDN baked into
##      markdown's output for a working MathJax 3 setup that handles $...$.
##   4. Mirror the .md + .html into ../inst/doc/ so they ship with the
##      installed package.
##
## Note: a standard `R CMD build` ignores this script and builds both
## vignettes with knitr and rmarkdown. This script builds the introductory
## vignette only and needs the `markdown` package.
##
## Run from the apesens/vignettes/ directory:
##   Rscript build_vignette.R

library(apesens)

set.seed(2026)

cat("[1/4] knit .Rmd -> .md\n")
knitr::knit("apesens-intro.Rmd", output = "apesens-intro.md", quiet = TRUE)

cat("[2/4] render .md -> .html\n")
markdown::markdownToHTML(
  "apesens-intro.md",
  "apesens-intro.html",
  options = c("toc", "mathjax", "highlight_code"),
  title = "apesens — sensitivity analysis for the APE in probit models"
)

cat("[3/4] patch MathJax (replace broken CDN, enable $...$ inline math)\n")
source("patch_mathjax.R", local = new.env())  # patches the file at this path
## The same replacement, applied to the local file.
.patch_local <- function(target) {
  html <- readLines(target, warn = FALSE)
  mj <- c(
    "<!-- MathJax 3 (replaces broken bootcss CDN) -->",
    "<script>",
    "window.MathJax = {",
    "  tex: {",
    "    inlineMath:  [['$','$'], ['\\\\(','\\\\)']],",
    "    displayMath: [['$$','$$'], ['\\\\[','\\\\]']],",
    "    processEscapes: true",
    "  },",
    "  options: {",
    "    skipHtmlTags: ['script','noscript','style','textarea','pre','code']",
    "  }",
    "};",
    "</script>",
    "<script src='https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js' id='MathJax-script' async></script>"
  )
  start_idx <- grep("MathJax scripts", html, fixed = TRUE)
  end_idx   <- grep("cdn.bootcss.com", html, fixed = TRUE)
  if (length(start_idx) > 0L && length(end_idx) > 0L) {
    end_idx <- end_idx[1L] + 1L
    html <- c(html[seq_len(start_idx[1L] - 1L)],
              mj,
              html[(end_idx + 1L):length(html)])
    writeLines(html, target)
  }
}
.patch_local("apesens-intro.html")

cat("[4/4] mirror to inst/doc/\n")
file.copy("apesens-intro.html", "../inst/doc/apesens-intro.html", overwrite = TRUE)
file.copy("apesens-intro.md",   "../inst/doc/apesens-intro.md",   overwrite = TRUE)

cat("Done. Open: inst/doc/apesens-intro.html\n")
