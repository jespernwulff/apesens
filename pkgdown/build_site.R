# Build the website into docs/.
#
# Run from the package root, with the released package first on the library
# path (the pages are rendered against the installed package, not the source):
#
#   Rscript pkgdown/build_site.R
#
# The articles in vignettes/articles/ and the home page are generated first by
# precompute/precompile.R; see precompute/README.md. This script only renders
# what is already there.
#
# The site has no changelog page: the steps are called one by one and
# build_news() is left out. Every page is rebuilt (lazy = FALSE), so a change
# to the navigation reaches all of them.

stopifnot(file.exists("DESCRIPTION"), file.exists("_pkgdown.yml"))
library(pkgdown)

stopifnot(as.character(utils::packageVersion("apesens")) ==
          read.dcf("DESCRIPTION", "Version")[1, 1])

options(pkgdown.internet = FALSE)   # no look-up of the package on CRAN

pkg <- as_pkgdown(".")
init_site(pkg)
build_home(pkg, preview = FALSE)
build_reference(pkg, lazy = FALSE, devel = FALSE, preview = FALSE)
build_articles(pkg, lazy = FALSE, preview = FALSE)
pkgdown:::build_sitemap(pkg)
if (pkg$bs_version > 3) pkgdown:::build_search(pkg)

# GitHub Pages: serve the files as they are
file.create(file.path("docs", ".nojekyll"))
cat("\nSite written to", normalizePath("docs"), "\n")
