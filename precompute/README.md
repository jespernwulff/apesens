# Precomputed pages

The website's home page and the articles in `vignettes/articles/` are written
as `*.Rmd.orig` files and knitted once, here, into plain files that pkgdown
only has to render:

| Source | Generated |
|---|---|
| `pkgdown/index.Rmd.orig` | `pkgdown/index.md` |
| `vignettes/articles/<name>.Rmd.orig` | `vignettes/articles/<name>.Rmd` |

Edit the `.orig` file, never the generated one.

## Why

- Some pages run bootstraps that take minutes. Knitting once keeps the site
  build fast and the numbers fixed.
- Every number in the running text is computed in the page. Guards
  (`must()` in `helpers.R`) stop the knit when a number no longer supports
  the sentence around it, so the text cannot drift from the output.
- Figures are embedded in the generated files, so the pages do not depend on
  where the site is built.

## How

From the package root, with the released version of the package installed:

```
Rscript precompute/precompile.R              # all pages
Rscript precompute/precompile.R get-started  # one page
Rscript pkgdown/build_site.R                 # render the site into docs/
```

`precompute/cache/` holds knitr's cache and is not under version control.
None of these files is part of the built package (`.Rbuildignore`).
