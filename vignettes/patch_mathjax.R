## patch_mathjax.R
##
## Post-processor for vignette HTML. The base `markdown` package inserts a
## MathJax script tag pointing at cdn.bootcss.com, which no longer resolves.
## It also defaults to MathJax 2.x config that doesn't recognize $...$
## inline math. This script replaces the script block with a working
## MathJax 3 setup that handles $...$ and $$...$$.

args <- commandArgs(trailingOnly = TRUE)
target <- if (length(args) >= 1L) args[1L] else "apesens-intro.html"

html <- readLines(target, warn = FALSE)

mj_replacement <- c(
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
if (length(start_idx) == 0L || length(end_idx) == 0L) {
  stop("Could not locate MathJax block to replace.")
}
## The bootcss line is the <script src=...> tag; the next line is the closing </script>.
end_idx <- end_idx[1L] + 1L

html_new <- c(
  html[seq_len(start_idx[1L] - 1L)],
  mj_replacement,
  html[(end_idx + 1L):length(html)]
)

writeLines(html_new, target)
cat(sprintf("Patched: %s\n", target))
cat(sprintf("New size: %d bytes\n", file.size(target)))
