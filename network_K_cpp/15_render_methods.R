# /////////////////////////////////////////////////////////////////////////////
# Render METHODS.md to METHODS.pdf
#
# Run from the repo root:  Rscript network_K_cpp/15_render_methods.R
# Regenerate the figures first if the model changed:
#   Rscript network_K_cpp/14_methods_figures.R
# Needs a LaTeX installation with xelatex.
#
# What happens:
#   1. rmarkdown hands METHODS.md to pandoc, which turns the markdown
#      (including $...$ maths and the figure links in figures/methods/)
#      into LaTeX.
#   2. xelatex typesets it into METHODS.pdf, next to METHODS.md.
#
# Options used:
#   latex_engine = "xelatex"  handles Unicode text (e.g. non-ASCII
#                             characters) without extra set-up
#   number_sections = FALSE   METHODS.md numbers its own sections
#   fig_caption = TRUE        the text in ![...] becomes "Figure n: ..."
#   methods_pdf_header.tex    added to the LaTeX preamble: loads the float
#                             package and sets every figure to [H], so each
#                             figure stays exactly where it is placed in the
#                             text (without it LaTeX moves figures to later
#                             pages). Its path is made absolute because
#                             pandoc runs in network_K_cpp/, not the repo root
#   geometry, fontsize        1-inch margins, 11-point text
#   colorlinks                coloured links instead of boxed ones
# /////////////////////////////////////////////////////////////////////////////

# file locations come from 00_config.R (cfg$methods_md, cfg$methods_header)
source("network_K_cpp/00_config.R")

rmarkdown::render(
  cfg$methods_md,
  output_format = rmarkdown::pdf_document(
    latex_engine    = "xelatex",
    number_sections = FALSE,
    fig_caption     = TRUE,
    includes        = rmarkdown::includes(
      in_header = normalizePath(cfg$methods_header)),
    pandoc_args     = c("-V", "geometry:margin=1in", "-V", "fontsize=11pt",
                        "-V", "colorlinks=true")
  ),
  quiet = TRUE
)
