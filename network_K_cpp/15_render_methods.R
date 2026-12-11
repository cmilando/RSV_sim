# /////////////////////////////////////////////////////////////////////////////
# Render METHODS.md to METHODS.pdf
#
# Run from the repo root:  Rscript network_K_cpp/15_render_methods.R
# Regenerate the figures first if the model changed:
#   Rscript network_K_cpp/14_methods_figures.R
# Needs a LaTeX installation with xelatex.
# /////////////////////////////////////////////////////////////////////////////

rmarkdown::render(
  "network_K_cpp/METHODS.md",
  output_format = rmarkdown::pdf_document(
    latex_engine    = "xelatex",
    number_sections = FALSE,
    fig_caption     = TRUE,
    includes        = rmarkdown::includes(
      in_header = normalizePath("network_K_cpp/methods_pdf_header.tex")),
    pandoc_args     = c("-V", "geometry:margin=1in", "-V", "fontsize=11pt",
                        "-V", "colorlinks=true")
  ),
  quiet = TRUE
)
