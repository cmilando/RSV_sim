# lintr configuration for this repository (R-syntax form of .lintr)
# Run from the repo root with  lintr::lint_dir()  or  lintr::lint("file.R")
#
# Kept: lintr's default checks (lines <= 80 characters, T/F, 1:length(x),
# spacing, trailing whitespace and blank lines, ...)
# Off:  house-style rules that do not catch bugs here
#   object_name       matrix notation is used on purpose (C, N_g, D_list)
#   object_usage      scripts are sourced together, so functions from other
#                     files and data.table / ggplot column names look
#                     undefined when a file is checked on its own
#   quotes            single and double quotes are both used
#   semicolon         short statements are sometimes on one line
#   brace             short { } blocks are sometimes on one line
#   indentation       continuation lines are indented 2 spaces, not aligned
#                     under the opening bracket
#   commented_code    alternatives are kept as commented-out lines
#   assignment        `=` assignment in older scripts; `<<-` in test helpers
#   return            explicit return() in older helper functions
linters <- linters_with_defaults(
  line_length_linter(80),
  object_name_linter = NULL,
  object_usage_linter = NULL,
  quotes_linter = NULL,
  semicolon_linter = NULL,
  brace_linter = NULL,
  indentation_linter = NULL,
  commented_code_linter = NULL,
  assignment_linter = NULL,
  return_linter = NULL
)
exclusions <- list("old_code")
encoding <- "UTF-8"
