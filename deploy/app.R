# Entry point for hosting the GeneCpGFinder app online (Posit Connect Cloud,
# shinyapps.io or Shiny Server). Lite mode reads genome sequences from the
# UCSC Genome Browser API and the 450K annotation from the hosted probe
# table, so the server needs only shiny, bslib, DT, curl and jsonlite (plus
# Biostrings for in-silico PCR), not the multi-gigabyte genome packages.
options(GeneCpGFinder.lite = TRUE)
shiny::shinyAppDir(system.file("shiny", package = "GeneCpGFinder"))
