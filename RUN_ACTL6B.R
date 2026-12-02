# Open this file in RStudio and click Source. Default: setup only.
# After validation, change RUN_ALL to TRUE to execute the analytical scripts.
RUN_ALL <- FALSE
local({
 f <- tryCatch(sys.frame(1)$ofile,error=function(e) NULL)
 if (is.null(f) || !file.exists(f)) {
  if(requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable()) f <- rstudioapi::getSourceEditorContext()$path
 }
 if (is.null(f) || !file.exists(f)) stop("Open RUN_ACTL6B.R in RStudio and click Source.")
 project <- dirname(normalizePath(f,winslash="/",mustWork=TRUE))
 Sys.setenv(ACTL6B_PROJECT=project)
 source(file.path(project,"00_ACTL6B_SETUP.R"),local=.GlobalEnv)
 if (!RUN_ALL) {message("Setup complete. No analyses run."); return(invisible(NULL))}
 scripts <- sort(list.files(file.path(project,"scripts"),pattern="[.]R$",full.names=TRUE))
 for (s in scripts) {message("Running ",basename(s)); source(s,local=.GlobalEnv,encoding="UTF-8")}
 writeLines(capture.output(sessionInfo()),file.path(project,"sessionInfo.txt"))
})
