d <- file.path(Sys.getenv("DGGM_ROOT", "."), "realdata", "GBMdata")
for (f in c("expData_73.RData","SNPdata4.RData","SNPname.RData","final_id.RData")) {
  e <- new.env(); load(file.path(d,f), envir=e)
  cat("==", f, ":", ls(e), "\n")
  for (o in ls(e)) { x <- get(o,e); cat(o, class(x), "dim:", paste(dim(x),collapse="x"), "len:", length(x), "\n"); print(head(if(is.null(dim(x))) x else x[1:3,1:min(6,ncol(x))])) }
}
e <- new.env(); load(file.path(d,"SNPdata4.RData"), envir=e); print(table(unlist(e$SNPdata), useNA="ifany"))
cli <- read.csv(file.path(d,"clinical.data.csv")); cat("clinical:", dim(cli), "\n"); print(table(cli$DISEASE_TYPE)); print(table(cli$AGE_RANGE, useNA="ifany")); print(table(cli$GENDER))
e <- new.env(); load(file.path(d,"gbmdata_run.RData"), envir=e); cat("run objs:", ls(e), "\n")
cat("dat:", dim(e$dat), " z:", dim(e$z), "\n"); print(colnames(e$z)[c(1:5,115:120)])
