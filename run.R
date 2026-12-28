#!/usr/bin/env Rscript
# Each analysis executes in a new R process. Paths are resolved before switching
# directories. A failed step never leaves a completion marker.
argv <- commandArgs(trailingOnly=TRUE)
base <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1]), winslash="/"))
norm <- function(p) normalizePath(p, winslash="/", mustWork=TRUE)
src <- file.path(base,"scripts")
paths <- sort(list.files(src, pattern="^[0-9][0-9]_.*[.]R$", full.names=TRUE))
names(paths) <- substr(basename(paths),1,2)
stopifnot(!anyDuplicated(names(paths)))
if (!length(argv) || argv[1]=="list") {
  cat("Rscript run.R syntax | check | all | 01 02 ...\n")
  for (f in paths) cat(basename(f),"  ",sub("^# ","",readLines(f,n=1,encoding="UTF-8")),"\n",sep="")
  quit(status=0)
}
if (identical(argv,"syntax")) {
  for (f in paths) invisible(parse(f,encoding="UTF-8"))
  cat("Parsed",length(paths),"analysis scripts.\n")
  quit(status=0)
}
child <- argv[1]=="--stage"
if (child) {
  if (length(argv)!=2 || !argv[2] %in% names(paths)) stop("Unknown step")
  study <- norm(Sys.getenv("RNASTR_INPUT",file.path(base,"data")))
  result <- norm(Sys.getenv("RNASTR_OUTPUT",file.path(base,"results")))
  key <- argv[2]
  stage <- file.path(result,key)
  dir.create(stage,showWarnings=FALSE)
  setwd(stage)
  if(file.exists(".complete")) unlink(".complete")
  input <- function(name) norm(file.path(study,name))
  prior <- function(id,name) norm(file.path(result,id,name))
  opt <- options(stringsAsFactors=FALSE, warn=1, width=120)
  if (requireNamespace("data.table",quietly=TRUE)) data.table::setDTthreads(2)
  source(paths[[key]],local=new.env(parent=globalenv()),encoding="UTF-8",chdir=FALSE)
  writeLines(capture.output(sessionInfo()),"session.txt")
  writeLines(as.character(Sys.time()),".complete")
  quit(status=0)
}
check <- argv[1]=="check"
steps <- if (check || identical(argv,"all")) names(paths) else argv
if (check && length(argv)>1L) steps <- argv[-1L]
if (any(!steps %in% names(paths))) stop("Select two-digit step IDs. See Rscript run.R list.")
manifest <- read.delim(file.path(base,"docs","inputs.tsv"), colClasses="character")
pkg <- read.delim(file.path(base,"docs","packages.tsv"), colClasses="character")
for (f in paths[steps]) invisible(parse(f,encoding="UTF-8"))
study <- Sys.getenv("RNASTR_INPUT",file.path(base,"data"))
result <- Sys.getenv("RNASTR_OUTPUT",file.path(base,"results"))
ext <- unique(manifest$path[manifest$step %in% steps])
miss <- ext[!file.exists(file.path(study,ext))]
if ("09" %in% steps && !file.exists(file.path(base,"reference","refseq_ensembl.tsv")))
  stop("Missing repository file reference/refseq_ensembl.tsv")
need <- unique(pkg$package[pkg$step %in% steps])
absent <- need[!vapply(need,function(n) length(find.package(n,quiet=TRUE))>0L,logical(1))]
if (length(miss)) cat("Missing external inputs:\n",paste(miss, collapse="\n"),"\n")
if (length(absent)) cat("Missing packages:",paste(absent,collapse=", "),"\n")
if (length(miss)+length(absent)>0) quit(status=2)
if (check) {
  cat("OK: parsed selected scripts and found their external files and packages.\n")
  quit(status=0)
}
if (!dir.exists(result)) dir.create(result, recursive=TRUE)
if (identical(norm(study),norm(result)) || identical(norm(result),norm(base))) stop("Use a dedicated results directory")
Sys.setenv(RNASTR_INPUT=norm(study),RNASTR_OUTPUT=norm(result))
for (id in steps) {
  marker <- file.path(result,id,".complete")
  if (file.exists(marker)) unlink(marker)
  message("Running ", basename(paths[[id]]))
  status <- system2(file.path(R.home("bin"),"Rscript"), c("--vanilla",shQuote(file.path(base,"run.R")),"--stage",id))
  if (status!=0 || !file.exists(file.path(result,id,".complete"))) stop("Failed step ",id,call.=FALSE)
}
