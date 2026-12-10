# Run from repository root after the SMAS quick start. All files are temporary.
root <- normalizePath(".")
d <- tempfile("post-smas-check-")
dir.create(d)
path <- function(x) normalizePath(file.path(root,x),winslash="/")
config <- jsonlite::read_json("examples/downstream/plots.json")
s <- config$sections$demo
for(k in names(s)) s[[k]] <- path(file.path("examples/downstream",s[[k]]))
config$sections <- list(demo=s)
run <- function(cfg,name){
  f <- file.path(d,paste0(name,".json"));out<-file.path(d,name)
  jsonlite::write_json(cfg,f,auto_unbox=TRUE)
  status<-system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",shQuote(path("workflow/scripts/downstream.R")),shQuote(f),shQuote(out)))
  stopifnot(status==0);out
}
readout <- function(folder,file) read.delim(file.path(folder,file),check.names=FALSE)
a <- run(config,"all")
b <- readout(a,"demo/bubble.tsv")
stopifnot(identical(b$positive,c(6L,0L)),all(b$eligible==18),file.exists(file.path(a,"demo/corr.pdf")))
track <- readout(a,"demo/track.tsv")
stopifnot(nrow(track)==36, ncol(track)==5, file.info(file.path(a,"demo/track.pdf"))$size>0,
          file.info(file.path(a,"demo/track.png"))$size>0, !file.exists(file.path(a,"section_detection.tsv")))
# A different cutoff can be applied without re-running permutations.
s$counts <- path("examples/smas/microbe_counts.tsv")
s$scores <- path("results/smas/scores.csv")
config$sections <- list(demo=s)
config$threshold <- 0
config$genes <- NULL
config$association <- list(cluster="A")
config$plots <- as.list(c("qc","track","corr","association"))
b <- run(config,"microbes-only")
stopifnot(readout(b,"demo/positive_spots.tsv")$positive==6,readout(b,"demo/association.tsv")$n[1]==36)
stopifnot(ncol(readout(b,"demo/track.tsv"))==3,file.info(file.path(b,"demo/track.pdf"))$size>0)
# A retained all-zero taxon and a feature absent after filtering are distinct.
counts <- readout(root,"examples/smas/microbe_counts.tsv")
counts <- counts[1,,drop=FALSE];counts[1,-1]<-0
p <- file.path(d,"zero.tsv");write.table(counts,p,sep="\t",quote=FALSE,row.names=FALSE)
s$counts<-p;s$metadata<-NULL
empty <- s;empty$counts <- file.path(d,"empty.tsv")
write.table(counts[FALSE,,drop=FALSE],empty$counts,sep="\t",quote=FALSE,row.names=FALSE)
config$sections<-list(zero=s,absent=empty);config$threshold<-NULL
config$plots<-as.list(c("qc"))
c <- run(config,"compare")
z <- readout(c,"zero/positive_spots.tsv")
stopifnot(z$positive==0,z$eligible==36,nrow(readout(c,"absent/positive_spots.tsv"))==0,
          !file.exists(file.path(c,"section_detection.tsv")))
cat("Downstream smoke checks passed.\n")
