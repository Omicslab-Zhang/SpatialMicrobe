# Post-SMAS section plots. Usage: Rscript downstream.R config.json NEW_OUTPUT_DIR
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2) stop("Usage: Rscript downstream.R config.json NEW_OUTPUT_DIR")
config <- normalizePath(args[1], mustWork=TRUE)
dest <- normalizePath(dirname(args[2]), mustWork=TRUE)
dest <- file.path(dest, basename(args[2]))
if (file.exists(dest)) stop("Choose a new output directory: ", dest)
cfg <- jsonlite::read_json(config, simplifyVector=FALSE)
setwd(dirname(config))
items <- function(x) as.character(unlist(x, use.names=FALSE))
mods <- items(cfg$plots)
supported <- c("qc","spatial","bubble","heatmap","track","corr","association","regions","sections")
if (!length(mods) || !all(mods %in% supported)) stop("plots must be selected from: ",paste(supported,collapse=", "))
has <- function(m) any(mods %in% m)
table_in <- function(path) {
  if (is.null(path)) stop("Missing required input file")
  read.table(path,header=TRUE,sep=if(grepl("\\.csv(\\.gz)?$",path,ignore.case=TRUE)) "," else "\t",
      check.names=FALSE,colClasses="character",comment.char="",quote="\"",na.strings=NULL)
}
ids <- function(x,what) {
  if (anyNA(x)||any(!nzchar(x))||anyDuplicated(x)) stop("Empty or duplicate ",what)
  x
}
numbers <- function(x,what) {
  v <- suppressWarnings(as.numeric(x))
  if(any(!is.finite(v))) stop("Invalid numeric values in ",what)
  v
}
matrix_in <- function(path) {
  d <- table_in(path)
  if(ncol(d)<2) stop("Matrix needs at least one spot column")
  rn <- ids(d[[1]],"feature IDs")
  cn <- ids(names(d)[-1],"matrix barcodes")
  a <- matrix(numbers(as.matrix(d[-1]),path),nrow(d),length(cn),dimnames=list(rn,cn))
  a
}
load_section <- function(s, id) {
  a <- matrix_in(s$counts)
  if(any(a<0)) stop("Microbial counts must be nonnegative")
  if(!is.null(cfg$threshold)) {
    t <- cfg$threshold
    if(!is.numeric(t)||length(t)!=1 || t<0 || t>1) stop("threshold must be in [0,1]")
    scores <- table_in(s$scores)
    key <- if(is.null(cfg$score_column)) "SMAS_pos_raw" else cfg$score_column
    if(!key %in% names(scores)||!startsWith(key,"SMAS")||!"Microbe" %in% names(scores)) stop("Invalid SMAS score file or column")
    ids(scores$Microbe,"score features")
    if("Sample_ID" %in% names(scores) && any(scores$Sample_ID!=id)) stop("Section name differs from Sample_ID: ",id)
    if(!setequal(scores$Microbe,rownames(a))) stop("Reselecting a threshold requires the full scored matrix: ",id)
    keep <- scores$Microbe[numbers(scores[[key]],key)>t]
    a <- a[keep,,drop=FALSE]
  }
  pos <- table_in(s$coordinates)
  if(!"barcode" %in% names(pos)) stop("Coordinates require barcode")
  ids(pos$barcode,"coordinate barcodes")
  if(!all(c("x","y") %in% names(pos))) {
    pos$x <- pos$pxl_col_in_fullres; pos$y <- pos$pxl_row_in_fullres
  }
  if(!all(c("x","y") %in% names(pos))) stop("Expected x/y or Space Ranger pixel columns")
  bc <- colnames(a)
  if(!is.null(s$whitelist)) {
    bc <- ids(readLines(s$whitelist,warn=FALSE),"whitelist barcodes")
    bc <- bc[bc %in% pos$barcode]
  } else if(!all(bc %in% pos$barcode)) stop("Missing coordinates: ",id)
  pos <- pos[match(bc,pos$barcode),,drop=FALSE]
  if("in_tissue" %in% names(pos)) {
    if(!all(pos$in_tissue %in% c("0","1"))) stop("Invalid in_tissue flag")
    pos <- pos[pos$in_tissue=="1",,drop=FALSE]
  }
  if(!nrow(pos)) stop("No eligible tissue spots: ",id)
  pos$x <- numbers(pos$x,"x"); pos$y <- numbers(pos$y,"y")
  bc <- pos$barcode
  m <- matrix(0,nrow(a),length(bc),dimnames=list(rownames(a),bc))
  shared <- intersect(bc,colnames(a))
  m[,shared] <- a[,shared,drop=FALSE]
  list(m=m,p=pos)
}
teal <- "#257D7C"; brown <- "#874622"
cool <- colorRampPalette(c("#EDF6F4","#91C5BD",teal,"#134D58"))(128)
warm <- colorRampPalette(c("#FFF7E8","#EDBD83","#CF8542",brown,"#602B1B"))(128)
magma <- colorRampPalette(c("#000004","#3B0F70","#8C2981","#DE4968","#FE9F6D","#FCFDBF"))(128)
write_tab <- function(x,key) write.table(x,file.path(folder,paste0(key,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
emit <- function(key,draw,w=7,h=4.6) {
  for(ext in c("pdf","png")) {
    path <- file.path(folder,paste0(key,".",ext))
    if(ext=="pdf") grDevices::cairo_pdf(path,w,h) else png(path,width=w,height=h,units="in",res=300)
    tryCatch({par(mar=c(4,4,3,1),las=1,fg="#193842",col.axis="#344E58"); draw()},finally=dev.off())
  }
}
map <- function(v,title,pal,positive=FALSE) {
  x <- p$x*scale; y <- p$y*scale
  xr <- range(x)+c(-.5,.5); yr <- rev(range(y)+c(-.5,.5))
  if(!is.null(img)) {xr<-c(0,ncol(img));yr<-c(nrow(img),0)}
  plot(xr,yr,xlim=xr,ylim=yr,type="n",asp=1,xaxs="i",yaxs="i",axes=FALSE,xlab="",ylab="",main=title)
  if(!is.null(img)) rasterImage(img,0,nrow(img),ncol(img),0)
  good <- is.finite(v); limit <- if(any(good)) max(c(0,v[good])) else 0
  low <- if(any(good)) min(c(0,v[good])) else 0
  col <- rep("#CFDADC",length(v))
  if(any(good)) col[good] <- pal[1+round((v[good]-low)/max(limit-low,1e-12)*(length(pal)-1))]
  if(positive && !is.null(img)) col[good & v<1] <- NA
  if(positive && is.null(img)) col[good & v<1] <- "#E2E7E8"
  points(x,y,pch=16,cex=point_size,col=adjustcolor_vec(col))
  legend("bottom",legend=format(signif(c(low,(low+limit)/2,limit),3)),pch=15,
         col=pal[c(1,64,128)],horiz=TRUE,bty="n",inset=c(0,-.1),xpd=NA,cex=.8)
}
adjustcolor_vec <- function(x) {ok<-!is.na(x); x[ok]<-adjustcolor(x[ok],alpha.f=.80); x}
safe_rank <- function(x,y,controls) {
  if(length(x)<3 || length(unique(x))<2 || length(unique(y))<2) return(NA_real_)
  design <- qr(controls)
  if(length(x)-design$rank<2) return(NA_real_)
  a <- qr.resid(design,rank(x)); b <- qr.resid(design,rank(y))
  if(sd(a)<1e-8||sd(b)<1e-8) return(NA_real_)
  cor(a,b)
}
heat <- function(z,pal,title,lim) {
  nr<-nrow(z); nc<-ncol(z)
  layout(matrix(c(1,2),nrow=1),widths=c(9,1.5))
  par(mar=c(max(6,min(15,max(nchar(colnames(z)))*.54)),max(6,min(16,max(nchar(rownames(z)))*.5)),3,.3))
  plot.new();plot.window(c(.5,nc+.5),c(nr+.5,.5),xaxs="i",yaxs="i")
  for(i in seq_len(nr)) {
    f <- pal[1+round((pmin(lim[2],pmax(lim[1],z[i,]))-lim[1])/diff(lim)*(length(pal)-1))]
    f[is.na(f)] <- "#C8CCCD"
    rect(seq_len(nc)-.49,i-.49,seq_len(nc)+.49,i+.49,col=f,border=NA)
  }
  axis(1,seq_len(nc),colnames(z),las=2,tick=FALSE,cex.axis=.8)
  axis(2,seq_len(nr),rownames(z),las=1,tick=FALSE,cex.axis=.8);title(main=title)
  par(mar=c(6,.3,3,2.3));plot.new();plot.window(c(0,1),lim,yaxs="i")
  edges<-seq(lim[1],lim[2],length.out=length(pal)+1)
  rect(.55,head(edges,-1),1,tail(edges,-1),col=pal,border=NA)
  axis(4,at=seq(lim[1],lim[2],length.out=3),las=1,cex.axis=.7)
}
sections <- cfg$sections
sid <- ids(names(sections),"section IDs")
if(!length(sid)||any(!grepl("^[A-Za-z0-9_-]+$",sid))) stop("Use named sections with safe directory names")
mx <- items(cfg$microbes); gx <- items(cfg$genes)
invisible(ids(mx,"selected microbes"));invisible(ids(gx,"selected genes"))
if(has(c("sections","association","regions","bubble"))&&!length(mx)) stop("Choose at least one microbe")
stage <- tempfile(".post-smas-",tmpdir=dirname(dest));dir.create(stage)
execute <- function(){
  on.exit(if(dir.exists(stage)) unlink(stage,recursive=TRUE),add=TRUE)
  bysection <- list()
  for(id in sid) {
    s <- sections[[id]]; dat <- load_section(s,id)
    m <- dat$m;p <- dat$p; bc <- p$barcode
    folder <<- file.path(stage,id); dir.create(folder)
    microbes <- intersect(mx,rownames(m))
    if(length(mx)) write_tab(data.frame(microbe=mx,retained=mx %in% microbes),"selected_taxa")
    if(has("sections")) bysection[[id]] <- data.frame(section=id,microbe=mx,
      positive=vapply(mx,function(t) if(t %in% microbes) sum(m[t,]>=1) else NA_integer_,integer(1)),eligible=length(bc))
    write_tab(data.frame(barcode=bc),"eligible_spots")
    if(!any(mods!="sections")) next
    meta <- data.frame(barcode=bc)
    if(!is.null(s$metadata)) {
      meta <- table_in(s$metadata);if(!"barcode" %in% names(meta))stop("Metadata requires barcode")
      ids(meta$barcode,"metadata barcodes")
      if(!all(bc %in% meta$barcode))stop("Metadata missing eligible barcodes in ",id)
      meta <- meta[match(bc,meta$barcode),,drop=FALSE]
    }
    cluster <- meta$cluster
    if(has(c("track","heatmap","bubble","regions","association"))){
      if(is.null(cluster)||any(!nzchar(cluster)))stop("Provide cluster labels for ",id)
    }
    groups <- sort(unique(cluster))
    if(length(groups) && all(grepl("^[0-9]+$",groups))) groups<-groups[order(as.numeric(groups))]
    g <- matrix(numeric(),0,length(bc),dimnames=list(NULL,bc))
    if(length(gx) && has(c("spatial","track","corr","heatmap"))){
      g <- matrix_in(s$expression)
      if(!all(bc %in% colnames(g)) || !all(gx %in% rownames(g)))stop("Missing host barcodes or requested genes in ",id)
      g <- g[gx,bc,drop=FALSE]
    }
    if(has("heatmap")&&!nrow(g))stop("heatmap requires selected genes and expression")
    img <- NULL
    scale <- if(is.null(s$image_scale)) 1 else s$image_scale
    point_size <- if(is.null(cfg$point_size)) .55 else cfg$point_size
    if(!is.finite(scale)||scale<=0||!is.finite(point_size)||point_size<=0)stop("Invalid map scale or point size")
    if(!is.null(s$image)&&has(c("qc","spatial","association"))) img<-png::readPNG(s$image,native=TRUE)
    # map() reads this section's plotting context.
    environment(map) <- environment()
    mm <- m[microbes,,drop=FALSE]
    features <- rbind(mm,g)
    rownames(features) <- c(if(length(microbes))paste0("M: ",microbes),if(nrow(g))paste0("G: ",rownames(g)))
    if(has(c("track","corr","spatial"))&&!length(c(mx,gx)))stop("Choose microbes or genes for feature plots")
    if(has("qc")){
      depth <- if("host_counts" %in% names(meta)) numbers(meta$host_counts,"host_counts") else NULL
      if(any(depth<0))stop("Negative host counts")
      total <- colSums(m)
      qc <- data.frame(p,retained_microbe_counts=total)
      if(!is.null(depth)) qc$host_counts <- depth
      write_tab(qc,"qc_spots")
      if(!is.null(img))emit("histology",function(){
        par(mar=c(1,1,3,1));plot(c(0,ncol(img)),c(nrow(img),0),ylim=c(nrow(img),0),type="n",asp=1,axes=FALSE,xlab="",ylab="",main="Tissue histology")
        rasterImage(img,0,nrow(img),ncol(img),0)
      })
      emit("qc_maps",function(){
        par(mfrow=c(1,1+!is.null(depth)),mar=c(2,1,3,1))
        if(!is.null(depth))map(depth,"Host counts",cool)
        map(total,"Retained microbial counts",warm)
      })
      b <- sort(rowSums(m>=1),decreasing=TRUE)
      write_tab(data.frame(microbe=as.character(names(b)),positive=unname(b),eligible=rep(length(bc),length(b))),"positive_spots")
      emit("positive_spots",function(){if(!length(b)){plot.new();title("No retained microbes");return()}
        par(mar=c(4,10,3,1));barplot(rev(head(b,20)),horiz=TRUE,las=1,col=teal,border=NA,xlab="Positive spots",main="Most frequently detected taxa")})
    }
    if(has("spatial")) for(i in seq_len(nrow(features))){
      name <- rownames(features)[i]; micro <- i<=nrow(mm)
      key <- sprintf("spatial_%02d",i)
      write_tab(data.frame(p,feature=name,value=features[i,]),key)
      emit(key,function()map(features[i,],name,if(micro)magma else warm,micro))
    }
    if(has("bubble") && length(microbes)){
      z <- expand.grid(microbe=microbes,cluster=groups,stringsAsFactors=FALSE)
      z$eligible <- vapply(z$cluster,function(k)sum(cluster==k),integer(1))
      z$positive <- mapply(function(t,k)sum(m[t,cluster==k]>=1),z$microbe,z$cluster)
      z$percent <- 100*z$positive/z$eligible;write_tab(z,"bubble")
      emit("bubble",function(){
        par(mar=c(5,9,5,1));plot.new();plot.window(c(.4,length(groups)+.6),c(length(microbes)+.6,.4))
        points(match(z$cluster,groups),match(z$microbe,microbes),pch=16,col=teal,cex=3*sqrt(z$percent/100))
        axis(1,seq_along(groups),groups,las=2,cex.axis=.8);axis(2,seq_along(microbes),microbes,las=1)
        title(main="Detection by cluster",line=3);title(xlab="Cluster")
        legend("top",inset=c(0,-.1),xpd=NA,horiz=TRUE,bty="n",legend=c("10%","50%","100%"),pch=16,col=teal,pt.cex=3*sqrt(c(.1,.5,1)),cex=.7)
      })
    }
    if(has("heatmap")){
      mu <- do.call(cbind,lapply(groups,function(k)rowMeans(g[,cluster==k,drop=FALSE])))
      dimnames(mu)<-list(gx,groups)
      lo<-apply(mu,1,min);span<-apply(mu,1,max)-lo
      scaled <- (mu-lo)/ifelse(span==0,1,span)
      write_tab(data.frame(gene=gx,mu,check.names=FALSE),"gene_cluster_means")
      emit("heatmap",function()heat(scaled,warm,"Mean expression within gene (0 = low, 1 = high)",c(0,1)))
    }
    if(has("track") && nrow(features)){
      means <- do.call(rbind,lapply(groups,function(k)rowMeans(features[,cluster==k,drop=FALSE])))
      rownames(means)<-groups
      tree <- if(length(groups)>1)hclust(dist(scale(means,center=TRUE,scale=apply(means,2,function(v)max(sd(v),1e-10))))) else NULL
      ordered <- if(is.null(tree))groups else groups[tree$order]
      ord <- order(match(cluster,ordered),seq_along(cluster))
      write_tab(data.frame(barcode=bc[ord],cluster=cluster[ord],t(features[,ord,drop=FALSE]),check.names=FALSE),"track")
      emit("track",function(){
        layout(matrix(seq_len(nrow(features)+1)));par(mar=c(0,9,0,1))
        edges<-cumsum(c(0,as.numeric(table(factor(cluster,levels=ordered)))))
        mids<-(head(edges,-1)+tail(edges,-1))/2+.5
        plot.new();plot.window(c(.5,length(ord)+.5),c(0,1));text(mids,.35,ordered,cex=.7)
        if(!is.null(tree)){
          nodes<-list()
          for(j in seq_len(nrow(tree$merge))){
            node<-function(k)if(k<0)c(mids[match(groups[-k],ordered)],0)else nodes[[k]]
            l<-node(tree$merge[j,1]);r<-node(tree$merge[j,2]);h<-tree$height[j]/max(tree$height,1e-10)
            lines(c(l[1],l[1],r[1],r[1]),.52+.45*c(l[2],h,h,r[2]));nodes[[j]]<-c(mean(c(l[1],r[1])),h)
          }
        }
        colors<-hcl.colors(length(groups),"Dark 3")[match(cluster[ord],ordered)]
        for(j in seq_len(nrow(features))){
          v<-features[j,ord];plot(seq_along(v),v,type="h",col=colors,axes=FALSE,xlab="",ylab="",ylim=range(c(v,0,1)),xlim=c(.5,length(ord)+.5),xaxs="i")
          mtext(rownames(features)[j],2,las=1,line=.3,cex=.7)
        }
      },h=max(3,.55*(nrow(features)+1)))
    }
    if(has("corr") && nrow(features)){
      z <- suppressWarnings(cor(t(features),method="spearman"))
      write_tab(data.frame(feature=rownames(z),z,check.names=FALSE),"correlation")
      emit("corr",function()heat(z,colorRampPalette(c("#3957A6","white","#AD173C"))(129),"Spot-wise Spearman correlation",c(-1,1)))
    }
    if(has("association") && length(microbes)){
      depth<-numbers(meta$host_counts,"host_counts")
      if(length(depth)!=length(bc)||any(depth<0))stop("Association requires nonnegative host_counts")
      band<-cfg$association
      if(sum(c(!is.null(band$cell_column),!is.null(band$cluster)))!=1)stop("Choose association.cell_column OR association.cluster")
      cell<-!is.null(band$cell_column)
      if(cell){
        if(!band$cell_column %in% names(meta))stop("Missing cell proportion column")
        value<-meta[[band$cell_column]]
        v<-suppressWarnings(as.numeric(value))
        if(any(is.na(v) & !value %in% c("","NA","NaN")))stop("Invalid cell proportion in ",band$cell_column)
        if(any(!is.na(v)&(!is.finite(v)|v<0|v>1)))stop("Cell proportions must be in [0,1]")
        label<-band$cell_column
      }else{
        if(!band$cluster %in% groups)stop("Unknown association cluster")
        v<-as.numeric(cluster==band$cluster);label<-paste("Cluster",band$cluster)
      }
      ok<-is.finite(v)&depth>0
      emit("association_map",function()map(ifelse(ok,v,NA),label,cool))
      for(j in seq_along(microbes)) emit(sprintf("association_pair_%02d",j),function(){
        par(mfrow=c(1,2),mar=c(2,1,3,1))
        map(ifelse(ok,v,NA),label,cool)
        map(ifelse(ok,mm[j,],NA),microbes[j],magma,TRUE)
      })
      write_tab(data.frame(p,eligible=ok,target=v,t(mm),check.names=FALSE),"association_spots")
      rows<-list()
      for(t in microbes) for(mode in c("detection","positive_count")){
        use<-ok & (mode=="detection"|m[t,]>=1)
        y<-m[t,use];if(mode=="detection")y<-as.numeric(y>=1)
        controls<-cbind(intercept=rep(1,sum(use)),depth=rank(depth[use]))
        if(cell && length(unique(cluster[use]))>1) controls<-cbind(controls,model.matrix(~factor(cluster[use]))[,-1,drop=FALSE])
        rows[[length(rows)+1]]<-data.frame(target=label,microbe=t,measure=mode,n=sum(use),rho=safe_rank(v[use],y,controls))
      }
      result<-do.call(rbind,rows);write_tab(result,"association")
      emit("association",function(){par(mar=c(4,11,3,1));yy<-seq_len(nrow(result))
        plot(c(-1,1),range(c(0,yy+1)),type="n",xlab="Adjusted rank correlation",ylab="",yaxt="n",main=label)
        axis(2,yy,paste(result$microbe,result$measure),las=1,cex.axis=.7);abline(v=0,col="grey80");points(result$rho,yy,pch=16,col=teal)
        missing<-is.na(result$rho)
        if(any(missing)) text(rep(0,sum(missing)),yy[missing],"NA",cex=.7)})
    }
    if(has("regions") && length(microbes)){
      gr<-items(cfg$regions)
      if(length(gr)!=2||anyDuplicated(gr)||!all(gr %in% groups))stop("Choose two distinct observed clusters in regions")
      z<-expand.grid(microbe=microbes,cluster=gr,stringsAsFactors=FALSE)
      z$eligible<-vapply(z$cluster,function(k)sum(cluster==k),integer(1))
      z$positive<-mapply(function(t,k)sum(m[t,cluster==k]>=1),z$microbe,z$cluster)
      z$percent<-100*z$positive/z$eligible;write_tab(z,"regions")
      emit("regions",function(){
        par(mar=c(4,10,3,2));yy<-barplot(matrix(z$percent,nrow=2,byrow=TRUE),beside=TRUE,horiz=TRUE,names.arg=microbes,
          las=1,col=c(teal,"#91C5BD"),border=NA,legend.text=gr,args.legend=list(bty="n",cex=.8),xlim=c(0,120),xlab="Positive spots (%)",main="Compare regions")
        text(z$percent+1,as.vector(t(yy)),paste(z$positive,z$eligible,sep="/"),adj=0,cex=.65)
      },h=max(4,.6*length(microbes)+1))
    }
  }
  if(has("sections")){
    z<-do.call(rbind,bysection);z$percent<-100*z$positive/z$eligible
    folder<<-stage;write_tab(z,"section_detection")
    emit("section_detection",function(){
      par(mar=c(1,1,3,1));plot.new();plot.window(c(0,1),c(nrow(z)+.7,-.6))
      title("Detection by section")
      cols<-c(.02,.31,.65,.86)
      text(cols,0,c("Section","Microbe","Positive / eligible","Rate"),adj=0,font=2,cex=.85)
      for(j in seq_len(nrow(z))){
        if(j%%2==1)rect(0,j-.46,1,j+.46,col="#EAF4F1",border=NA)
        values<-c(z$section[j],z$microbe[j],if(is.na(z$positive[j]))"Not retained" else paste(z$positive[j],z$eligible[j],sep="/"),
                  if(is.na(z$percent[j]))"NA" else sprintf("%.1f%%",z$percent[j]))
        text(cols,j,values,adj=0,cex=.8)
      }
    },h=max(3,.4*nrow(z)+1))
  }
  if(!file.copy(config,file.path(stage,"settings.json")))stop("Could not preserve settings")
  if(file.exists(dest)||!file.rename(stage,dest))stop("Could not publish output: ",dest)
}
execute()
