# Assemble the example from the PNGs produced by downstream.R.
library(grid)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply a section output directory and the destination PNG.")
panels <- c(
  "Tissue QC" = "qc_maps",
  "Spatial feature map" = "spatial_01",
  "Detection by cluster" = "bubble",
  "Expression by cluster" = "heatmap",
  "Scanpy TrackPlot" = "track",
  "Feature correlation" = "corr",
  "Cell type and microbe" = "association_pair_01",
  "Compare regions" = "regions"
)
width <- 1600
height <- 1960
png(args[2], width = width, height = height, res = 150, bg = "white")
grid.newpage()
for (i in seq_along(panels)) {
  x <- ((i - 1L) %% 2L + 0.5) / 2
  top <- 1 - ((i - 1L) %/% 2L) / 4
  grid.rect(x, top - .017, width = .48, height = .026,
            gp = gpar(fill = "#DCEBF0", col = NA))
  grid.text(paste(i, names(panels)[i], sep = "   "), x - .23, top - .017,
            just = "left", gp = gpar(col = "#12384B", fontsize = 13, fontface = "bold"))
  path <- file.path(args[1], paste0(panels[i], ".png"))
  img <- png::readPNG(path, native = TRUE)
  scale <- min(.48 * width / ncol(img), .206 * height / nrow(img))
  grid.raster(img, x, top - .137, width = ncol(img) * scale / width,
              height = nrow(img) * scale / height)
}
invisible(dev.off())
