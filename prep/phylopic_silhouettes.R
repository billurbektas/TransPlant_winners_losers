# Silhouettes for the concept figure (Fig 1): the four species that illustrate the resident and
# novel winners and losers at DE Grainau, fetched once from PhyloPic. One script outside the
# targets pipeline, as P6: the images are a frozen input, not a target, and rphylopic is not in
# the project library, so the script runs outside renv. The figure script (analysis/09)
# reads the table written here and draws the silhouettes with ggplot2 alone.
#
# Run from the repository root, outside renv (rphylopic and png in the user library):
#   Rscript --no-init-file prep/phylopic_silhouettes.R
#
# Reads:  PhyloPic (api.phylopic.org), one image per species, by its UUID
# Writes: data/derived/prep/phylopic_meta.csv (per species: image UUID, contributor, licence,
#         raster size) and data/derived/prep/phylopic_silhouettes.csv (the filled pixels as runs:
#         species, row, first and last column), both small enough to be tracked
# Checks: four species; every image CC0 (no attribution needed) or Public Domain Mark; every
#         raster has filled pixels

suppressPackageStartupMessages(library(rphylopic))
species <- c("Achillea millefolium", "Lotus corniculatus", "Plantago lanceolata", "Cynosurus cristatus")
rows <- lapply(species, function(s) {
  uuid <- suppressWarnings(get_uuid(name = s, n = 1))
  a <- get_attribution(uuid = uuid)$images[[1]]
  img <- get_phylopic(uuid = uuid, format = "raster", height = 800)
  filled <- img[, , 4] > 0.5 # the alpha channel: the silhouette
  stopifnot(any(filled))
  runs <- do.call(rbind, lapply(seq_len(nrow(filled)), function(r) {
    v <- filled[r, ]; if (!any(v)) return(NULL)
    d <- diff(c(FALSE, v, FALSE)); data.frame(row = r, first = which(d == 1), last = which(d == -1) - 1)
  }))
  data.frame(species = s, uuid = uuid, contributor = a$contributor, licence = a$license_abbr,
             height_px = nrow(filled), width_px = ncol(filled), runs)
})
out <- do.call(rbind, rows)
stopifnot(length(unique(out$species)) == 4, all(unique(out$licence) %in% c("CC0 1.0", "Public Domain Mark 1.0")))
write.csv(unique(out[c("species", "uuid", "contributor", "licence", "height_px", "width_px")]), "data/derived/prep/phylopic_meta.csv", row.names = FALSE)
write.csv(out[c("species", "row", "first", "last")], "data/derived/prep/phylopic_silhouettes.csv", row.names = FALSE)
cat("silhouettes:", paste(unique(paste0(out$species, " (", out$contributor, ", ", out$licence, ")")), collapse = "; "), "\n",
    "rows written:", nrow(out), "\n")
