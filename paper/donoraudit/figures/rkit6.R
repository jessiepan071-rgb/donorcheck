# Shared setup for the v6 R panels: content size of a slot from lay6 (via python), svglite output in figures/v5/panels.
suppressPackageStartupMessages({library(ggplot2); library(svglite)})
ROOT <- normalizePath(file.path(dirname(sub('--file=', '', grep('--file=', commandArgs(FALSE), value = TRUE))), '..', '..'))
D <- file.path(ROOT, 'figures', 'v5', 'data'); PAN <- Sys.getenv('PAN_DIR', file.path(ROOT, 'figures', 'v6', 'panels'))   # v7: PAN_DIR=figures/v7/panels
if (nzchar(Sys.getenv('FK_OUT'))) PAN <- file.path(Sys.getenv('FK_OUT'), 'panels')   # colour stage: FK_OUT wins over PAN_DIR (as kit6.py)
dir.create(PAN, recursive = TRUE, showWarnings = FALSE)
# colour roles (2026-11-17): palettes8.json, system from env PAL (default: the file's default); ROLE$rec, ROLE$reads, ROLE$acc_dark, ROLE$g1 ...
local({
  spec <- jsonlite::fromJSON(file.path(ROOT, 'scripts', 'v6', 'palettes8.json'))
  sys <- Sys.getenv('PAL', spec$default); if (!nzchar(sys)) sys <- spec$default
  if (!sys %in% names(spec$systems)) stop(sprintf('PAL=%s: not one of %s', sys, paste(names(spec$systems), collapse = ', ')))
  r <- spec$systems[[sys]]; ROLE <<- r[vapply(r, function(v) is.character(v) && startsWith(v, '#'), logical(1))]; PAL_SYSTEM <<- sys
})
LCOL <- c('MCF7' = ROLE$g1, 'Hs 343.T' = ROLE$g2, 'hTERT-HME1' = ROLE$g3, 'Namalwa' = ROLE$g4)   # GSE123604 lines, as kit6.LCOL
slot_mm <- function(name) {
  out <- system2('python3', c('-c', shQuote(sprintf("import sys; sys.path.insert(0, '%s'); from lay6 import slot; print(*slot('%s'))", file.path(ROOT, 'scripts', 'v6'), name))), stdout = TRUE)
  as.numeric(strsplit(out, ' ')[[1]])
}
save_panel <- function(p, name, w = NULL, h = NULL) {
  wh <- slot_mm(name); w <- if (is.null(w)) wh[1] else w; h <- if (is.null(h)) wh[2] else h
  svglite(file.path(PAN, paste0(name, '.svg')), width = w / 25.4, height = h / 25.4, bg = 'transparent', fix_text_size = FALSE)
  print(p); invisible(dev.off()); cat(sprintf('%s written (%.0f x %.0f mm)\n', name, w, h))
}
th <- function(base = 5.5) theme_classic(base_size = base, base_family = 'Arial') +
  theme(axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25), plot.margin = margin(1, 1, 1, 1, 'mm'),
        legend.key.size = unit(2.4, 'mm'), legend.text = element_text(size = 5), legend.title = element_text(size = 5.5))
