# Figure 6a, v6 (2026-11-16, paper palette: four muted line hues; matched designs that are another library's title in orange): GSE123604, the 40 deposited libraries as a ring, drawn with the reference's own code
# (PMC10391632 Fig. 3F, MDuan-GT/BMPC_atlas Figure3B_F.ipynb: 100% stacked geom_bar per cluster, coord_polar, black dashed ring at 0.5 and
# white dashed rings at 0.25 / 0.75, theme_minimal, cluster labels round the rim coloured to match).
# Colour stage 2026-11-17: the four lines in g1-g4 and the rim in acc_dark, from palettes8.json via rkit6.R (env PAL).
# Inner ring: the composition each library's reads contain; outer thin ring: what its title states; rim: the designed library its
# reads match (vermilion where that is another library's title). Libraries in title order: pure, mixtures 1-32, pure.
source(file.path(dirname(sub('--file=', '', grep('--file=', commandArgs(FALSE), value = TRUE))), 'rkit6.R'))
CO <- read.csv(file.path(D, 'd6a_composition.csv')); TI <- read.csv(file.path(D, 'd6a_titles.csv'))
LINES <- c('MCF7', 'Hs 343.T', 'hTERT-HME1', 'Namalwa'); SUB <- c('MCF7', 'Hs_343', 'hTERT', 'Namalwa')
key <- function(t) { if (grepl('pure', t)) { k <- which(sapply(SUB, function(s) grepl(s, t))); c(ifelse(grepl('_1$', t), 0, 2), k) } else c(1, as.integer(sub('.*_', '', t))) }
K <- t(sapply(TI$title, key)); TI <- TI[order(K[, 1], K[, 2]), ]; TI$pos <- seq_len(nrow(TI)); stopifnot(nrow(TI) == 40)
Wr <- reshape(CO[, c('gsm', 'line', 'fraction')], idvar = 'gsm', timevar = 'line', direction = 'wide')
St <- reshape(CO[, c('gsm', 'line', 'stated')], idvar = 'gsm', timevar = 'line', direction = 'wide')
Wm <- as.matrix(Wr[match(TI$gsm, Wr$gsm), paste0('fraction.', LINES)]); Sm <- as.matrix(St[match(TI$gsm, St$gsm), paste0('stated.', LINES)])
hit <- sapply(seq_len(40), function(i) { d <- sqrt(rowMeans((sweep(Sm, 2, Wm[i, ]))^2)); j <- which.min(d); if (isTRUE(all.equal(d[j], d[i]))) i else j })
stopifnot(sum(hit != seq_len(40)) >= 30)
lab <- function(j) ifelse(j <= 4, paste0('P', j), ifelse(j >= 37, paste0('P', j - 36), as.character(j - 4)))
pal <- LCOL                                                                  # g1-g4 from palettes8.json (rkit6.R)
rows <- do.call(rbind, lapply(seq_len(40), function(i) {
  rr <- data.frame(pos = i, line = LINES, ymin = c(0, cumsum(Wm[i, ]))[1:4], ymax = cumsum(Wm[i, ]), ring = 'reads')
  tt <- data.frame(pos = i, line = LINES, ymin = 1.12 + 0.22 * c(0, cumsum(Sm[i, ]))[1:4], ymax = 1.12 + 0.22 * cumsum(Sm[i, ]), ring = 'title')
  rbind(rr, tt) }))
rows$line <- factor(rows$line, levels = LINES)
own <- data.frame(pos = seq_len(40), y = 1.50, lab = lab(seq_len(40)))                      # each spoke's own title (v8: the ring could not be decoded without it)
rim <- data.frame(pos = seq_len(40), y = 1.71, lab = lab(hit), off = hit != seq_len(40)); rim <- rim[rim$off, ]   # the title its reads match, only where that differs
p <- ggplot(rows) +
  geom_rect(aes(xmin = pos - 0.45, xmax = pos + 0.45, ymin = ymin, ymax = ymax, fill = line), linewidth = 0) +
  geom_hline(yintercept = 0.5, colour = '#000000', linetype = 'dashed', linewidth = 0.25) +
  geom_text(data = own, aes(x = pos, y = y, label = lab), size = 5.0 / .pt, family = 'Arial', colour = '#5D6470') +
  geom_text(data = rim, aes(x = pos, y = y, label = lab), size = 5.0 / .pt, family = 'Arial', colour = ROLE$acc_dark) +
  annotate('text', x = 0.5, y = -0.55, label = 'reads\ninside,\ntitles\noutside', size = 5.0 / .pt, family = 'Arial', lineheight = 0.9, colour = '#5D6470') +
  scale_fill_manual(values = pal, name = NULL) + coord_polar() + scale_y_continuous(limits = c(-0.55, 1.77)) + scale_x_continuous(limits = c(0.5, 40.5)) +
  theme_minimal(base_size = 5.5, base_family = 'Arial') +
  labs(caption = 'grey: the title (P1-P4 pure lines, 1-32 mixtures); dashed: 50%\ncoloured: the title its reads match, where that differs (36 of 40)') +
  theme(axis.text = element_blank(), axis.title = element_blank(), panel.grid = element_blank(), legend.position = 'bottom', legend.box.spacing = unit(0.5, 'mm'),
        plot.caption = element_text(size = 5.0, hjust = 0, colour = '#5D6470', lineheight = 1.0, margin = margin(1, 0, 0, 0, 'mm')),
        legend.key.size = unit(2.2, 'mm'), legend.text = element_text(size = 5.0), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(0, 0, 0, 0, 'mm'))
save_panel(p, 'f6a')
cat('libraries whose reads match another title:', sum(hit != seq_len(40)), '\n')
