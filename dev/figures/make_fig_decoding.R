
# By Mike Barkasi
# GNU GPLv3: https://www.gnu.org/licenses/gpl-3.0.en.html
#   Copyright (c) 2026

# Makes the schematic of barcode decoding used in the README and the basic demo tutorial.
# Run from the package root: Rscript dev/figures/make_fig_decoding.R

library(ggplot2)

# A toy 8-bit codebook with Hamming weight 4 and minimum Hamming distance 4
codebook <- rbind(
  "Gene A"  = c(1, 1, 1, 1, 0, 0, 0, 0),
  "Gene B"  = c(1, 1, 0, 0, 1, 1, 0, 0),
  "Blank 1" = c(0, 0, 1, 1, 1, 1, 0, 0)
)

# Four spots, all truly gene A, read with different bit flips
reads <- rbind(
  c(1, 1, 1, 1, 0, 0, 0, 0), # no flips: read as A
  c(1, 1, 1, 0, 0, 0, 0, 0), # one 1>0 flip: corrected to A
  c(1, 1, 0, 0, 1, 0, 0, 0), # three flips: one off B, corrected to B
  c(0, 1, 1, 1, 1, 1, 0, 0)  # three flips: one off blank 1, corrected to blank 1
)
truth      <- codebook["Gene A", ]
row_labels <- c(
  "Spot 1: no flips",
  "Spot 2: one flip",
  "Spot 3: three flips",
  "Spot 4: three flips"
)
outcomes <- c(
  "read as A\n(read, corrected, hit)",
  "corrected to A\n(corrected, hit)",
  "corrected to B\n(corrected, not a hit)",
  "corrected to blank 1\n(corrected, not a hit)"
)

# Long format for tiles
tiles <- function(mat, labels, panel) {
  df <- expand.grid(row = seq_len(nrow(mat)), bit = seq_len(ncol(mat)))
  df$value   <- mat[cbind(df$row, df$bit)]
  df$label   <- factor(labels[df$row], levels = rev(labels))
  df$panel   <- panel
  df$flipped <- FALSE
  df
}
df_cb    <- tiles(codebook, rownames(codebook), "Codebook")
df_reads <- tiles(reads, row_labels, "Four spots of gene A, as read")
df_reads$flipped <- df_reads$value != truth[df_reads$bit]
df <- rbind(df_cb, df_reads)
df$panel <- factor(df$panel, levels = c("Codebook", "Four spots of gene A, as read"))

df_out <- data.frame(
  label   = factor(row_labels, levels = rev(row_labels)),
  bit     = ncol(reads) + 0.8,
  outcome = outcomes,
  panel   = factor("Four spots of gene A, as read", levels = levels(df$panel))
)

fig <- ggplot(df, aes(x = bit, y = label)) +
  geom_tile(aes(fill = factor(value)), color = "white", linewidth = 1.5, width = 0.95, height = 0.8) +
  geom_tile(
    data = df[df$flipped, ], fill = NA, color = "red3", linewidth = 1.2, width = 0.95, height = 0.8
  ) +
  geom_text(aes(label = value, color = factor(value)), size = 4.2) +
  geom_text(data = df_out, aes(label = outcome), hjust = 0, size = 3.4, lineheight = 0.9) +
  scale_fill_manual(values = c("0" = "gray90", "1" = "skyblue4")) +
  scale_color_manual(values = c("0" = "gray30", "1" = "white")) +
  scale_x_continuous(breaks = 1:8, limits = c(0.4, 13), name = "Bit") +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  labs(y = NULL) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position  = "none",
    panel.grid       = element_blank(),
    strip.text       = element_text(face = "bold"),
    axis.title.x     = element_text(hjust = 0.3),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

for (out in c("man/figures/fig_decoding.png", "vignettes/articles/fig_decoding.png")) {
  ggsave(out, fig, width = 9, height = 4.6, dpi = 200)
}
