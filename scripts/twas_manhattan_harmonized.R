.libPaths(c("~/R/library", .libPaths()))
library(ggplot2)
library(ggrepel)

df <- read.table("/mnt/c/Users/Lenovo/Downloads/ET_TWAS_clean_all.txt",
  header=TRUE, sep="\t", stringsAsFactors=FALSE, quote="", check.names=FALSE)

df$GeneName <- sub(".*\\.([A-Za-z0-9][A-Za-z0-9._-]*)\\.wgt.*", "\\1", df$FILE)
df$TWAS.Z   <- as.numeric(df$TWAS.Z)
df$TWAS.P   <- as.numeric(df$TWAS.P)
df$CHR      <- as.numeric(df$CHR)
df$P0       <- as.numeric(df$P0)
df <- df[!is.na(df$TWAS.P) & !is.na(df$CHR) & !is.na(df$P0) & is.finite(df$TWAS.P), ]
df <- df[order(df$CHR, df$P0), ]

n_genes        <- nrow(df)
bonf_p         <- 0.05 / n_genes
bonf_threshold <- -log10(bonf_p)
df$neg_log10_p <- -log10(pmax(df$TWAS.P, .Machine$double.xmin))
df$significant <- df$TWAS.P < bonf_p

chr_list    <- sort(unique(df$CHR))
chr_maxpos  <- tapply(df$P0, df$CHR, max)
chr_offsets <- c(0, cumsum(as.numeric(chr_maxpos[as.character(chr_list)])))
names(chr_offsets) <- c(as.character(chr_list), "end")
df$pos_cum  <- df$P0 + chr_offsets[as.character(df$CHR)]
chr_centers <- tapply(df$pos_cum, df$CHR, mean)

chr_colors <- setNames(rep(c("#2E75B6","#C0392B"), length.out=length(chr_list)), as.character(chr_list))
df$col <- chr_colors[as.character(df$CHR)]
df$y_plot <- pmin(df$neg_log10_p, 50)
df$clipped <- df$neg_log10_p > 50
df$label <- ifelse(df$GeneName == "KRTCAP3", "KRTCAP3", NA)

cat("Toplam gen:", n_genes, "\n")
cat("Bonferroni anlamli:", sum(df$significant), "\n")
cat("Clipped:", sum(df$clipped), "\n")

p <- ggplot(df, aes(x=pos_cum, y=y_plot, color=col)) +
  geom_point(size=ifelse(df$significant, 1.4, 0.8),
             alpha=ifelse(df$significant, 0.9, 0.4),
             shape=ifelse(df$clipped, 17, 16)) +
  scale_color_identity() +
  geom_hline(yintercept=bonf_threshold, linetype="dashed", color="black", linewidth=0.7) +
  annotate("text", x=max(df$pos_cum)*0.01, y=bonf_threshold+1.8,
    label=sprintf("Bonferroni (p=%.0e)", bonf_p), size=3, hjust=0) +
  geom_text_repel(aes(label=label), na.rm=TRUE, size=3.5,
    fontface="bold.italic", color="black", box.padding=0.5) +
  scale_x_continuous(breaks=as.numeric(chr_centers), labels=names(chr_centers), expand=c(0.01,0.01)) +
  scale_y_continuous(limits=c(0, 50), expand=c(0.02,0.02)) +
  labs(title="TWAS Manhattan Plot - Essential Tremor",
    subtitle=sprintf("GTEx Brain Cortex | %d genes | %d Bonferroni significant", n_genes, sum(df$significant)),
    x="Chromosome", y=expression(-log[10](italic(P)))) +
  theme_classic(base_size=13) +
  theme(plot.title=element_text(face="bold", size=14, hjust=0.5),
    plot.subtitle=element_text(size=10, hjust=0.5, color="#555555"),
    axis.text.x=element_text(size=8, angle=45, hjust=1),
    legend.position="none")

ggsave("/mnt/c/Users/Lenovo/Downloads/twas_manhattan_clean.png",
  plot=p, width=14, height=7, dpi=300, bg="white")
cat("Kaydedildi!\n")
