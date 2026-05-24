.libPaths(c("~/R/library", .libPaths()))
df <- read.table("/mnt/c/Users/Lenovo/Downloads/ET_TWAS_harm_all.txt", header=TRUE, sep="\t", quote="", check.names=FALSE)
df$TWAS.P <- as.numeric(df$TWAS.P)
df <- df[!is.na(df$TWAS.P),]
df$FDR <- p.adjust(df$TWAS.P, method="BH")
df$Bonferroni <- p.adjust(df$TWAS.P, method="bonferroni")
cat("FDR<0.05:", sum(df$FDR<0.05), "\n")
cat("Bonferroni<0.05:", sum(df$Bonferroni<0.05), "\n")
df$GeneName <- sub(".*[.]([A-Za-z0-9][A-Za-z0-9._-]*)[.]wgt.*", "\\1", df$FILE)
sig <- df[df$FDR<0.05, c("GeneName","TWAS.Z","TWAS.P","FDR")]
print(sig)
