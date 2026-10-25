source("scripts/utils.R")

install.packages("BiocManager")
BiocManager::install("edgeR")
library(edgeR)
library(ggplot2)

cfg <- load_config()
d <- load_data(cfg)

print(table(sex = d$meta$sex, condition = d$meta$condition))

# filter genes

counts <- d$counts; meta <- d$meta; annot <- d$annot
ensure_dir(cfg$paths$processed)


# Size libraries

lib <- data.frame(sample= colnames(counts),
                  lib_size_M = colSums(counts) / 1e6,
                  sex = meta[colnames(counts), "sex"],
                  condition = meta[colnames(counts), "condition"])
p_lib <- ggplot(lib, aes(reorder(sample, lib_size_M), lib_size_M, fill = condition)) +
  geom_col() + coord_flip() + facet_wrap(~ sex, scales = "free_y") +
  scale_fill_manual(values = pal_condition) + 
  labs(x = NULL, y = "Library size (millions of counts)", title = "Sequencing depth per sample") + 
  theme_repo()
#p_lib
save_plot(p_lib, "library_sizes", cfg, 8, 4)
write_table(lib, "library_size.csv", cfg)

# Gene filter

y_all <-DGEList(counts = counts, group = meta$group)
keep <- filterByExpr(y_all, group = meta$group, min.count = cfg$filter$min_count,
                     min.total.count = cfg$filter$min_total_count)
message("Total genes: ", nrow(counts), " | Kept: ", sum(keep), " | Removed: ", sum(!keep))

avg_all <- rowMeans(cpm(y_all, log = TRUE, prior.count = 1))
df_f <- data.frame(avg_log2cpm = avg_all, status = factor(keep, c(TRUE, FALSE), c("Kept", "Removed")))
p_filter <- ggplot(df_f, aes(avg_log2cpm, fill = status)) + 
  geom_histogram(bins = 60) + scale_fill_manual(values = c(Kept = "#27ae60", Removed = "#c0392b")) +
  labs(x = "Mean log2CPM per gene", y = "Number of genes", title = "Low-expression filter", 
       subtitle = sprintf("%d kept / %d removed", sum(keep), sum(!keep))) + theme_repo()
#p_filter
save_plot(p_filter, "filter_histogram", cfg, 7, 4.5)
