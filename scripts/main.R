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

to_long <- function(mat, stage) {
  data.frame(gene = rep(rownames(mat), ncol(mat)),
             sample= rep(colnames(mat), each = nrow(mat)),
             value = as.vector(mat), stage = stage,
             stringsAsFactors = FALSE)
}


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
p_lib
save_plot(p_lib, "library_sizes", cfg, 8, 4)
write_table(lib, "library_size.csv", cfg)

# Gene filter

y_all <-DGEList(counts = counts, group = meta$group) #organized the data into an edgeR object
keep <- filterByExpr(y_all, group = meta$group, min.count = cfg$filter$min_count,
                     min.total.count = cfg$filter$min_total_count)
message("Total genes: ", nrow(counts), " | Kept: ", sum(keep), " | Removed: ", sum(!keep))

avg_all <- rowMeans(cpm(y_all, log = TRUE, prior.count = 1))
df_f <- data.frame(avg_log2cpm = avg_all, status = factor(keep, c(TRUE, FALSE), c("Kept", "Removed")))
p_filter <- ggplot(df_f, aes(avg_log2cpm, fill = status)) + 
  geom_histogram(bins = 60) + scale_fill_manual(values = c(Kept = "#27ae60", Removed = "#c0392b")) +
  labs(x = "Mean log2CPM per gene", y = "Number of genes", title = "Low-expression filter", 
       subtitle = sprintf("%d kept / %d removed", sum(keep), sum(!keep))) + theme_repo()
p_filter
save_plot(p_filter, "filter_histogram", cfg, 7, 4.5)

# Normalization (TMM + log2CPM)

y <- y_all[keep, keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")

lcpm_raw <- cpm(y, log= TRUE, prior.count = 2, normalized.lib.sizes = FALSE)
lcpm <- cpm(y, log=TRUE, prior.count = 2, normalized.lib.sizes = TRUE)
log_counts <- log2(counts[keep, ]+1)

long <- rbind(
  to_long(log_counts, "1. log2(counts + 1)"),
  to_long(lcpm_raw, "2. log2CPM (library size only)"),
  to_long(lcpm, "3. log2CPM + TMM")
)

long$condition <- meta[long$sample, "condition"]
long$sex <- meta[long$sample, "sex"]

p_box <- ggplot(
  long, aes(sample, value, fill=condition)
) + geom_boxplot(outlier.size = 0.2, linewidth = 0.3) + 
  facet_wrap(~stage, ncol=1, scales = "free_y") + #three panels according to stage
  scale_fill_manual(values = pal_condition) +
  labs(
    x = NULL, 
    y = "Expression (log2 scale)",
    title = "Before and after normalization"
  ) + theme_repo(10) + theme(axis.text.x = element_text(angle = 60, hjust =1))
save_plot(p_box, "qc_boxplots_normalization", cfg, 8, 9)

p_dens <- ggplot(
  long, aes(value, group = sample, colour = condition, linetype = sex)
) + geom_density(linewidth = 0.5) + facet_wrap(~ stage, ncol = 1, scales = "free") +
  scale_colour_manual(values= pal_condition) + 
  labs( x = "Expression log2 scale", y="Density", title="Expression distributions per sample") + theme_repo(10)
save_plot(p_dens, "qc_density_normalization", cfg, 7,9)

norm_tab <- data.frame(sample = colnames(y), lib_size = y$samples$lib.size,
                       tmm_norm_factor = y$sample$norm.factors)
write_table(norm_tab, "qc_tm_factors.csv", cfg)
