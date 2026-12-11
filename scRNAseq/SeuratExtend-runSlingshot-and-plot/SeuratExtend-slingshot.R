# install SeuratExtend
# devtools::install_github('fentouxungui/SeuratExtend')

library(Seurat)
library(SeuratExtend)
library(dplyr)
library(ggplot2)


integrated = readRDS("~/paper-data-analysis/2019.12.02_PNAS_PMID31915294_A-cell-atlas-of-the-adult-Drosophila-midgut-scRNAseq/scRNAseq/paper/merged.rds")
integrated_celltype = integrated@meta.data$celltype
simple_celltype = case_when(
  integrated_celltype %in% c("ISC/EB") ~ "ISC/EB",
  integrated_celltype %in% c("AstA-EE", "NPF-EE",  "AstC-EE") ~ "EE",
  integrated_celltype %in% c("aEC1","aEC2","aEC3", "mEC","pEC1","pEC2", "pEC3","dEC") ~ "EC",
  TRUE ~ "other")

integrated@meta.data$simple_celltype <- simple_celltype

# integrated_celltype = integrated@meta.data$integrated_celltype
# simple_celltype = case_when(
#   integrated_celltype %in% c("ISC/EB", "ISC") ~ "ISC/EB",
#   integrated_celltype %in% c("EE") ~ "EE",
#   integrated_celltype %in% c("aEC", "pEC", "mEC", "EC") ~ "EC",
#   integrated_celltype %in% c("dEC") ~ "dEC",
#   TRUE ~ "other")
# 

library(ggplot2)
ggplot(df, aes(x=slingPseudotime_fake)) + 
  geom_histogram() +
  facet_grid(celltype~ .)

ggplot(df, aes(x=slingPseudotime_fake_order)) + 
  geom_histogram() +
  facet_grid(celltype~ .)

sling_id <- 'slingPseudotime_fake_order'
sling <- cds@misc$slingshot$PCA$SlingPseudotime
sling_cells <- rownames(sling)[!is.na(sling[,sling_id])]
features_sub <- features[apply(LayerData(cds, assay = 'RNA', layer = 'data')[features,sling_cells], 1, sum) > ncol(cds)/100]
p <- GeneTrendHeatmap.Slingshot(
  cds, 
  features = features_sub, 
  lineage = sling_id
)

# integrated@meta.data$simple_celltype = simple_celltype

Idents(integrated) <- 'simple_celltype'
cds <- subset(integrated, idents = c("ISC/EB", "EE", "EC"))
# markers = FindAllMarkers(cds, test.use="roc")
markers = FindAllMarkers(cds)
# markers %>%
#   group_by(cluster) %>%
#   arrange(-power) %>%
#   top_n(50, power) %>%
#   pull(gene) -> keep_markers

markers %>%
  group_by(cluster) %>%
  arrange(p_val_adj) %>%
  top_n(100, -p_val_adj) %>%
  pull(gene) -> keep_markers


isc = data.frame(gene=c("Dl", "Smvt", "sna", "polo", "stf", "cnn"),
                 celltype="ISC")
eb = data.frame(gene=c("klu", "E(spl)m3-HLH", "E(spl)malpha-BFM", "E(spl)mbeta-HLH"),
                celltype="EB")
ec = data.frame(gene=c("Myo31DF", "nub", "alphaTry", "betaTry"),
                celltype="EC")
ee = data.frame(gene=c("pros", "AstaA", "AstaC", "Mip", "NPF", "CCHa1", "CCHa2", "Orcokinin", "Tk", "Dh31"),
                celltype = "EE")
provided = rbind(isc, eb, ec, ee)
keep_markers = unique(keep_markers, provided$gene)
table(keep_markers %in% rownames(cds))

cds <- RunSlingshot(cds, 
                    pca_features = keep_markers,
                    pca_ncomponents = 2,
                    pca_scale = TRUE,
                    group.by = "simple_celltype", 
                    start.clus = "ISC/EB", 
                    end.clus = c('EE','EC'))


sling <- cds@misc$slingshot$PCA$SlingPseudotime
cds@misc$slingshot$PCA$SlingshotDataSet

afile <-  list.files('./input-gene-list/', full.names = TRUE)[3]
file_prefix <- tools::file_path_sans_ext(basename(afile))
file_prefix
gene_df <- read.delim(afile)
# print(head(gene_df))
features <- gene_df$SYMBOL
table(features %in% rownames(cds))
features <- features[features %in% rownames(cds)]
# table(apply(LayerData(cds, assay = 'RNA', layer = 'data')[features,], 1, sum)  > 20)
# lineage_name <- unlist(lapply(cds@misc$slingshot$PCA$SlingshotDataSet@lineages, function(x)paste(unlist(x), collapse = "_to_")))
# lineage_name <- gsub('/', '-', lineage_name, fixed = TRUE)
cds <- pseudotime_fake_order(seu = cds, 
                             trajectoryPseudotimes = c('slingPseudotime_1', 'slingPseudotime_2'),
                             celltype_column = 'simple_celltype', 
                             trajectoryTo = c('EC', 'EE'), 
                             trajectoryFrom = 'ISC/EB')


df <- cds@misc$slingshot$PCA$SlingPseudotime
df$celltype <- cds@meta.data$simple_celltype
# ggplot(df, aes(x=slingPseudotime_fake)) + 
#   geom_histogram() +
#   facet_grid(celltype~ .)
# ggplot(df, aes(x=slingPseudotime_fake_order)) + 
#   geom_histogram() +
#   facet_grid(celltype~ .)
sling_id <- 'slingPseudotime_fake_order'
sling_cells <- rownames(df)[!is.na(df[,sling_id])]
# remove features with low expression
features_sub <- features[apply(LayerData(cds, assay = 'RNA', layer = 'data')[features,sling_cells], 1, sum) > ncol(cds)/100]
p <- GeneTrendHeatmap.Slingshot(
  cds, 
  features = features_sub, 
  lineage = sling_id,
)
GeneTrendHeatmap_withCellGroup(p = p, 
                               seu = cds,
                               title = 'ISC/EB to EC and EE using fake psedutime value ranks',
                               celltype_column = 'simple_celltype',
                               siling_id = 'slingPseudotime_fake_order',
                               celltype_levels = c('ISC/EB', 'EC', 'EE'),
                               layout_heights = c(40, 1))

  

# for a demo plot
# p <- GeneTrendHeatmap.Slingshot(
#   cds,
#   features = sample(unique(keep_markers),50),
#   lineage = sling_id,
# )
# GeneTrendHeatmap_withCellGroup(p = p,
#                                seu = cds,
#                                title = 'ISC/EB to EC and EE using fake psedutime value ranks',
#                                celltype_column = 'simple_celltype',
#                                siling_id = 'slingPseudotime_fake_order',
#                                celltype_levels = c('ISC/EB', 'EC', 'EE'),
#                                layout_heights = c(40, 1),
#                                feature_label_size = 8)



















# 
# 
# for (afile in list.files('./input-gene-list/', full.names = TRUE)) {
#   # afile <-  list.files('./input-gene-list/', full.names = TRUE)[1]
#   file_prefix <- tools::file_path_sans_ext(basename(afile))
#   gene_df <- read.delim(afile)
#   print(head(gene_df))
#   features <- gene_df$SYMBOL
#   table(features %in% rownames(cds))
#   features <- features[features %in% rownames(cds)]
#   table(apply(LayerData(cds, assay = 'RNA', layer = 'data')[features,], 1, sum)  > 20)
#   lineage_name <- unlist(lapply(cds@misc$slingshot$PCA$SlingshotDataSet@lineages, function(x)paste(unlist(x), collapse = "_to_")))
#   lineage_name <- gsub('/', '-', lineage_name, fixed = TRUE)
#   for (i in 1:4) {
#     title_name <- paste0(file_prefix, '-', lineage_name[i])
#     # 100 : 20
#     sling_id <- paste0('slingPseudotime_',i)
#     sling_cells <- rownames(sling)[!is.na(sling[,sling_id])]
#     features_sub <- features[apply(LayerData(cds, assay = 'RNA', layer = 'data')[features,sling_cells], 1, sum) > ncol(cds)/100]
#     pdf(file = paste0(title_name,'.pdf'), width = 7.5,height = length(features_sub)/100 * 18)
#     p <- GeneTrendHeatmap.Slingshot(
#       cds, 
#       features = features_sub, 
#       lineage = sling_id
#     )
#     # Change the title  
#     p <- p + labs(title = title_name)
#     print(p)
#     dev.off()
#   }
# }
# 
# p <- p + scale_fill_gradient2(  
#   low = "blue",   
#   mid = "white",   
#   high = "red",  
#   midpoint = 0.5,  # Adjust midpoint as needed  
#   limits = c(0, 1)  # Force full range  
# )
# 
# # p <- p + 
# #   theme(plot.margin = margin(0, 0, 0, 0))
# heatmap_pseudotime_points <- as.numeric(levels(p@data$variable))
# 
# # 获取原始细胞的伪时序值  
# original_pseudotime <- data.frame(pseudotime = cds@misc$slingshot$PCA$SlingPseudotime[[sling_id]],
#                                   cells = colnames(cds),
#                                   cell_type = cds@meta.data$simple_celltype)
# original_pseudotime <- original_pseudotime[!is.na(original_pseudotime$pseudotime),] 
# table(original_pseudotime$cell_type)
# 
# # heatmap_x_range <- range((as.numeric(p@data$variable)))
# # df <- data.frame(x = range(original_pseudotime), 
# #                  y = range((as.numeric(p@data$value))))
# # fit <- lm(y ~ x, data = df)
# # scaled_pseudotime <- unname(predict(fit, newdata = data.frame(x = original_pseudotime)))
# 
# pillar <- data.frame(
#   xmin = min(original_pseudotime$pseudotime), xmax = max(original_pseudotime$pseudotime),
#   ymin = 0, ymax = 0.1
# )
# 
# 
# segments_data <- data.frame(
#   x     =  original_pseudotime$pseudotime,
#   cell_type = original_pseudotime$cell_type
# )
# 
# 
# annotation_bar <- ggplot() +
#   geom_rect(data = pillar,
#             aes(xmin = xmin, xmax = xmax,
#                 ymin = ymin, ymax = ymax),
#             fill = "gray90", color = "gray50") +
#   coord_cartesian(expand = FALSE) +
#   geom_segment(data = segments_data,
#                aes(x = x, xend = x,
#                    y = pillar$ymin, yend = pillar$ymax,
#                    color = cell_type),
#                alpha = 0.5,
#                linewidth = 1.2) +
#   scale_x_continuous(limits = range(heatmap_pseudotime_points)) +
#   # scale_color_manual(values = c("red" = "red", "blue" = "blue")) +
#   labs(title = NULL, x = NULL, y = NULL) + 
#   theme_minimal() +
#   theme(panel.grid = element_blank(),          
#         axis.text.x = element_blank(),         
#         axis.text.y = element_blank(),        
#         axis.ticks = element_blank()) +
#   theme(plot.margin = margin(0, -5, 0, 0)) +
#   theme(legend.position = "bottom")  +
#   guides(color = guide_legend(nrow = 1))
# annotation_bar
# 
# # 组合图形  
# library(patchwork)  
# combined_plot <- p / annotation_bar + plot_layout(heights = c(50, 1)) 
# combined_plot 
# 
# 
# df <- cds@misc$slingshot$PCA$SlingPseudotime
# all(rownames(df) == colnames(cds))
# df$celltype <- cds@meta.data$simple_celltype
# df$slingPseudotime_1[df$celltype == 'EE'] <- NA
# df$slingPseudotime_2[df$celltype == 'EC'] <- NA
# shared_cells <- rownames(df[df$celltype == 'ISC/EB' & !is.na(df$slingPseudotime_1) & !is.na(df$slingPseudotime_2),])
# set.seed(1)
# selected_cells <- sample(shared_cells, round(length(shared_cells)/2))
# df$slingPseudotime_fake <- df$slingPseudotime_1
# df$slingPseudotime_fake[df$celltype == 'EE'] <- -df$slingPseudotime_2[df$celltype == 'EE'] 
# df[selected_cells, 'slingPseudotime_fake'] <- -df[selected_cells, 'slingPseudotime_2']
# table(df$celltype,df$slingPseudotime_fake > 0)
# 
# cds@misc$slingshot$PCA$SlingPseudotime$slingPseudotime_fake <- df$slingPseudotime_fake
# sling_id <- 'slingPseudotime_fake'
# sling <- df
# sling_cells <- rownames(sling)[!is.na(sling[,sling_id])]
# features_sub <- features[apply(LayerData(cds, assay = 'RNA', layer = 'data')[features,sling_cells], 1, sum) > ncol(cds)/100]
# p <- GeneTrendHeatmap.Slingshot(
#   cds, 
#   features = features_sub, 
#   lineage = sling_id
# )
# 
# 
# 
# #### try 2
# df_ordered <- df[order(df$slingPseudotime_fake),]
# heatmap_matrix_raw <- cds@assays$RNA@data[features_sub, rownames(df_ordered)]
# library(zoo)
# heatmap_matrix <- t(apply(heatmap_matrix_raw, 1, function(x) {
#   rollapply(x, width = round(ncol(heatmap_matrix_raw)/200), FUN = mean, align = "center", partial = TRUE)
# }))
# colnames(heatmap_matrix) <- colnames(heatmap_matrix_raw)
# rownames(heatmap_matrix) <- rownames(heatmap_matrix_raw)
# 
# # Calculate gradient scores for each row
# gradient_scores <- apply(heatmap_matrix, 1, SeuratExtend:::compute_gradient)
# 
# sort_df <- data.frame(
#   row = rownames(heatmap_matrix),
#   max = apply(heatmap_matrix, 1, which.max),
#   gradient = gradient_scores
# )
# 
# # Arrange by peak position first and then by gradient score
# sort_df <- sort_df %>%
#   arrange(gradient) %>%
#   arrange(max)
# 
# heatmap_matrix <- heatmap_matrix[sort_df$row,,drop = F]
# 
# heatmap_matrix <- t(apply(heatmap_matrix, 1, scale))
# colnames(heatmap_matrix) <- colnames(heatmap_matrix_raw)
# 
# Heatmap(heatmap_matrix, lab_fill = 'Expression', color_scheme = 'D', y_text_position = "left") +
#   labs(title = 'pseudotime value sorted cells') +
#   theme(axis.text.x = element_blank(),
#         plot.title = element_text(hjust = 0.5, face = "bold", size = rel(1.2)))
# 
# 
# ### try 3
# 
# 
# library(ggplot2)
# ggplot(df, aes(x=slingPseudotime_fake)) + 
#   geom_histogram() +
#   facet_grid(celltype~ .)
# 
# ggplot(df, aes(x=slingPseudotime_fake_order)) + 
#   geom_histogram() +
#   facet_grid(celltype~ .)
# 
# sling_id <- 'slingPseudotime_fake_order'
# sling <- cds@misc$slingshot$PCA$SlingPseudotime
# sling_cells <- rownames(sling)[!is.na(sling[,sling_id])]
# features_sub <- features[apply(LayerData(cds, assay = 'RNA', layer = 'data')[features,sling_cells], 1, sum) > ncol(cds)/100]
# p <- GeneTrendHeatmap.Slingshot(
#   cds, 
#   features = features_sub, 
#   lineage = sling_id
# )


