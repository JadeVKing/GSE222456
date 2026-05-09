getwd()

# BiocManager::install("pathview")
# if (!requireNamespace("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# BiocManager::install("gtsummary")
if (T) {
  library(pathview)
  library(clusterProfiler) #富集分析主要的包
  library(org.Mm.eg.db) #查找物种注释信息
  library(ggplot2) #分面绘图所需
  library(tidyverse)
  library(DOSE)
  library(ggthemes)
  library(biomaRt)
  library(enrichplot)
  library(ReactomePA)
  library(msigdbr)
  library(topGO)
  library(stringr)
  library(cowplot)
  library(msigdbr)
  library(sjPlot) #三线表查看
  library(ggrepel)
  library(gtsummary)
}

# 读取数摇：基因差异分析的结果####
DEG <- sig_tbl$gene
DEG <- unique(DEG)
str(DEG)
## 方法一、转换基因ID####org.Mm.eg.db 小鼠####
# Genes = mapIds(x = org.Mm.eg.db,#注释包
#                keys = rownames(DEG_UD), #需要转换的基因ID
#                keytype = "SYMBOL", #需要转换的类型
#                column = "ENTREZID")  #需要转换为的类型
# ### 转化为数据框
# table <- as.data.frame(Genes)
# ## 方法二、转换基因ID
# Genes = mapIds(x = org.Mm.eg.db,#注释包
#                keys = rownames(DEG_UD), #需要转换的基因Symbol
#                keytype = "SYMBOL", #需要转换的类型
#                column = "ENTREZID") #需要转换为的类型
#
# # 方法三、转换基因ID
Genes <- bitr(
  DEG,
  fromType = "SYMBOL", #输入数据的类型
  toType = c("ENTREZID"), #要转换的数据类型
  OrgDb = org.Mm.eg.db
) #物种
# 合并####

DEG <- merge(DEG, Genes, by.x = "gene", by.y = "SYMBOL")

DEG$g <- ifelse(
  DEG$pvalue > 0.05,
  'stable',
  ifelse(
    DEG$log2FoldChange > 1,
    'UP',
    ifelse(DEG$log2FoldChange < -1, 'DOWN', 'stable')
  )
)
table(DEG$g)
gene_up <- DEG[DEG$g == 'UP', 'ENTREZID']
gene_down <- DEG[DEG$g == 'DOWN', 'ENTREZID']
gene_diff <- Genes$ENTREZID
# gene_all=as.character(DEG[ ,'ENTREZID'])
# data(geneList, package="DOSE")
boxplot(DEG$log2FoldChange)

# 创建GSEA分析基因列表
GSEA_list <- DEG %>% dplyr::select(ENTREZID, log2FoldChange)
# 降序
GSEA_lmn <- GSEA_list %>% dplyr::arrange(desc(log2FoldChange)) #方法一
# GSEA_list = GSEA_list[order(GSEA_list$log2FoldChange,decreasing = TRUE),]#方法二
# GSEA_list
GSEA_lmn
geneList = GSEA_lmn[, 2]
names(geneList) = as.character(GSEA_lmn[, 1])
geneList

# EnrichGO富集----
ego_up <- enrichGO(
  gene = DEG_sub[DEG_sub$class %in% "Reversal_down_to_up", 3],
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "ALL",
  pAdjustMethod = "BH"
)

ego_down <- enrichGO(
  gene = DEG_sub[DEG_sub$class == "Reversal_up_to_down", 3],
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "ALL",
  pAdjustMethod = "BH"
)
df_up <- as.data.frame(ego_up) %>% mutate(Direction = "Reversed_UP")
df_down <- as.data.frame(ego_down) %>% mutate(Direction = "Reversed_DOWN")

df_all <- bind_rows(df_up, df_down)
write.table(
  df_all,
  file = "GO_reversal_enrichment.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

df_plot <- df_all %>%
  mutate(
    Direction = recode(
      Direction,
      "Reversed_UP" = "Re-activated pathways",
      "Reversed_DOWN" = "Suppressed disease pathways"
    ),

    # GeneRatio 转 numeric
    GeneRatio_num = as.numeric(sub("/.*", "", GeneRatio)) /
      as.numeric(sub(".*/", "", GeneRatio)),

    # 左右方向控制
    GeneRatio_dir = ifelse(
      Direction == "Suppressed disease pathways",
      -GeneRatio_num,
      GeneRatio_num
    )
  ) %>%
  group_by(Direction) %>%
  arrange(p.adjust) %>%
  slice_head(n = 15) %>%
  ungroup()

p <- ggplot(
  df_plot,
  aes(
    x = GeneRatio_dir,
    y = reorder(Description, GeneRatio_dir),
    color = Direction,
    size = Count
  )
) +

  geom_point(alpha = 0.9) +

  # ====== 中线（机制分界）======
  geom_vline(
    xintercept = 0,
    linetype = "solid",
    linewidth = 0.5,
    color = "grey30"
  ) +

  # ====== 机制区块标题（左右）======
  annotate(
    "text",
    x = max(df_plot$GeneRatio_dir) * 0.8,
    y = Inf,
    label = "Re-activated pathways",
    hjust = 1,
    vjust = 2,
    fontface = "bold",
    size = 2,
    color = "#C23B5B"
  ) +

  annotate(
    "text",
    x = min(df_plot$GeneRatio_dir) * 0.8,
    y = Inf,
    label = "Suppressed disease pathways",
    hjust = 0,
    vjust = 2,
    fontface = "bold",
    size = 2,
    color = "#4C6A92"
  ) +

  scale_color_manual(
    values = c(
      "Re-activated pathways" = "#C23B5B",
      "Suppressed disease pathways" = "#4C6A92"
    )
  ) +

  scale_x_continuous(
    labels = abs,
    expand = expansion(mult = c(0.1, 0.1))
  ) +

  theme_bw(base_size = 10) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.y = element_blank(),
    legend.position = "right",
    plot.title = element_text(face = "bold", hjust = 0.5)
  ) +

  labs(
    x = "Gene ratio",
    title = "Treatment-induced pathway reprogramming"
  )

p
ggsave("ORA_GO.tiff", plot = p, height = 6, width = 9, dpi = 300)
ggsave("ORA_GO.pdf", plot = p, height = 6, width = 9, dpi = 300)
# 常规ORA_GO----
enrichGO_ALL <- enrichGO(
  gene = gene_diff, #我们上面定义了
  OrgDb = org.Mm.eg.db, #org.Mm.eg.db
  keyType = "ENTREZID",
  ont = "ALL", #富集的GO类型
  pAdjustMethod = "BH", #这个不用管，一般都用的BH
  minGSSize = 5,
  pvalueCutoff = 0.3, #P值可以取0.05
  qvalueCutoff = 0.5,
  readable = TRUE #TURE表示以基因名显示
)
# dim(enrichGO_ALL[enrichGO_ALL$ONTOLOGY=='BP',])
# dim(enrichGO_ALL[enrichGO_ALL$ONTOLOGY=='CC',])
# dim(enrichGO_ALL[enrichGO_ALL$ONTOLOGY=='MF',])
dim(enrichGO_ALL)

# 去除GO富集term中高度相似的冗余
go.filter <- clusterProfiler::simplify(
  enrichGO_ALL,
  cutoff = 0.6,
  by = "p.adjust",
  select_fun = min
)
dim(go.filter)
go.filter_res <- go.filter@result

writexl::write_xlsx(
  go.filter_res,
  "EnrichGO.filter20260407.xlsx",
  format_headers = T,
  col_names = T
)

barplot(go.filter, drop = TRUE, showCategory = 6, split = "ONTOLOGY") +
  facet_grid(ONTOLOGY ~ ., scale = 'free')
# go.filter_res <- mutate(go.filter_res, RichFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))#添加RichFactor列

#分别提取BP,CC,MF数据
result_BP <- go.filter_res %>% filter(ONTOLOGY == 'BP')
result_CC <- go.filter_res %>% filter(ONTOLOGY == 'CC')
result_MF <- go.filter_res %>% filter(ONTOLOGY == 'MF')
#取前10行
BP <- result_BP[1:10, ]
CC <- result_CC[1:5, ]
MF <- result_MF[1:5, ]
all <- rbind(BP, CC, MF)


##开始绘制GO柱状图
# 拆分分数形式的字符串，计算分子除以分母，sapply函数的特点是一次性对一堆数据执行某个函数2，并且返回值为向量或矩阵
all$GeneRatio <- sapply(strsplit(all$GeneRatio, "/"), function(x) {
  as.numeric(x[1]) / as.numeric(x[2])
})
# 横着的柱状图
if (T) {
  # all <- read_xlsx("EnrichGO.filter.xlsx", sheet = "Sheet2")
  color <- c("#66C3A5", "#8DA1CB", "#FD8D62") # 定义ONTOLOGY对应的颜色
  pic <- ggplot(
    go.filter_res[1:15, ],
    # all,
    aes(x = RichFactor, y = reorder(Description, RichFactor))
  ) + #横纵轴取值
    geom_point(
      aes(size = Count, fill = -log10(pvalue)),
      color = "black",
      shape = 21
    ) + #柱状图的宽度，可以自己设置
    scale_size(range = c(1, 5)) +
    # scale_fill_manual(values = color) + ###颜色
    scale_fill_gradient(low = "lightblue", high = "tomato") +
    # facet_grid(ONTOLOGY ~ ., scale = 'free_y', space = 'free_y') +
    labs(
      title = "The Top 15 Enriched GO Terms",
      # x = bquote(~-Log[10]~italic("pvalue")),
      x = "RichFactor",
      y = "GO term"
    ) + #离散型用col
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(linewidth = 0.35),
      panel.grid.major = element_line(
        color = "gray",
        linewidth = 0.35,
        linetype = "dashed"
      ),
      plot.title = element_text(size = 10, hjust = 0.5, face = "bold"),
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 10),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_text(size = 10, face = "bold"),
      axis.title.y = element_blank(),
      axis.text = element_text(size = 10, colour = "grey0"),
      strip.background = element_rect(fill = "white", linewidth = 0.35),
      strip.text = element_text(size = 10, colour = "grey0")
    ) #angle是坐标轴字体倾斜的角度，可以自己设置
  pic

  ggsave("ORA_GO0407.png", plot = pic, height = 5, width = 8.5, dpi = 300)
  ggsave("ORA_GO0407.pdf", plot = pic, height = 5, width = 8.5)
}


# KEGG/GO结果解读：
# ID:通路ID号
# Description:通路功能描述
# GeneRatio:差异基因中富集到该通路的基因数/差异基因总数
# BgRatio:背景基因中富集到该通路的基因数/背景基因总数
# pvalue:超几何分布检验p值
# p.adjust:矫正后的p值，矫正方法默认为BH（Benjamini & Hochberg）
# 可通过base::p.adjust(pvalue,method = 'BH') 获得
# qvalue:使用0.05的lambda值和bootstrp方法评估真实零假设概率，可通过qvalue::qvalue(pvalue,lambda=0.05,pi0.method='bootstrap') 获得
# geneID:富集到该通路的基因Symbol
# Count:富集到该通路的差异基因数
# 可自行计算富集因子（Enrichment Factor）,Enrichment Factor=GeneRatio/BgRatio。
# CC/BP/MF分类别
ego_CC <- enrichGO(
  gene = gene_diff,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pAdjustMethod = "BH",
  minGSSize = 1,
  pvalueCutoff = 0.01,
  qvalueCutoff = 0.05,
  readable = TRUE
)

ego_BP <- enrichGO(
  gene = gene_diff,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  minGSSize = 1,
  pvalueCutoff = 0.01,
  qvalueCutoff = 0.05,
  readable = TRUE
)

ego_MF <- enrichGO(
  gene = gene_diff,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  minGSSize = 1,
  pvalueCutoff = 0.01,
  qvalueCutoff = 0.05,
  readable = TRUE
)
# 有向无环图
plotGOgraph(go.filter)

library(enrichplot)
dotplot(go.filter, showCategory = 30)
# 通路间相似----
emapplot(
  pairwise_termsim(go.filter),
  showCategory = 10,
  # color = "RichFactor",
  size_category = 1,
  min_edge = 0.2,
  color_edge = "grey",
  size_edge = 0.5,
  node_label = "category",
  pie = "equal",
  group = FALSE,
  group_style = "ggforce",
  label_group_style = "shawdowtext",
  label_format = 30,
  clusterFunction = stats::kmeans,
  nWords = 4,
  nCluster = NULL
) # 需要先计算 pairwise similarity

cnetplot(
  go.filter,
  foldchange = geneList,
  circular = T,
  color.params = list(edge = TRUE),
  showCategory = 10
) # 画基因-通路网络

# EnrichKEGG####
options(timeout = 300)
# ----------------------------
# 1) KEGG ORA
# ----------------------------
kegg_up <- enrichKEGG(
  gene = DEG_sub[DEG_sub$class %in% "Reversal_down_to_up", 3],
  organism = "mmu", # mouse; human = "hsa"
  keyType = "kegg", # 对 ENTREZID，"kegg" 最稳
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.1
)

kegg_down <- enrichKEGG(
  gene = DEG_sub[DEG_sub$class %in% "Reversal_up_to_down", 3],
  organism = "mmu",
  keyType = "kegg",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.1
)

df_up <- as.data.frame(kegg_up) %>% mutate(Direction = "Reversed_UP")
df_down <- as.data.frame(kegg_down) %>% mutate(Direction = "Reversed_DOWN")

df_all <- bind_rows(df_up, df_down)
write.table(
  df_all,
  file = "KEGG_reversal_enrichment.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
# ----------------------------
# 2) 组装左右分区图数据
# ----------------------------
df_plot <- df_all %>%
  mutate(
    Direction = recode(
      Direction,
      "Reversed_UP" = "Re-activated pathways",
      "Reversed_DOWN" = "Suppressed disease pathways"
    ),

    GeneRatio_num = as.numeric(sub("/.*", "", GeneRatio)) /
      as.numeric(sub(".*/", "", GeneRatio)),

    GeneRatio_dir = ifelse(
      Direction == "Suppressed disease pathways",
      -GeneRatio_num,
      GeneRatio_num
    )
  ) %>%
  group_by(Direction) %>%
  arrange(p.adjust) %>%
  slice_head(n = 15) %>%
  ungroup()

# 防止某一侧没有富集结果导致 max/min 报错
if (nrow(df_plot) == 0) {
  stop("No KEGG terms enriched. Check gene IDs / cutoffs / organism.")
}

# ----------------------------
# 3) 绘图（左右机制区块）
# ----------------------------
p <- ggplot(
  df_plot,
  aes(
    x = GeneRatio_dir,
    y = reorder(Description, GeneRatio_dir),
    color = Direction,
    size = Count
  )
) +
  geom_point(alpha = 0.9) +
  geom_vline(
    xintercept = 0,
    linetype = "solid",
    linewidth = 0.5,
    color = "grey30"
  ) +

  annotate(
    "text",
    x = max(df_plot$GeneRatio_dir, na.rm = TRUE) * 0.8,
    y = Inf,
    label = "Re-activated pathways",
    hjust = 1,
    vjust = 2,
    fontface = "bold",
    size = 2.6,
    color = "#C23B5B"
  ) +

  annotate(
    "text",
    x = min(df_plot$GeneRatio_dir, na.rm = TRUE) * 0.8,
    y = Inf,
    label = "Suppressed disease pathways",
    hjust = 0,
    vjust = 2,
    fontface = "bold",
    size = 2.6,
    color = "#4C6A92"
  ) +

  scale_color_manual(
    values = c(
      "Re-activated pathways" = "#C23B5B",
      "Suppressed disease pathways" = "#4C6A92"
    )
  ) +
  scale_x_continuous(labels = abs, expand = expansion(mult = c(0.1, 0.1))) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.y = element_blank(),
    legend.position = "right",
    plot.title = element_text(face = "bold", hjust = 0.5)
  ) +
  labs(
    x = "Gene ratio",
    title = "Treatment-induced pathway reprogramming (KEGG)"
  )

p

ggsave("ORA_KEGG.tiff", plot = p, height = 6, width = 9, dpi = 300)
ggsave("ORA_KEGG.pdf", plot = p, height = 6, width = 9, dpi = 300)
# 常规ORA_KEGG----
rich_kk <- enrichKEGG(
  gene = gene_diff,
  organism = "mmu", # human = "hsa"; mouse = "mmu"
  keyType = "kegg", #kEGG数据库
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.1
)
rich_kk_res <- setReadable(rich_kk, 'org.Mm.eg.db', 'ENTREZID')
rich_kk_res <- rich_kk_res@result #保存结果！
writexl::write_xlsx(
  rich_kk_res,
  "EnrichKEGG20260407.xlsx",
  format_headers = T,
  col_names = T
)
# # 自定义排序
# rownames(rich_kk_res) <- 1:nrow(rich_kk_res)#行名设置为了从 1 到行数的整数
# rich_kk_res$description <- factor(rev(as.integer(rownames(rich_kk_res))),
#                                   labels = rev(sub("(.+)-.*", "\\1",
#                                                    rich_kk_res$Description)))

dotplot(rich_kk)
# KEGG, Dotplot 自定义气泡图
# library(tidyverse)
# # 删除不要的命名部分
# rich_kk_res$Description <- sub(" - Mus musculus \\(house mouse\\)$", "", rich_kk_res$Description)
# rich_kk_res$GeneRatio <- sapply(strsplit(rich_kk_res$GeneRatio, "/"),
#                                 function(x) as.numeric(x[1]) / as.numeric(x[2]))

# rich_kk_res <- mutate(rich_kk_res, RichFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))#添加RichFactor列
data <- read_xlsx("EnrichKEGG20260407.xlsx", sheet = "Sheet2")
library(ggsankey)
library(ggplot2)
library(cols4all)
library(cowplot)
data <- KEGG_df[1:20, ]
# 桑基图----
# 分解 geneID 为长格式，准备桑基图数据
sankey_data <- data %>%
  dplyr::select(Description, geneID) %>%
  tidyr::separate_rows(geneID, sep = "/") %>%
  mutate(source = Description, target = geneID, x = "Pathway", next_x = "Gene")

sankey_df <- sankey_data %>% make_long(target, Description)
#指定绘图顺序（转换为因子）：
sankey_df$node <- factor(
  sankey_df$node,
  levels = c(
    sankey_data$source %>% unique() %>% rev(),
    sankey_data$target %>% unique() %>% rev()
  )
)

#自定义配色
# install.packages(c("kableExtra", "colorblindcheck"))
# c4a_gui()
mycol <- c4a('rainbow_wh_rd', 63)

# 绘制桑基图----
p_sankey <- ggplot(
  sankey_df,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    fill = node,
    label = node
  )
) +
  labs(title = "KEGG Pathway to Core Genes") +
  geom_sankey(flow.alpha = 0.5, width = 0.1, flow.color = "transparent") +
  geom_sankey_text(size = 2.5, color = "black") +
  scale_fill_manual(values = mycol) +
  theme_void() +
  theme(
    plot.title = element_text(size = 8, hjust = 0.5),
    legend.position = "none"
  )
p5 <- p_sankey + theme(plot.margin = unit(c(0, 8, 0, 0), units = "cm"))
p5

if (T) {
  pic <- ggplot(
    data,
    aes(x = RichFactor, y = fct_reorder(Description, RichFactor))
  ) + #横纵轴取值
    geom_point(
      aes(size = Count, fill = -log10(p.adjust)),
      color = "black",
      shape = 21
    ) + #柱状图的宽度，可以自己设置
    # scale_fill_manual(values = color) + ###颜色
    scale_fill_gradient(low = "lightblue", high = "tomato") +
    # coord_flip() + ##这一步是让柱状图横过来，不加的话柱状图是竖着的
    # ylab("KEGG term") +
    xlab("RichFactor") +
    labs(title = "The Most Enriched KEGG Terms") +
    # facet_grid(rows = vars(subcategory),scales = 'free_y',space = 'free_y') +
    theme_bw() +
    theme(
      panel.background = element_blank(),
      panel.grid = element_blank(),
      panel.border = element_rect(linewidth = 0.35),
      panel.grid.major = element_line(
        color = "gray",
        linewidth = 0.35,
        linetype = "dashed"
      ),
      plot.title = element_text(size = 8, hjust = 0.5),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 8),
      legend.background = element_rect(fill = 'transparent'),
      text = element_text(family = "sans", size = 12),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.title.x = element_text(size = 8),
      axis.title.y = element_blank(),
      axis.text.x = element_text(size = 8, colour = "grey0"),
      axis.text.y = element_blank()
    ) #angle是坐标轴字体倾斜的角度，可以自己设置
  pic
}
# ggsave("KEGG_category.tiff", plot = pic, height = 10, width = 8,dpi = 300)
# ggsave("KEGG_category.pdf", plot = pic, height = 10, width = 8,dpi = 300)

ggdraw() +
  draw_plot(p5) + #主图
  draw_plot(pic, scale = 0.45, x = 0.4, y = -0.36, width = 0.82, height = 1.65) #嵌入图
ggsave("enrichkegg_sankey.tiff", height = 5, width = 8, dpi = 300)
ggsave("enrichkegg_sankey.pdf", height = 5, width = 8, dpi = 300)

if (T) {
  EnrichKEGG <- read_xlsx("EnrichKEGG20260407.xlsx", sheet = "Sheet2")
  EnrichKEGG <- rich_kk_res[1:15, ]
  pic <- ggplot(
    EnrichKEGG[1:15, ],
    aes(x = RichFactor, y = fct_reorder(Description, RichFactor))
  ) + #横纵轴取值
    geom_point(
      aes(size = Count, fill = -log10(pvalue)),
      color = "black",
      shape = 21
    ) + #柱状图的宽度，可以自己设置
    # scale_fill_manual(values = color) + ###颜色
    scale_fill_gradient(low = "lightblue", high = "tomato") +
    # coord_flip() + ##这一步是让柱状图横过来，不加的话柱状图是竖着的
    labs(
      title = "The Top 15 Enriched KEGG Terms",
      x = "RichFator",
      y = "KEGG term"
    ) + #离散型用col
    # facet_grid(rows = vars(subcategory),scales = 'free_y',space = 'free_y') +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(linewidth = 0.35),
      panel.grid.major = element_line(
        color = "gray",
        linewidth = 0.35,
        linetype = "dashed"
      ),
      plot.title = element_text(size = 10, hjust = 0.5, face = "bold"),
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 10),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_text(size = 10, face = "bold"),
      axis.title.y = element_blank(),
      axis.text = element_text(size = 10, colour = "grey0"),
      strip.background = element_rect(fill = "white", linewidth = 0.35),
      strip.text = element_text(size = 10, colour = "grey0")
    ) #angle是坐标轴字体倾斜的角度，可以自己设置
  pic
  ggsave(
    "KEGG_category_dot.tiff",
    plot = pic,
    height = 5,
    width = 5,
    dpi = 300
  )
  ggsave(
    "KEGG_category_dot.pdf",
    plot = pic,
    height = 5,
    width = 5,
    dpi = 300
  )
}
dev.off()

# 分亚组----
pic <- ggplot(
  EnrichKEGG[1:15, ],
  aes(
    x = -log10(pvalue),
    y = fct_reorder(Description, -log10(pvalue)),
    fill = subcategory
  )
) +
  geom_bar(stat = "identity", width = 0.8) + #柱状图的宽度，可以自己设置
  scale_fill_manual(
    values = c("#FF6347", "#B3DE69", "#E6AB02", "#80B1D3", "#BEBADA", "skyblue")
  ) +
  # facet_grid(rows = vars(category),scales = 'free_y',space = 'free_y') +
  # ylab("KEGG term") +
  # xlab("RichFactor") +
  labs(
    title = "The Most Enriched KEGG Terms",
    x = bquote(~ -Log[10] ~ italic("P-value")),
    y = "KEGG term",
    fill = "Subcategory"
  ) + #离散型用col
  geom_text(aes(label = GeneRatio), size = 3) +
  # geom_hline(yintercept = -log10(as.numeric(0.05)),color = 'grey',size = 0.35,lty = 'dashed') + #添加虚线
  geom_vline(
    xintercept = -log10(as.numeric(0.3)),
    color = 'grey',
    linewidth = 0.35,
    lty = 'dashed'
  ) +
  # scale_x_continuous(expand = c(0,0),breaks = seq(0,0.2,5), limits = c(0,0.2,5)) +
  # scale_y_discrete(labels = function(dat) str_wrap(rich_kk_res[1:30,],width = 25)) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(linewidth = 0.35),
    # panel.grid.major = element_line(color = "gray", linewidth = 0.35, linetype = "dashed"),
    plot.title = element_text(size = 12, hjust = 0.5),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.background = element_rect(fill = 'transparent'),
    # text = element_text(family = "sans", size = 12),
    axis.line = element_blank(),
    axis.ticks = element_line(linewidth = 0.35, colour = "grey0"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.title.y = element_blank(),
    axis.text = element_text(size = 12, colour = "grey0")
  )
pic
ggsave("KEGG_category.tiff", plot = pic, height = 5, width = 10, dpi = 300)
ggsave("KEGG_category.pdf", plot = pic, height = 5, width = 10, dpi = 300)
# 映射通路----
###设置工作目录到想要的地方
# dir.create("C:/wj/RNASeq/pathwayview_out")
setwd("C:/wj/RNASeq/pathwayview_out")

select_pathway <- c(
  "mmu04020",
  "mmu04070",
  "mmu04151",
  "mmu04072",
  "mmu04514",
  "mmu04630",
  "mmu04657",
  "mmu04613",
  "mmu05418"
) #选择所需通路的ID号
pathview(
  gene.data = geneList,
  pathway.id = select_pathway,
  out.suffix = "map",
  species = 'mmu', # 人类hsa 小鼠mmu
  kegg.native = T, #TRUE输出完整pathway的png文件，F输出基因列表的pdf文件
  new.signature = F, #pdf是否显示pathway标注
  limit = list(gene = 2.5, cpd = 1)
)
# 通路间相似----
emapplot(
  pairwise_termsim(rich_kk),
  showCategory = 10,
  # color = "RichFactor",
  size_category = 1,
  min_edge = 0.2,
  color_edge = "grey",
  size_edge = 0.5,
  node_label = "category",
  pie = "equal",
  group = FALSE,
  group_style = "ggforce",
  label_group_style = "shawdowtext",
  label_format = 30,
  clusterFunction = stats::kmeans,
  nWords = 4,
  nCluster = NULL
) # 需要先计算 pairwise similarity


# GSEA-GO (hsa)----

gse_fun <- clusterProfiler::gseGO
is.function(gse_fun)

## ---------- 1) gseGO ----------
gseGO <- gseGO(
  geneList = geneList,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "ALL",
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  verbose = FALSE
)

## 可读化 + 导出
gseGO <- setReadable(gseGO, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
gseGO_res <- gseGO@result %>% arrange(desc(enrichmentScore))
# write.csv(gseGO_res, "gseGO.csv", row.names = FALSE)
writexl::write_xlsx(
  gseGO_res,
  "gseGO0407.xlsx",
  format_headers = T,
  col_names = T
)
## ---------- 2) dotplot（标准版） ----------
p_dot <- dotplot(gseGO, color = "p.adjust", showCategory = 10)
ggsave("Dotplot_GSEA-GO_top10.pdf", p_dot, width = 7, height = 5)
ggsave("Dotplot_GSEA-GO_top10.tiff", p_dot, width = 7, height = 5, dpi = 300)

## ---------- 2b) dotplot（可选：按 NES 分 Up/Down） ----------
gseGO@result$.sign <- ifelse(gseGO@result$NES > 0, "Up", "Down")

p_dot_split <- dotplot(
  gseGO,
  color = "p.adjust",
  showCategory = 10,
  split = ".sign"
) +
  facet_grid(. ~ .sign)

ggsave("Dotplot_GSEA-GO_top10_split.pdf", p_dot_split, width = 9, height = 5)
ggsave(
  "Dotplot_GSEA-GO_top10_split.tiff",
  p_dot_split,
  width = 9,
  height = 5,
  dpi = 300
)

## ---------- 3) 自定义气泡图（保持你风格：x=-log10(padj), size=setSize, fill=NES） ----------
Dotplot_GSEA_GO <- function(df, title = "") {
  df <- df %>%
    mutate(Description = Hmisc::capitalize(Description)) %>%
    arrange(p.adjust, desc(abs(NES))) %>% # 先显著，再看效应
    mutate(Description = fct_rev(fct_inorder(Description)))

  ggplot(df, aes(x = -log10(p.adjust), y = Description)) +
    geom_point(
      aes(size = setSize, fill = NES),
      shape = 21,
      color = "black",
      stroke = 0.25
    ) +
    scale_fill_gradientn(colours = c("#4169E1", "#FF6347"), name = "NES") +
    scale_size_continuous(name = "setSize") +
    labs(x = "-Log10(p.adjust)", y = NULL, title = title) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(linewidth = 0.35),
      panel.grid.major = element_line(
        color = "gray",
        linewidth = 0.35,
        linetype = "dashed"
      ),
      plot.title = element_text(size = 10, hjust = 0.5),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 8),
      legend.background = element_rect(fill = "transparent"),
      text = element_text(family = "sans", size = 10),
      axis.line = element_blank(),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 8, colour = "grey0")
    )
}

p_df <- gseGO_res %>% slice_head(n = 20)
p_custom <- Dotplot_GSEA_GO(p_df, title = "GSEA-GO Enrich (Top 20)")

ggsave("Dotplot_GSEA-GO_top20_NES.pdf", p_custom, width = 6, height = 5)
ggsave(
  "Dotplot_GSEA-GO_top20_NES.tiff",
  p_custom,
  width = 6,
  height = 5,
  dpi = 300
)

## ---------- 4) 替代 plotGOgraph：用 ridgeplot（适配 gseGOResult，稳） ----------
p_ridge <- ridgeplot(gseGO, showCategory = 15)
ggsave("GSEA-GO_ridgeplot_top15.pdf", p_ridge, width = 8, height = 6)
ggsave(
  "GSEA-GO_ridgeplot_top15.tiff",
  p_ridge,
  width = 8,
  height = 6,
  dpi = 300
)

## ---------- 5) 基因-通路网络图（cnetplot：必须传 gseGO 对象，不要传 data.frame） ----------
p_cnet <- cnetplot(
  gseGO,
  foldChange = geneList,
  circular = TRUE,
  showCategory = 10
)
ggsave("GSEA-GO_cnet_circle.pdf", p_cnet, width = 13, height = 9)
ggsave("GSEA-GO_cnet_circle.tiff", p_cnet, width = 13, height = 9, dpi = 300)

## 6) GSEA 曲线图,仅曲线部分
geneSetIDs <- c(
  "GO:0097398",
  "GO:1990266",
  "GO:0097530",
  "GO:0070498",
  "GO:1902850",
  "GO:0030866",
  "GO:0032956"
)
safe_name <- function(x) gsub('[:/\\\\*?"<>| ]+', "_", x)

for (pid in geneSetIDs) {
  i <- match(pid, gseGO@result$ID)
  if (is.na(i)) {
    warning("Not found: ", pid)
    next
  }

  p <- gseaplot2(
    gseGO,
    pid,
    title = gseGO@result$Description[i],
    subplots = 1,
    ES_geom = "line",
    color = "#E64B35",
    base_size = 8
  ) +
    geom_hline(
      yintercept = 0,
      color = "grey70",
      linewidth = 0.35,
      linetype = 2
    ) +
    annotate(
      "label",
      x = Inf,
      y = Inf,
      label = sprintf(
        "NES = %.3f\np = %.3g",
        gseGO@result$NES[i],
        gseGO@result$pvalue[i]
      ),
      hjust = 1.05,
      vjust = 1.15,
      size = 3.5,
      fill = "white"
    ) +
    # theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.35),
      panel.border = element_rect(linewidth = 0.4),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 8),
      legend.position = "none"
    )

  base <- sprintf("GSEA_%s_onepanel", safe_name(pid))
  ggsave(paste0(base, ".pdf"), p, width = 2, height = 1.5)
  ggsave(paste0(base, ".png"), p, width = 2, height = 1.5, dpi = 300)
}
# ggplot版本----
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(dplyr)
  library(purrr)
})

geneSetIDs <- c("GO:1990266", "GO:0097530", "GO:0005881", "GO:0009612")
geneSetIDs <- c("GO:2000561", "GO:0009612")

GSEAoutdir <- "GSEA_GO"
if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE)
}
name <- "GSEAGO1"
if (T) {
  ## ====== 1. 提取结果并排序 ======
  res <- as.data.frame(gseGO_res)

  res_sub <- res %>%
    filter(ID %in% geneSetIDs) %>%
    arrange(desc(NES))

  ## ====== 2. 构建 label（只做一次） ======
  label_map <- res_sub %>%
    transmute(
      Term = Description,
      label = sprintf("%s\nNES=%.2f, p=%.3g", Description, NES, pvalue)
    ) %>%
    tibble::deframe() # Term -> label

  ## ====== 3. 提取 GSEA 曲线数据 ======
  plot_df <- map_dfr(res_sub$ID, function(pid) {
    i <- match(pid, res$ID)
    if (is.na(i)) {
      return(NULL)
    }

    df <- enrichplot:::gsInfo(gseGO, geneSetID = pid)
    df$Term <- res$Description[i]
    df
  })

  ## ====== 4. 固定顺序（关键） ======
  plot_df$Term <- factor(plot_df$Term, levels = res_sub$Description)

  ## ====== 5. hit 条 ======
  hit_df <- plot_df %>%
    filter(position == 1) %>%
    group_by(Term) %>%
    mutate(
      group_id = as.numeric(Term),
      ymin = -0.25 - group_id * 0.035,
      ymax = ymin + 0.03
    ) %>%
    ungroup()

  ## ====== 6. leading edge ======
  lead_df <- plot_df %>%
    group_by(Term) %>%
    slice_max(order_by = abs(runningScore), n = 1) %>%
    ungroup()

  ## ====== 7. 配色（严格对应Term） ======
  library(RColorBrewer)

  cols <- setNames(
    brewer.pal(nlevels(plot_df$Term), "Set2"),
    levels(plot_df$Term)
  )
  # 对比度更强
  cols <- scales::hue_pal()(nlevels(plot_df$Term))
  ## ====== 主图 ======
  p <- ggplot(plot_df, aes(x = x, y = runningScore, color = Term)) +
    # geom_line(linewidth = 0.1) +
    geom_step(direction = "hv", linewidth = 0.1) +
    geom_point(
      data = lead_df,
      aes(x = x, y = runningScore, color = Term),
      inherit.aes = FALSE,
      size = 1,
      show.legend = FALSE
    ) +

    geom_segment(
      data = hit_df,
      aes(x = x, xend = x, y = ymin, yend = ymax, color = Term),
      linewidth = 0.1,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +

    geom_hline(
      yintercept = 0,
      linetype = 2,
      color = "grey70",
      linewidth = 0.35
    ) +
    theme(
      panel.background = element_rect(
        fill = "white",
        colour = "grey",
        linewidth = 0.35
      ),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      panel.border = element_rect(linewidth = 0.35),
      legend.title = element_blank(),
      legend.text = element_text(size = 8),
      legend.key.height = unit(0.6, "cm"),
      legend.key = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title = element_text(size = 8, face = "bold"),
      axis.text = element_text(size = 8)
      # plot.margin = margin(5.5, 30, 5.5, 5.5)
    ) +

    scale_color_manual(
      values = cols,
      breaks = names(label_map),
      labels = unname(label_map)
    ) +

    coord_cartesian(
      ylim = c(min(hit_df$ymin) - 0.02, max(plot_df$runningScore) * 1.05),
      clip = "off"
    ) +
    scale_x_continuous(expand = c(0, 0)) +
    labs(
      x = "Rank in Ordered Dataset",
      y = "Running Enrichment Score"
    )

  p

  library(cowplot)

  # 主图去掉 legend
  p_main <- p + theme(legend.position = "none")

  # 提取 legend
  legend <- get_legend(p)

  # 拼图（控制比例）
  final_plot <- cowplot::plot_grid(
    p_main,
    legend,
    ncol = 2,
    rel_widths = c(0.35, 0.35) # 左边固定，右边自适应
  )

  final_plot

  ggsave(
    paste0(file.path(outdir, name), ".pdf"),
    final_plot,
    width = 5,
    height = 2,
    device = cairo_pdf
  )
  ggsave(
    paste0(file.path(outdir, name), ".png"),
    final_plot,
    width = 5,
    height = 2,
    dpi = 300
  )
}

# GSEA-KEGG (hsa)----
gseKK <- gseKEGG(
  geneList = geneList,
  organism = "mmu",
  pAdjustMethod = "BH",
  minGSSize = 5,
  maxGSSize = 500,
  pvalueCutoff = 0.6, # GSEA通常先放宽，后面看padj/NES筛
  verbose = FALSE
)

## 2) 可读化 + 导出结果
gseKK <- setReadable(gseKK, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
gseKK_res <- gseKK@result %>% arrange(desc(enrichmentScore))
# write.csv(gseKK_res, "gseKEGG_hsa.csv", row.names = FALSE)
write.table(
  gseKK_res,
  file = file.path(out_dir, "gseKK_res.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
# ggplot版本----
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(dplyr)
  library(purrr)
})

geneSetIDs <- c("mmu04390", "mmu04020", "mmu04070") # 按需改
GSEAoutdir <- "GSEA_KEGG"
if (!dir.exists(outdir)) {
  dir.create(outdir, recursive = TRUE)
}
name <- "GSEAKEGG2"
if (T) {
  ## ====== 1. 提取结果并排序 ======
  res <- as.data.frame(gseKK_res)

  res_sub <- res %>%
    filter(ID %in% geneSetIDs) %>%
    arrange(desc(NES))

  ## ====== 2. 构建 label（只做一次） ======
  label_map <- res_sub %>%
    transmute(
      Term = Description,
      label = sprintf("%s\nNES=%.2f, p=%.3g", Description, NES, pvalue)
    ) %>%
    tibble::deframe() # Term -> label

  ## ====== 3. 提取 GSEA 曲线数据 ======
  plot_df <- map_dfr(res_sub$ID, function(pid) {
    i <- match(pid, res$ID)
    if (is.na(i)) {
      return(NULL)
    }

    df <- enrichplot:::gsInfo(gseKK, geneSetID = pid)
    df$Term <- res$Description[i]
    df
  })

  ## ====== 4. 固定顺序（关键） ======
  plot_df$Term <- factor(plot_df$Term, levels = res_sub$Description)

  ## ====== 5. hit 条 ======
  hit_df <- plot_df %>%
    filter(position == 1) %>%
    group_by(Term) %>%
    mutate(
      group_id = as.numeric(Term),
      ymin = -0.5 - group_id * 0.035,
      ymax = ymin + 0.03
    ) %>%
    ungroup()

  ## ====== 6. leading edge ======
  lead_df <- plot_df %>%
    group_by(Term) %>%
    slice_max(order_by = abs(runningScore), n = 1) %>%
    ungroup()

  ## ====== 7. 配色（严格对应Term） ======
  library(RColorBrewer)

  cols <- setNames(
    brewer.pal(nlevels(plot_df$Term), "Set2"),
    levels(plot_df$Term)
  )
  # 对比度更强
  # cols <- scales::hue_pal()(nlevels(plot_df$Term))
  ## ====== 主图 ======
  p <- ggplot(plot_df, aes(x = x, y = runningScore, color = Term)) +
    # geom_line(linewidth = 0.1) +
    geom_step(direction = "hv", linewidth = 0.1) +
    geom_point(
      data = lead_df,
      aes(x = x, y = runningScore, color = Term),
      inherit.aes = FALSE,
      size = 1,
      show.legend = FALSE
    ) +

    geom_segment(
      data = hit_df,
      aes(x = x, xend = x, y = ymin, yend = ymax, color = Term),
      linewidth = 0.1,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +

    geom_hline(
      yintercept = 0,
      linetype = 2,
      color = "grey70",
      linewidth = 0.35
    ) +
    theme(
      panel.background = element_rect(
        fill = "white",
        colour = "grey",
        linewidth = 0.35
      ),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      panel.border = element_rect(linewidth = 0.35),
      legend.title = element_blank(),
      legend.text = element_text(size = 8),
      legend.key.height = unit(0.6, "cm"),
      legend.key = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.title = element_text(size = 8, face = "bold"),
      axis.text = element_text(size = 8)
      # plot.margin = margin(5.5, 30, 5.5, 5.5)
    ) +

    scale_color_manual(
      values = cols,
      breaks = names(label_map),
      labels = unname(label_map)
    ) +

    coord_cartesian(
      ylim = c(min(hit_df$ymin) - 0.02, max(plot_df$runningScore) * 1.05),
      clip = "off"
    ) +
    scale_x_continuous(expand = c(0, 0)) +
    labs(
      x = "Rank in Ordered Dataset",
      y = "Running Enrichment Score"
    )

  p

  library(cowplot)

  # 主图去掉 legend
  p_main <- p + theme(legend.position = "none")

  # 提取 legend
  legend <- get_legend(p)

  # 拼图（控制比例）
  final_plot <- cowplot::plot_grid(
    p_main,
    legend,
    ncol = 2,
    rel_widths = c(0.35, 0.35) # 左边固定，右边自适应
  )

  final_plot

  ggsave(
    paste0(file.path(GSEAoutdir, name), ".pdf"),
    final_plot,
    width = 5,
    height = 2,
    device = cairo_pdf
  )
  ggsave(
    paste0(file.path(GSEAoutdir, name), ".png"),
    final_plot,
    width = 5,
    height = 2,
    dpi = 300
  )
}
## 3) 选你要画的通路（人类要用 hsa****）
geneSetIDs <- c(
  "mmu04657",
  "mmu05310",
  "mmu04659",
  "mmu04392",
  "mmu04072",
  "mmu04668"
) # 按需改

## 4) GSEA 曲线图,仅曲线部分
# geneSetIDs <- c("hsa04216","hsa04074","hsa04115")

safe_name <- function(x) gsub('[:/\\\\*?"<>| ]+', "_", x)

for (pid in geneSetIDs) {
  i <- match(pid, gseKK@result$ID)
  if (is.na(i)) {
    warning("Not found: ", pid)
    next
  }

  p <- gseaplot2(
    gseKK,
    pid,
    title = gseKK@result$Description[i],
    subplots = 1,
    ES_geom = "line",
    color = "#E64B35",
    base_size = 12
  ) +
    geom_hline(
      yintercept = 0,
      color = "grey70",
      linewidth = 0.35,
      linetype = 2
    ) +
    annotate(
      "label",
      x = Inf,
      y = Inf,
      label = sprintf(
        "NES = %.3f\np = %.3g",
        gseKK@result$NES[i],
        gseKK@result$pvalue[i]
      ),
      hjust = 1.05,
      vjust = 1.15,
      size = 3.5,
      fill = "white"
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.35),
      panel.border = element_rect(linewidth = 0.4),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
      legend.position = "none"
    )

  base <- sprintf("GSEA_%s_onepanel", safe_name(pid))
  ggsave(paste0(base, ".pdf"), p, width = 5, height = 3.5)
  ggsave(paste0(base, ".png"), p, width = 5, height = 3.5, dpi = 300)
}

# 完整GSEA曲线
# 自动按通路数量生成颜色
cols <- colorspace::rainbow_hcl(length(geneSetIDs))

p <- gseaplot2(
  gseKK,
  geneSetIDs,
  title = "",
  base_size = 12,
  pvalue_table = F,
  rel_heights = c(1.5, 0.5, 1),
  color = cols,
  ES_geom = "line"
)

p[[1]] <- p[[1]] +
  # scale_color_viridis_d(labels = gseKK$Description)+ #颜色参数
  geom_hline(yintercept = 0, color = "grey75", linewidth = 0.35, linetype = 2)

# p[[2]] <- p[[2]] +
# 找到 ES 曲线图层并修改线宽
for (i in seq_along(p[[1]]$layers)) {
  if (inherits(p[[1]]$layers[[i]]$geom, "GeomLine")) {
    p[[1]]$layers[[i]]$aes_params$linewidth <- 0.35
  }
}
p[[3]] <- p[[3]] +
  geom_hline(
    yintercept = 0,
    color = "steelblue",
    linewidth = 0.35,
    linetype = 2
  ) +
  theme(legend.direction = "top", text = element_text(size = 12))
p

ggsave("GSEA_KEGG.pdf", p, width = 5, height = 3.5)
ggsave("GSEA_KEGG.tiff", p, width = 5, height = 3.5, dpi = 300)

## 5) heatplot
p_heat <- heatplot(
  gseKK,
  foldChange = geneList,
  showCategory = 5,
  label_format = 30
)
p_heat
ggsave("GSEA_KEGG_heatplot.pdf", p_heat, width = 8, height = 6)

## 6) pathview（人类 species = "hsa"，只跑一次即可）
for (pid in geneSetIDs) {
  message("Pathview: ", pid)
  pathview(
    gene.data = geneList,
    pathway.id = pid,
    species = "hsa",
    kegg.native = FALSE,
    limit = list(gene = max(abs(geneList), na.rm = TRUE), cpd = 1)
  )
}

## 7) dotplot（不 split，避免 .sign 字段不存在报错）
p_dot <- dotplot(gseKK, showCategory = 10, font.size = 8)
ggsave("GSEA_KEGG_dotplot.pdf", p_dot, width = 7, height = 5)

library(ggplot2)
library(forcats)

pic <- ggplot(
  data,
  aes(x = RichFactor, y = fct_reorder(Description, RichFactor))
) +
  geom_point(
    aes(size = Count, fill = -log10(p.adjust)),
    color = "black",
    shape = 21,
    stroke = 0.3
  ) +
  scale_fill_gradient(
    low = "lightblue",
    high = "tomato",
    name = "-log10(adj.P)"
  ) +
  scale_size_continuous(name = "Gene count") +
  labs(
    x = "Rich factor",
    title = "The Most Enriched KEGG Terms"
  ) +
  theme_bw() +
  theme(
    panel.background = element_blank(),
    panel.grid.major = element_line(
      color = "gray",
      linewidth = 0.35,
      linetype = "dashed"
    ),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(linewidth = 0.35),
    plot.title = element_text(size = 10, hjust = 0.5),
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    legend.background = element_rect(fill = "transparent"),
    text = element_text(family = "sans", size = 10),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.title.x = element_text(size = 9),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 8, colour = "grey0"),
    axis.text.y = element_text(size = 8)
  )

pic


#展示多条通路
library(ggplotify)
# GSEA,msigdbr，GO富集和clusterProfiler直接分析的GSEA_GO一致----
genesets_C5 <- clusterProfiler::read.gmt("c5.all.v2024.1.Hs.entrez.gmt")
msigdbr_species() #没更新
msigdbr_collections()
genesets_tft <- msigdbr::msigdbr(
  species = "Mus musculus",
  category = "M3",
  db_species = "MM"
) %>%
  dplyr::filter(trimws(gs_subcollection) == "GTRD") %>%
  dplyr::select(gs_name, entrez_gene)
genesets_KEGG <- msigdbr::msigdbr(
  species = "Mus musculus",
  category = "M2",
  db_species = "MM"
) %>%
  dplyr::filter(trimws(gs_subcollection) != "CGP") %>%
  dplyr::select(gs_name, entrez_gene)
gsea_obj <- GSEA(
  geneList,
  TERM2GENE = genesets_tft,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH"
)
# gsea_res[[gsea_res$ID[[1]]]]
tmp <- setReadable(gsea_obj, "org.Mm.eg.db", "ENTREZID")
gsea_res <- tmp@result %>% dplyr::arrange(pvalue)
head(gsea_res$Description, 3)
write.table(
  gsea_res,
  file = "msigdbr_KEGG_res.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
library(enrichplot)

gseaplot2(
  gsea_obj,
  geneSetID = gsea_res$ID[1:5],
  pvalue_table = TRUE
)

genesets_KEGG <- clusterProfiler::read.gmt("mh.all.v2023.2.Mm.entrez.gmt")
gsea_res <- GSEA(
  geneList,
  TERM2GENE = genesets_KEGG,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.8,
  pAdjustMethod = "BH"
)

tmp <- setReadable(gsea_res, "org.Mm.eg.db", "ENTREZID")
gsea_res <- tmp@result %>% dplyr::arrange(pvalue)
write.table(
  gsea_res,
  file = "msigdbr_KEGG_res.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
# 绘制GSEA 图
# 排序
# 绘图代码
geneSetIDs <- gsea_res$ID[5]
library(RColorBrewer)
if (T) {
  p <- gseaplot2(
    gsea_obj,
    gsea_res$ID[1:5],
    title = "",
    base_size = 8,
    pvalue_table = F,
    rel_heights = c(1.5, 0.5, 1),
    color = brewer.pal(6, "Set3"),
    ES_geom = "line"
  )
  # 添加水平线（yintercept=0），并自定义颜色和样式
  p[[1]] <- p[[1]] +
    geom_hline(
      yintercept = 0,
      color = "grey75",
      linewidth = 0.35,
      linetype = 2
    ) +
    theme(
      panel.grid = element_line(linewidth = 0.35, colour = "grey95"),
      axis.text = element_text(size = 8),
      text = element_text(size = 8)
    )
  # 找到 ES 曲线图层并修改线宽
  for (i in seq_along(p[[1]]$layers)) {
    if (inherits(p[[1]]$layers[[i]]$geom, "GeomLine")) {
      p[[1]]$layers[[i]]$aes_params$linewidth <- 0.35
    }
  }
  # 为第三个图层添加水平线
  p[[3]] <- p[[3]] +
    geom_hline(
      yintercept = 0,
      color = "steelblue",
      linewidth = 0.35,
      linetype = 2
    ) +
    theme(axis.text = element_text(size = 8), text = element_text(size = 8))
  # 为整个图表应用主题设置
  p[[1]] <- p[[1]] +
    theme(axis.text = element_text(size = 8), text = element_text(size = 8))

  # 打印图形
  p
}
ggsave("GSEAtft.pdf", width = 5, height = 4.5)
ggsave("GSEAtft.tiff", width = 5, height = 4.5)

## 3) 选你要画的通路（人类要用 hsa****）
geneSetIDs <- c("hsa04216") # 按需改

## 4) GSEA 曲线图,仅曲线部分
# geneSetIDs <- c("hsa04216","hsa04074","hsa04115")

safe_name <- function(x) gsub('[:/\\\\*?"<>| ]+', "_", x)

for (pid in geneSetIDs) {
  i <- match(pid, gseKK@result$ID)
  if (is.na(i)) {
    warning("Not found: ", pid)
    next
  }

  p <- gseaplot2(
    gseKK,
    pid,
    title = gseKK@result$Description[i],
    subplots = 1,
    ES_geom = "line",
    color = "#E64B35",
    base_size = 12
  ) +
    geom_hline(
      yintercept = 0,
      color = "grey70",
      linewidth = 0.35,
      linetype = 2
    ) +
    annotate(
      "label",
      x = Inf,
      y = Inf,
      label = sprintf(
        "NES = %.3f\np = %.3g",
        gseKK@result$NES[i],
        gseKK@result$pvalue[i]
      ),
      hjust = 1.05,
      vjust = 1.15,
      size = 3.5,
      label.size = 0.2,
      fill = "white"
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.35),
      panel.border = element_rect(linewidth = 0.4),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
      legend.position = "none"
    )

  base <- sprintf("GSEA_%s_onepanel", safe_name(pid))
  ggsave(paste0(base, ".pdf"), p, width = 5, height = 3.5)
  ggsave(paste0(base, ".png"), p, width = 5, height = 3.5, dpi = 300)
}
# 热图绘制
p3 <- heatplot(tmp, foldChange = geneList, showCategory = 6, label_format = 30)
#GSEA结果保存####
write.csv(gsea_res_order, file = "GSEA_results.csv", row.names = T) ####
sjPlot::tab_df(title = '', gsea_res_order[1:10, 2:8]) #使用三线表查看结果
gsea_res %>% filter(grepl("ING1", Description)) %>% pull(core_enrichment)

##查看与选择所需通路####
gsekk_res <- gesKK@result
i = 1
select_pathway <- gesKK@result$ID[1] #选择所需通路的ID号
pathview(
  gene.data = geneList,
  pathway.id = "mmu04657",
  out.suffix = "map",
  species = 'mmu', # 人类hsa 小鼠mmu
  kegg.native = T, # TRUE输出完整pathway的png文件，F输出基因列表的pdf文件
  new.signature = F, #pdf是否显示pathway标注
  limit = list(gene = 2.5, cpd = 1)
)
# 然后循环绘图####
###设置工作目录到想要的地方
dir.create("C:/WJ/Experiment Data-WJ/RNASeq/pathwayview_out")
setwd("C:/WJ/Experiment Data-WJ/RNASeq/pathwayview_out")

for (pathway.id in gesKK@result$ID[1:5]) {
  print(pathway.id)
  pathview(
    gene.data = geneList,
    pathway.id = pathway.id,
    species = "mmu",
    limit = list(gene = max(abs(geneList)), cpd = 1)
  )
  pathview(
    gene.data = geneList,
    pathway.id = pathway.id,
    species = 'mmu', # 人类hsa 小鼠mmu
    kegg.native = F, # TRUE为png，F为pdf
    new.signature = T, #pdf是否显示pathway标注
    limit = list(gene = max(abs(geneList)), cpd = 1) #图例color bar范围调整
  )
}


setwd("C:/WJ/Experiment Data-WJ/RNASeq")

## 基因概念网####
pdf(file = "基因概念网络gsekk.pdf", width = 13, height = 8)
geom_text_repel(max.overlaps = 50000, nudge_x = 1, nudge_y = 1)
cnetplot(
  gesKK1,
  foldchange = geneList,
  circular = TRUE,
  color.params = list(edge = TRUE),
  showCategory = 5
)
dev.off()
heatplot(gesKK1, foldChange = geneList)
