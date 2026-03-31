# =================================================================
# Integrated Pipeline: Hub Identification & Hotspot Comparison
# Steps: 1. Hub Identification -> 2. Hotspot Mapping -> 3. Comparison
# =================================================================

library(WGCNA)
library(dplyr)
library(tidyverse)
library(ggsci)
library(ggpubr)
library(patchwork)

# --- STEP 1: Identify Hub Genes within Target IC Modules ---
# 目标模块 ID 列表
target_ics <- c("21", "5", "6", "19")
power_val <- 6  # Power for weighted adjacency

# 建立一个函数来处理单个模块的 Hub 识别
process_ic_hubs <- function(target_ic) {
    message(paste("Processing Hubs for IC:", target_ic))
    
    # A. 提取该模块内通过 FDR 筛选的基因
    genes_in_ic <- IC_genes$Gene[IC_genes$IC == target_ic]
    col_name <- paste0("IC", target_ic)
    
    # B. 计算内部连接度 (Intra-modular Connectivity)
    datExpr_ic <- Expr3[, genes_in_ic]
    adj_ic <- abs(cor(datExpr_ic, use = "p"))^power_val
    connectivity <- rowSums(adj_ic) - 1
    
    # C. 整合 ICA 载荷值 (Loading Scores)
    hub_result <- data.frame(
        Gene = genes_in_ic,
        IC = paste0("IC", target_ic),
        Abs_Loading = abs(S[genes_in_ic, col_name]),
        Intra_Connectivity = connectivity[genes_in_ic],
        stringsAsFactors = FALSE
    )
    
    # D. 定义 Hubs (Top 10% 双高标准)
    load_cut <- quantile(hub_result$Abs_Loading, 0.90)
    conn_cut <- quantile(hub_result$Intra_Connectivity, 0.90)
    
    hub_result$Identity <- "Peripheral"
    hub_result$Identity[hub_result$Abs_Loading >= load_cut] <- "High_Loading"
    hub_result$Identity[hub_result$Intra_Connectivity >= conn_cut] <- "High_Conn"
    hub_result$Identity[hub_result$Abs_Loading >= load_cut & hub_result$Intra_Connectivity >= conn_cut] <- "Hub"
    
    # 保存单个模块结果
    write.csv(hub_result, paste0("IC", target_ic, "_Hub_Gene_Analysis.csv"), row.names = FALSE)
    return(hub_result)
}

# 循环运行所有目标模块并合并数据
combined_hubs <- map_df(target_ics, process_ic_hubs)


# --- STEP 2: Map Hotspot Data to Combined Hub Results ---
# 假设 hotspot_data 已经加载，如果没有，请取消下行注释
# hotspot_data <- read.table("hot5%_output_qtl.txt", header = FALSE, sep = "\t") 
# colnames(hotspot_data)[4] <- "Gene" 

# 标记哪些基因落在了 Hotspot 靶基因范围内
combined_hubs$Is_Hotspot <- combined_hubs$Gene %in% hotspot_data$Gene


# --- STEP 3: Cross-Module Advantage Comparison & Plotting ---
message("Generating Comparison Plots...")

# A. 统计图: 各模块被 Hotspot 命中的 Hub 基因数量
hub_stats <- combined_hubs %>%
    filter(Identity == "Hub") %>%
    group_by(IC) %>%
    summarise(Total = n(), Targeted = sum(Is_Hotspot))

p_hubs <- ggplot(hub_stats, aes(x = reorder(IC, -Targeted), y = Targeted, fill = IC)) +
    geom_bar(stat = "identity", width = 0.6) +
    scale_fill_npg() + 
    theme_pubr() +
    labs(title = "Hotspot-Targeted Hub Genes", x = "Module", y = "Count")

# B. 箱线图: Hub 基因连接度的分布一致性
p_conn <- ggplot(combined_hubs[combined_hubs$Identity == "Hub", ], 
                aes(x = IC, y = Intra_Connectivity, fill = IC)) +
    geom_violin(alpha = 0.5) + 
    geom_boxplot(width = 0.1, fill = "white") +
    scale_fill_npg() +
    theme_pubr() + 
    labs(title = "Hub Connectivity Distribution", x = "Module", y = "Connectivity (Kin)")

# 最终拼图、编号并保存
final_proof <- (p_hubs | p_conn) + plot_annotation(tag_levels = 'A')

ggsave("IC_Comparison_Proof.pdf", final_proof, width = 12, height = 6)
write.csv(combined_hubs, "All_Target_ICs_Integrated_Analysis.csv", row.names = FALSE)

message("Analysis Complete. Output: IC_Comparison_Proof.pdf and All_Target_ICs_Integrated_Analysis.csv")