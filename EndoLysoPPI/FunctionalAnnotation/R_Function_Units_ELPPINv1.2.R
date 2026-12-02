# set Confidence score filters on the edges

# Functional Unit identification in ELPPINv1.1
# Nodes were allocated into FUs based on their contribution to GO terms
# This is helpful when the network is still messy, meaning the complex and noisy structure will affect topological clustering
# grouping is performed on UMAP of binary matrix 


library("RCy3")
setwd("EndoLysoPPI/")
edge_table <- read.delim("ELPPINv1.1_edge_Reactome_STRING.txt")
node_table <- read.delim("ELPPINv1.1_node_GOCCBP_COMPART_DO_PanalAPP.txt")

# For a large network, load nodes and edges first then add attribute when needed
cytoscapePing()

nodes <- data.frame("id" = node_table$PrimaryGeneNames)
edges <- data.frame("source" = edge_table$GeneNameA,
                    "target" = edge_table$GeneNameB)
createNetworkFromDataFrames(nodes,
                            edges,
                            title = "ELPPINv1.1",
                            collection = "Collection")

###################################
### Load Edge Confidence Scores ###
###################################
edge_CS <- data.frame("name" = paste(edges$source, "(interacts with)", edges$target),
                      "Hscore" = edge_table$Hscore,
                      "Mscore" = edge_table$Mscore,
                      "Pscore" = edge_table$Pscore)


loadTableData(
        edge_CS,
        data.key.column = "name",
        table = "edge",
        table.key.column = "name"
)

## Cytoscape does not support nested filter setting. need to apply it manually
con1 <- edge_CS$Hscore >= 0.73
con2 <- edge_CS$Mscore == "high"
con3 <- edge_CS$Pscore >= 3
con <- (con1 + con2 + con3) >= 2
con[is.na(con)] <- FALSE   # NA (e.g. missing score) counts as not matching

cytoscapePing()
selectEdges(edge_CS$name[con], by.col = "name")

summary(edges$source == edges$target)

################################################
### Load Node GO contribution & Identify FUs ###
################################################

node_GO <- data.frame("id" = nodes$id,
                      node_table[,4:29])
loadTableData(
        node_GO,
        data.key.column = "id",
        table = "node",
        table.key.column = "id"
)

gomat <- as.matrix(node_GO[,-1])
gomat[is.na(gomat)] <- 0
sim <- tcrossprod(gomat)
library(proxy)
library(uwot)
coords <- umap(gomat)
node_GO_umap <- data.frame("id" = nodes$id,
                           "x" = coords[,1],
                           "y" = coords[,2]) 

# match to node table in Cytoscape using SUID for position set based on UMAP coords
nodes <- getTableColumns("node", columns = c("SUID", "name"))
pos <- merge(nodes, node_GO_umap, by.x = "name", by.y = "id")
pos$x <- pos$x * 100
pos$y <- pos$y* 100 * -1
cytoscapePing()
setNodePropertyBypass(node.names = pos$SUID,    # numeric SUIDs, not names
                      new.values = pos$x,
                      visual.property = "NODE_X_LOCATION",
                      bypass = TRUE)

setNodePropertyBypass(node.names = pos$SUID,
                      new.values = pos$y,
                      visual.property = "NODE_Y_LOCATION",
                      bypass = TRUE)

# 
# clearNodePropertyBypass(node.names = pos$name, visual.property = "NODE_X_LOCATION")
# clearNodePropertyBypass(node.names = pos$name, visual.property = "NODE_Y_LOCATION")

## after setting node location based on UMAP, we need to maually save groups from Cytoscape
# 11 groups generated from this approach
cytoscapePing()
groups <- listGroups()

info <- lapply(groups$groups, getGroupInfo)
library(pheatmap)

node2group <- do.call(rbind, lapply(info, function(g) {
        data.frame(group      = g$name,
                   group.SUID = g$group,
                   node.SUID  = g$nodes)
}))
# add node names
node.tbl <- getTableColumns("node", columns = "name")
node.tbl$node.SUID <- as.numeric(rownames(node.tbl))
node2group <- merge(node2group, node.tbl, by = "node.SUID")
# merge with GO matrix (key column "id")
merged <- merge(node2group, node_GO, by.x = "name", by.y = "id")

lvls <- unique(merged$group)
lvls <- lvls[order(as.numeric(gsub("\\D", "", lvls)))]
merged$group <- factor(merged$group, levels = lvls)
merged <- merged[order(merged$group, merged$name), ]
merged[is.na(merged)] <- 0

go.cols <- setdiff(colnames(node_GO), "id")
mat <- as.matrix(merged[, go.cols])
rownames(mat) <- make.unique(merged$name)   # unique in case a node is in 2 groups

anno.row <- data.frame(Group = merged$group, row.names = rownames(mat))

# gaps between groups
grp.order <- unique(merged$group)
gaps <- cumsum(table(factor(merged$group, levels = grp.order)))
gaps <- gaps[-length(gaps)]

pheatmap(mat,
         cluster_rows   = FALSE,
         cluster_cols   = FALSE,       # set TRUE to cluster GO terms only
         show_rownames  = FALSE,
         annotation_row = anno.row,
         gaps_row       = gaps,
         gaps_col = seq_len(ncol(mat) - 1),
         color          = c("gray90", "steelblue"),
         legend_breaks  = c(0, 1),
         border_color   = NA)

# update gene list and network
ELgenelist <- read.delim("EndoLysoPPI/EndoLysoPPI_genelist_v1.3.txt")
FUannot <- merged[,1:3]
ELgenelist <- merge(ELgenelist, FUannot, by.x = "PrimaryGeneNames", by.y = "name", all.y = T)


write.table(ELgenelist,"EndoLysoPPI/EndoLysoPPI_genelist_FU_v1.4.txt", sep = "\t", row.names = F, quote = F)


