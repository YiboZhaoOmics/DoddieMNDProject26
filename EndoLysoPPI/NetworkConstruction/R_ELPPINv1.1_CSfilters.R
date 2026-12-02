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
