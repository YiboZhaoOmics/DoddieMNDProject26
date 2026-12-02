# EndoLysoPPIN Functional Annotation

## 1. Analysis Overview

Following the construction and quality control of the endo-lysosomal protein–protein interaction network (**EndoLyso PPIN v1.1**), functional annotation is performed to characterise the biological and disease relevance of its network components.

The annotation incorporates both node-level and edge-level, focusing on biological process, subcellular localisation and disease associations. This provides a biological context for interpreting the endo-lyso PPIN, and establishes a foundation for downstream network analyses to identify and prioritise candidate nodes, clusters and subnetworks for further functional investigation in the context of ALS/FTD pathogenesis.

## 2. Methodology Overview

Databased used for functional annotations include:
- Gene Ontology // Identify functional units (FU) within the network
- Reactome
- COMPARTMENT // Score nodes based on experimentally supported subcellular localisation evidence
- Disease Ontology // Literature-derived gene–disease associations for preliminary disease enrichment analysis
- IntAct Mutations // IntAct curated mutation-affected PPIs

*Note: Functional annotation was performed on ELPPIN v1.1, prior to the application of confidence-based filters, to ensure annotation coverage across all nodes in the original network*.

### 2.1 Functional Unit Identification

- GO:BP hierarchy grouping
67 endosome-related GO:BPs and 69 lysosome-related GO:BPs were grouped based on their ontology relation extracted from GO.db R package.
  
Groups were defined by the top-level terms, i.e., terms have no parent term in the list *(N = 24)*

Plus the 2 GO:CC terms (Lysosome and Endosome), 26 terms were used to identify FUs, leading to a 26 column binary matrix.

- UMAP coordinate mapping
UMAP was applied directly to the binary matrix using Euclidean distance to generate a two-dimensional matrix

The UMAP coordination was then scaled and mapped to node position in Cytoscape to visualise clusters of genes with similar functional profiles

11 functional units were identified

## 3. File Dictionary

| File | Description |
|:---|:---|
| *GO_hierarchy.R* | R code for GO term hierarchy relation extract via DO.db package. |
| *R_ELPPINv1.1_node_GOCC_GOBP_COMPART_DO_PanelAPP* | R code for retrieving and organising functional annotations for nodes. |
| *R_Function_Units_ELPPINv1.2* | R code for identify functional units via Cytoscape visualisation. |
| *To be added* | Edge-level functional annotation. |
| *To be added* | Functional enrichment analysis and visualisation. |
| *To be added* | Integration of functional annotations with EndoLyso PPIN v1.2. |

