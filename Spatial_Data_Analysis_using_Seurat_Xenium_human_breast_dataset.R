### Spatial Data Analysis using Seurat: Xenium human breast dataset
library(Seurat)
library(tidyverse)

xenium.obj <-LoadXenium("C:/Users/HP/Downloads/outs", fov = "fov", assay="Xenium")
xenium.obj <- subset(xenium.obj, subset = nCount_Xenium > 0)
VlnPlot(xenium.obj, features = c("nFeature_Xenium", "nCount_Xenium"), ncol = 2, pt.size = 0)

xenium.obj <- subset(xenium.obj, subset=nFeature_Xenium > 5 & nFeature_Xenium <200 & nCount_Xenium >10 & nCount_Xenium <1000)

#SC Transform
xenium.obj <-SCTransform(xenium.obj, assay =  "Xenium")
xenium.obj <- RunPCA(xenium.obj, npcs = 30, features = rownames(xenium.obj))
xenium.obj <- RunUMAP(xenium.obj, dims = 1:30)
xenium.obj <- FindNeighbors(xenium.obj, reduction = "pca")
xenium.obj <- FindClusters(xenium.obj, resolution = 0.2)
DimPlot(xenium.obj, group.by ="seurat_clusters", label= T)

### Cel type annotation 
AllMarkers <- FindAllMarkers(xenium.obj)
View(AllMarkers)
rownames(xenium.obj)

FeaturePlot(object = xenium.obj, features=c("MS4A1","CD79A", "ITGAX", "CD3E"))
FeaturePlot(object = xenium.obj, features=c("CD4", "CD8A", "NKG7", "KIT"))
FeaturePlot(object = xenium.obj, features=c("PECAM1", "KRT15", "LUM", "MKI67"))
FeaturePlot(object = xenium.obj, features=c("CEACAM6", "FASN"))   

xenium.obj <- RenameIdents(xenium.obj, 
                           '0' = "invasive", '2' ="ductal", '6'="myoepithelial",
                           '3' ="Fibroblasts", '4'="macrophages", '5'="Endothelial",
                           '1' = "T/NK Cells", '10' = "T/NK cells", '7' = "B cells", '8' = "B cells", '9' = "Mast cells")
xenium.obj$cell_type <- Idents(xenium.obj)
DimPlot(xenium.obj, group.by = "cell_type", label = T)

ImageDimPlot(xenium.obj, group.by = "seurat_clusters", size=0.9)
