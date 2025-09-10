#!/usr/bin/env Rscript

# ===============================================================
# WGCNA Pipeline (Single-Script Version)
# Author: Tingting Li
# Description: Weighted gene co-expression network analysis (WGCNA)
# One script to run full pipeline from expression input to network visualization
# ===============================================================

# -------------------------
# 1. Install and load packages
# -------------------------
if (!require("WGCNA")) install.packages("WGCNA")
if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install(c("GO.db","impute","preprocessCore"), ask=FALSE)
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("backports")) install.packages("backports")

library(WGCNA)
library(ggplot2)

options(stringsAsFactors = FALSE)
enableWGCNAThreads()

# -------------------------
# 2. Set working directory and load data
# -------------------------
setwd("C:/Lr/out")  # CHANGE this to your own working directory
exprData <- read.table("fpkm.txt", sep="\t", header=TRUE)
datExpr <- as.data.frame(t(exprData[, -1]))
names(datExpr) <- exprData$geneID
rownames(datExpr) <- names(exprData)[-1]

# -------------------------
# 3. Filter bad samples and genes
# -------------------------
gsg <- goodSamplesGenes(datExpr, verbose = 3)
if (!gsg$allOK) {
  if (sum(!gsg$goodGenes) > 0)
    cat("Removing genes:", paste(names(datExpr)[!gsg$goodGenes], collapse=", "), "\n")
  if (sum(!gsg$goodSamples) > 0)
    cat("Removing samples:", paste(rownames(datExpr)[!gsg$goodSamples], collapse=", "), "\n")
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
}

write.table(names(datExpr)[!gsg$goodGenes], file="Out/removeGene.xls", row.names=FALSE, col.names=FALSE, quote=FALSE)
write.table(rownames(datExpr)[!gsg$goodSamples], file="Out/removeSample.xls", row.names=FALSE, col.names=FALSE, quote=FALSE)

# -------------------------
# 4. Sample clustering
# -------------------------
sampleTree <- hclust(dist(datExpr), method="average")
pdf(file="Out/sampleClustering.pdf", width=12, height=9)
par(cex=0.6, mar=c(0,4,2,0))
plot(sampleTree, main="Sample clustering", sub="", xlab="", cex.lab=1.5, cex.axis=1.5, cex.main=2)
dev.off()
save(datExpr, file="dataInput.RData")

# -------------------------
# 5. Pick soft-thresholding power
# -------------------------
powers <- c(1:10, seq(12,20,2))
sft <- pickSoftThreshold(datExpr, powerVector=powers, verbose=5)

sizeGrWindow(9,5)
par(mfrow=c(1,2))
cex1 <- 0.9
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)", ylab="Scale Free Topology Model Fit, signed R^2",
     type="n", main="Scale independence")
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2], labels=powers, col="red", cex=cex1)

plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)", ylab="Mean Connectivity", type="n", main="Mean connectivity")
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, col="red", cex=cex1)

softPower <- as.integer(readline("Enter chosen softPower: "))

# -------------------------
# 6. Adjacency and TOM
# -------------------------
adjacency <- adjacency(datExpr, power=softPower)
TOM <- TOMsimilarity(adjacency)
dissTOM <- 1 - TOM

geneTree <- hclust(as.dist(dissTOM), method="average")

# -------------------------
# 7. Module detection
# -------------------------
minModuleSize <- as.integer(readline("Enter minModuleSize (default 10): "))
dynamicMods <- cutreeDynamic(dendro=geneTree, distM=dissTOM, deepSplit=2,
                             pamRespectsDendro=FALSE, minClusterSize=minModuleSize)
dynamicColors <- labels2colors(dynamicMods)
MEList <- moduleEigengenes(datExpr, colors=dynamicColors)
MEs <- MEList$eigengenes

# -------------------------
# 8. Merge similar modules
# -------------------------
MEDiss <- 1 - cor(MEs)
METree <- hclust(as.dist(MEDiss), method="average")
MEDissThres <- as.double(readline("Enter module eigengene dissimilarity threshold (default 0.25): "))
merge <- mergeCloseModules(datExpr, dynamicColors, cutHeight=MEDissThres, verbose=3)
mergedColors <- merge$colors
mergedMEs <- merge$newMEs

pdf(file="Out/mergedModuleTree.pdf", width=12, height=9)
plotDendroAndColors(geneTree, cbind(dynamicColors, mergedColors),
                    c("Dynamic Tree Cut", "Merged dynamic"), dendroLabels=FALSE,
                    hang=0.03, addGuide=TRUE, guideHang=0.05)
dev.off()

moduleColors <- mergedColors
MEs <- mergedMEs
write.table(paste(colnames(datExpr), moduleColors, sep="\t"),
            file="Out/netcolor2gene.xls", row.names=FALSE, quote=FALSE)

save(MEs, moduleColors, geneTree, file="networkConstruction.RData")

# -------------------------
# 9. Module-trait relationships
# -------------------------
traitData <- read.table("trait.txt", sep="\t", header=TRUE, row.names=1, check.names=FALSE)
modTraitCor <- cor(MEs, traitData, use="p")
nSamples <- nrow(datExpr)
modTraitP <- corPvalueStudent(modTraitCor, nSamples)

textMatrix <- paste(signif(modTraitCor,2), "\n(", signif(modTraitP,1), ")", sep="")
dim(textMatrix) <- dim(modTraitCor)

labeledHeatmap(Matrix=modTraitCor,
               xLabels=colnames(traitData),
               yLabels=colnames(MEs),
               ySymbols=colnames(MEs),
               colorLabels=FALSE,
               colors=blueWhiteRed(50),
               textMatrix=textMatrix,
               setStdMargins=FALSE,
               cex.text=0.5,
               zlim=c(-1,1),
               main="Module-trait relationships")

# -------------------------
# 10. Cytoscape export (example for one module)
# -------------------------
modules <- c("coral4")
probes <- names(datExpr)
inModule <- is.finite(match(moduleColors, modules))
modProbes <- probes[inModule]
modTOM <- TOM[inModule, inModule]
dimnames(modTOM) <- list(modProbes, modProbes)

exportNetworkToCytoscape(modTOM,
                         edgeFile=paste0("Out/Cytoscape-edges-", paste(modules, collapse="-"), ".txt"),
                         nodeFile=paste0("Out/Cytoscape-nodes-", paste(modules, collapse="-"), ".txt"),
                         weighted=TRUE,
                         threshold=0.25,
                         nodeNames=modProbes,
                         nodeAttr=moduleColors[inModule])

cat("WGCNA pipeline finished successfully.\n")
