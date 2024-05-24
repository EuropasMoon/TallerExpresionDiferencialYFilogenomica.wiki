# Procedimiento
## Preparación de los datos
```
module load R/3.6.3
abundance_estimates_to_matrix.pl --est_method RSEM --gene_trans_map ./trinity_out/Trinity.fasta.gene_trans_map --out_prefix Trinity_trans ./isoforms_results/*isoforms.results

module load rsem
align_and_estimate_abundance.pl --seqType fq --left unfixrm_Sp_hs.left.cor.fq --right unfixrm_Sp_hs.right.cor.fq --transcripts trinity_out/Trinity.fasta --est_method RSEM --aln_method bowtie --trinity_mode --prep_reference --output_dir ./unfixrm_Sp_hs.RSEM
```
## Manejo en R
```
library(edgeR)
library(Glimma)
library(DESeq2)
library(ggrepel)
library(gplots)
library(RColorBrewer)
library(dplyr)
library(viridis)
```
### Procesamiento inicial de las matrices
```
x <- read.table("Trinity_trans.isoform.counts.matrix.tsv", header=T)
x<-as.matrix(x)

group<-factor(c("ds","ds","hs","hs","log","log","plat","plat"))

y<- DGEList(counts=x,group=group)

levels(y$samples$group)
design <- model.matrix(~0+group, data=y$samples)
colnames(design) <- levels(y$samples$group)

y<-calcNormFactors(y)
y<-estimateDisp(y,design)
fit <- glmFit(y, design)

my.contrasts <- makeContrasts(ds_hs=ds-hs, ds_log=ds-log,ds_plat= ds-plat, hs_log=hs-log , hs_plat= hs-plat, log_plat=log-plat, levels=design) 

qlf.ds_hs <- glmLRT(fit, contrast=my.contrasts[,"ds_hs"])
```
### Gráficas 
```
resLRTfiltdshs<-topTags(qlf.ds_hs, n = nrow(y$counts))
volcanoDatadshs <- cbind(resLRTfiltdshs$table$logFC, -log10(resLRTfiltdshs$table$FDR))
colnames(volcanoDatadshs) <- c("logFC", "negLogPval")
DEGs <- resLRTfiltdshs$table$FDR < 0.05 & abs(resLRTfiltdshs$table$logFC) > 1
point.coldshs <- ifelse(DEGs, "red", "black")

pdf("volcanodshs.pdf")
plot(volcanoDatadshs, pch = 16, col = point.coldshs, cex = 0.5)
title(main="Volcano Plot comparing ds and hs treatments")
dev.off()

points <- 23
colors <- c("black","blue","red","green")
pdf("plotMDS_2.pdf")
plotMDS(y, col=colors[group],pch=15)
legend("top",legend=levels(group),pch=15,col=colors)
dev.off()

logcounts <- cpm(y,log=TRUE)
var_genes <- apply(logcounts, 1, var)
select_var <- names(sort(var_genes, decreasing=TRUE))[1:100]
highly_variable_lcpm <- logcounts[select_var,]
dim(highly_variable_lcpm)
pdf("heatmap.pdf")
heatmap.2(highly_variable_lcpm,trace="none", main="Top 500 most variable genes across samples",key=FALSE)
dev.off()
```
# Comparaciones de expresión
|Comparison|Down|NotSig|Up|
|:--------:|:--:|:----:|:--:|
|ds-hs     |70  |169   |82  |
|ds-log    |83  |136   |102 |
|ds-plat   |90  |155   |76  |
|hs-log    |65  |178   |78  |
|hs-plat   |93  |157   |71  |
|log-plat  |113 |124   |84  |
## Volcano Plots
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplotdshs.jpg" width=500>

Según la gráfica y los resultados mostrados en la tabla, hay 70 isoformas ensambladas por Trinity subexpresadas entre los tratamientos ds y ya, así como 82 sobreexpresados y una mayor proporción de genes que no presentan diferencias significativas. En términos generales, esto indica que entre ambos tratamientos se mantiene poco más del 50% de las isoformas expresadas.
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplotdslog.jpg" width=500>

Nuevamente, se presenta un patrón similar en el que se retiene la expresión de cerca del 50% de las isoformas, aunque en esta comparación hay una cantidad mucho mayor de genes sobreexpresados qué subexpresadas, es decir, se expresaron más isoformas en el tratamiento ds que en log.
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplotdsplat.jpg" width=500>
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplothslog.jpg" width=500>
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplothsplat.jpg" width=500>
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplotlogplat.jpg" width=500>

## PCA
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/PCA.jpg" width=500>

## Heatmap
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/heatmap.jpg" width=500>

