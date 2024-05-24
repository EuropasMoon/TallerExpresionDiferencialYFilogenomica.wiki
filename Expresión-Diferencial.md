# Procedimiento
## Preparación de los datos
```
module load R/3.6.3
abundance_estimates_to_matrix.pl --est_method RSEM --gene_trans_map ./trinity_out/Trinity.fasta.gene_trans_map --out_prefix Trinity_trans ./isoforms_results/*isoforms.results

module load rsem
align_and_estimate_abundance.pl --seqType fq --left unfixrm_Sp_hs.left.cor.fq --right unfixrm_Sp_hs.right.cor.fq --transcripts trinity_out/Trinity.fasta --est_method RSEM --aln_method bowtie --trinity_mode --prep_reference --output_dir ./unfixrm_Sp_hs.RSEM
```
El procedimiento de los datos con el prefijo "unfixrm" fue replicado para todos los tratamientos, teniendo Sp_log, Sp_ds y Sp_plat además de Sp_hs.
Los archivos RSEM resultantes corresponden a la cuantificación de las posibles isoformas encontradas en cada tratamiento. Dicha cuantificación puede ser unificada en un mismo archivo .tsv.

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
El último procedimiento para asignar la variable qlf.ds_hs fue replicado para cada combinación de tratamientos de acuerdo a la variable my.contrasts, dando un total de seis combinaciones.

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

La creación de cada Volcano Plot fue reutilizada para generar las comparaciones entre todos los tratamientos. Sólo se dejó una muestra dentro de este wiki para no saturar esta sección del procedimiento.

Los títulos y ejes se hacen y mantienen en inglés para facilitar su interpretación y mantener consistencia con la nomenclatura usada por los programas y herramientas empleadas.

# Comparaciones de expresión
|Comparison|Down|NotSig|Up|
|:--------:|:--:|:----:|:--:|
|ds-hs     |70  |169   |82  |
|ds-log    |83  |136   |102 |
|ds-plat   |90  |155   |76  |
|hs-log    |65  |178   |78  |
|hs-plat   |93  |157   |71  |
|log-plat  |113 |124   |84  |

Esta tabla se obtiene del resumen de cada comparación empleando la siguiente línea de código: ```summary(decideTests(qlf.ds_hs ,p.value=0.05))```, nuevamente replicada para cada una de las seis comparaciones, pero ilustrando su uso en la primera de estas.
## Volcano Plots

Todos los Volcano Plots presentan los mismos elementos: el eje X corresponde a la determinación de si se consideran subexpresados, expresados normalmente o sobreexpresados, en ese orden de izquierda a derecha; el eje Y muestra el logaritmo de los p-values de significancia de expresión de cada uno de los puntos, los cuales corresponden a las isoformas generadas por Trinity; los puntos rojos son aquellos que tienen expresiones significativas, ya sea en términos de up-regulation o down-regulation, mientras que los puntos negros son los no significativos.

<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplotdshs.jpg" width=500>

Según la gráfica y los resultados mostrados en la tabla, hay 70 isoformas ensambladas por Trinity subexpresadas entre los tratamientos ds y ya, así como 82 sobreexpresados y una mayor proporción de genes que no presentan diferencias significativas. En términos generales, esto indica que entre ambos tratamientos se mantiene poco más del 50% (169/321) de las isoformas expresadas. También vale la pena ver los cuatro puntos que se encuentran por encima de un valor de 150 en el logaritmo del p-value, los cuales corresponderían a aquellas isoformas que se ven más significativamente diferenciadas entre ambos tratamientos.

<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplotdslog.jpg" width=500>

Nuevamente, se presenta un patrón similar en el que se retiene la expresión de cerca del 42% (136/321) de las isoformas, aunque en esta comparación hay una cantidad mucho mayor de genes sobreexpresados qué subexpresadas, es decir, se expresaron más isoformas en el tratamiento ds que en log. Una vez más se presentan algunos puntos de expresión muy elevada, con un solo punto negro que no debería tener esta coloración, lo cual podría ser un error de la matriz o en la hora del cálculo de los p-values.

<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplotdsplat.jpg" width=500>

Más allá de las proporciones consistentes con las comparaciones anteriores (posiblemente determinadas por el tratamiento ds), en esta gráfica aparecen dos puntos negros con un valor elevado de significancia, indicando posibles fallas en los datos. También se evidencia una tendencia a la subexpresión de isoformas entre ds y plat, con un punto correspondiendo a un valor por debajo de -10, el cual estaría excesivamente expresado en plat a comparación de ds.

<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplothslog.jpg" width=500>

De todas las comparaciones, esta es en la que se encuentra la mayor cantidad de isoformas consistentes entre ambos tratamientos, cercano a un 55% del total (178/321), así como la gran mayoría de isoformas subexpresadas siendo ligeramente significativas, mientras que las sobreexpresadas son altamente significativas, indicando un efecto muy positivo en la expresión de estas isoformas para el tratamiento hs respecto al log.

<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplothsplat.jpg" width=500>

Esta comparación es similar a las que se daban entre ds y otros tratamientos; entre ambos tratamientos se mantiene cerca del 49% de las isoformas, mientras que el 51% restante se expresa de manera significativamente diferente. Además, hay una clara presencia de múltiples genes que se expresan de manera diferente entre hs y plat, indicando efectos fuertes para la expresión génica por parte de estos tratamientos.

<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/volcanoplotlogplat.jpg" width=500>

Esta comparación es de las más interesantes, puesto que más del 35% de las isoformas encontradas se subexpresaron en log respecto a plat. Esto indica que este par de tratamientos son de los más diametralmente opuestos en sus efectos. Esto también se ve en la tabla al compartir cerca del 39% de las isoformas, mientras que el patrón que se había visto hasta el momento era el de la conservación del 50% de estas formas protéicas.

## PCA
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/PCA.jpg" width=500>

Este PCA indica dos correlaciones importantes entre los tratamientos: log y plat son cercanos en la dimensión indicada por el eje Y, aunque son los más distantes en el eje X. Esta distancia podría explicar por qué al contrastarlos entre sí se dan diferencias tan llamativas en la expresión de las isoformas de los organismos estudiados. También hay una cercanía importante entre plat y ds en el eje X, pero también se distancian en el eje Y, lo cual sería indicativo de las diferencias encontradas entre ambos tratamientos en términos de expresión.
Más allá de estas correlaciones, también vale la pena mencionar que todos los tratamientos son ampliamente distintos entre sí al tener en cuenta las dos dimensiones que más aportan a la variabilidad de los datos, lo cual explica por qué no existe una comparación en la que la gran mayoría de las isoformas se mantengan entre dos tratamientos.

## Heatmap
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/heatmap.jpg" width=500>

De este heatmap se pueden ver varios elementos importantes: el tratamiento log fue el que dio paso a la mayor expresión de isoformas, reflejado en la mayor presencia de tonos rojizos en este. Asimismo, los tratamientos log y hs están cercanamente emparentados en términos de expresión, lo cual también podría llegar a ser sustentado por su cercanía en el eje X del PCA previamente ilustrado. Este mismo patrón se ve entre ds y plat, los cuales, como ya se mencionó, son altamente similares en uno de los ejes del PCA. Otro punto a considerar es el de la expresión similar entre genes pertenecientes a una misma familia o cercanamente emparentados, puesto que se ve la formación de "bloques" de expresión en todos los tratamientos. Estos se indican con más detalle en el diagrama de la izquierda, el cual también indica que hay dos grandes grupos, con el de la parte superior teniendo la mayor variabilidad entre tratamientos, mientras que el de la parte inferior tiende a estar más expresado de forma consistente.

