# Procedimiento
## Preparación de los datos
Los datos usados para los siguientes ensayos de creación de árboles filogenéticos fueron extraídos de este [repositorio](https://github.com/iirisarri/EGT3C_2019_PHYLO.git). En primer lugar, fueron procesados por medio del software Orthofinder para ubicar los genes ortólogos entre los grupos y así establecer puntos de comparación con la siguiente línea de código: ```orthofinder -os -M msa -S blast -f vertebrate_proteomes```. Una vez fueron obtenidos, los nombres de cada grupo de ortólogos fueron limpiados con la función ```sed``` para facilitar su procesamiento y lectura más adelante, dejando sólo los géneros y epítetos específicos de cada especie.
Estas secuencias fueron posteriormente limpiadas empleando PREQUAL para no incluir errores dentro de la secuenciación. Esta limpieza se hizo con el siguiente for loop: ```for f in *fa; do prequal $f ; done```.
Antes de comenzar a ilustrar los árboles, se hizo un alineamiento de cada Orthogroup usando MAFFT: ```module load mafft
for f in *filtered; do mafft $f > $f.mafft; done```. Vale la pena mencionar que estos archivos con terminación ```.mafft``` fueron modificados para tener la terminación ```.fas``` para los siguientes pasos.
Por último, todos estos Orthogroups fueron concatenados para poder hacer un único árbol coherente con la herramienta FASconCAT ejecutando la siguiente línea: ```perl ./FASconCAT-G_v1.05.1.pl -l -s```
## Producción de los árboles
Los primeros dos árboles corresponden a árboles de máxima verosimilitud, en los cuales se busca construir el modelo con las mayores probabilidades de que se desarrollen las especies seleccionadas. La única diferencia es que en el primero todo el alineamiento se toma como un mismo locus, mientras que en el segundo se dan indicaciones de las particiones del alineamiento para producir múltiples loci.
### Árbol sin particiones
```
module load iqtree
iqtree -s FcC_supermatrix.fas -m TEST -msub nuclear -bb 1000 -alrt 1000 -nt 1 -bnni -pre unpartitioned
```

### Árbol con particiones
```
module load iqtree
iqtree -s FcC_supermatrix.fas -spp FcC_supermatrix_partition.txt -m TEST -msub nuclear -merit AICc -bb 1000 -alrt 1000 -nt 1 -bnni -pre partitioned
```
### Árbol de coalescencia
El último árbol se construyó por medio de la herramienta ASTRAL, empleada para la creación de árboles de coalescencia. Estos son el resultado de unificar múltiples árboles de genes en un único árbol de especies. Estos dos pasos se ilustran a continuación:

```
for f in *filtered.mafft.fas; do iqtree -s $f -m TEST -msub nuclear -merit AICc -nt 1; done
cat *.mafft.fas.treefile > my_genes_trees.tre
module load java11/11.0.13
java -jar astral.5.7.8.jar -i my_genes_trees.tre -o species_tree_ASTRAL.tre
```

# Árboles resultantes

## Con particiones
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/partitioned.treefilecolored.jpg" width=1000>

## Sin particiones
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/unpartitioned.treefilecolored.jpg" width=1000>

## Árbol de coalescencia
<img src="https://github.com/EuropasMoon/TallerExpresionDiferencialYFilogenomica/blob/main/species_tree_ASTRAL.trecolored.jpg" width=1000>
