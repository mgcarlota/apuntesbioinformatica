##########################################################################################
#####################                                        			##################
#####################    TRABAJO ORDINARIA BIOINFORMÁTICA R             ##################
#####################                                       			##################
##########################################################################################


### 1.- Carga el archivo de entrada "archivo-entrada.txt" correspondiente. 
### Recuerda incluir los nombres de las columnas como el encabezado.
### Examina el archivo con las funciones head(), tail() y dim(). (1 pto)
tabla <- read.table(file.choose(),
                    header = TRUE,
                    sep = "\t",
                    check.names = FALSE)
head(tabla)
tail(tabla)
dim(tabla)

### 2.- En nuestra tabla tenemos los valores de 619 genes para tres réplicas
### del Control y tres réplicas de una Condición. Calcula la media y la desviación
### estándar del control y del tratamiento para cada gen. Puedes emplear cualquier
### función que consideres como apply(). Añade esos valores como columnas nuevas a tu tabla original. 
### Serán 4 columnas nuevas en total, la media de Control, la DE de Control, la media de Condición y la DE de Condición. (1,5 pto)
tabla$Media_Control <- apply(tabla[, 2:4], 1, mean)
tabla$DE_Control    <- apply(tabla[, 2:4], 1, sd)
tabla$Media_Cond    <- apply(tabla[, 5:7], 1, mean)
tabla$DE_Cond       <- apply(tabla[, 5:7], 1, sd)

head(tabla)

### 3.- En una sola imagen, muestra un histograma para la media del Control y otro para la media de la Condicíon.
### Pon colores diferentes en cada uno y mantén esos colores para el resto del trabajo. (1 pto).
col_control <- "steelblue"
col_cond    <- "tomato"
log_media_control <- log2(tabla$Media_Control + 1)
log_media_cond    <- log2(tabla$Media_Cond + 1)
cortes <- seq(0, 18, by = 0.5)
ymax <- max(hist(log_media_control, breaks = cortes, plot = FALSE)$counts,
            hist(log_media_cond,    breaks = cortes, plot = FALSE)$counts)
par(mfrow = c(1, 2))
hist(log_media_control, breaks = cortes, col = col_control,
     main = "Media Control", xlab = "log2(TPM + 1)", ylab = "Número de genes",
     xlim = c(0, 18), ylim = c(0, ymax))
hist(log_media_cond, breaks = cortes, col = col_cond,
     main = "Media Condición", xlab = "log2(TPM + 1)", ylab = "Número de genes",
     xlim = c(0, 18), ylim = c(0, ymax))
par(mfrow = c(1, 1))

### 4.- En una sola imagen, muestra un boxplot para la condición y otro para el control. 
### Añade el título, colores y una una leyenda en la esquina superior izquierda. ( 1,5 pto)

#para hacer el boxplot he usado las medias calculadas en el apartado 3 en escala log2
boxplot(log_media_control, log_media_cond,
        names = c("Control", "Condición"),
        col = c(col_control, col_cond),
        main = "Expresión media por gen: Control vs Condición",
        ylab = "log2(TPM + 1)",
        ylim = c(0, 22))          # deja hueco arriba para la leyenda
legend("topleft",
       legend = c("Control", "Condición"),
       fill = c(col_control, col_cond))

### 5.- Evalúa la normalidad de Control y Condición y acorde con los resultados, haz lo siguiente: (2 pto)
### 		Realiza un test de comparativa de medias para cada gen entre condición y control. 
###			Guarda el p-value de la comparativa y anádelo como una columna extra a tu tabla original.
tabla$pvalue_wilcox <- pvalues
head(tabla)

shapiro.test(tabla$Media_Control)
shapiro.test(tabla$Media_Cond)

tabla$pvalue <- apply(tabla[, 2:7], 1, function(fila) {
  suppressWarnings(wilcox.test(fila[1:3], fila[4:6])$p.value)
})

head(tabla)

### 6.- De los resultados del apartado 5, saca (mediante código) un listado de los genes diferencialmente expresados (aquellos que tengan un pvalue < 0.05)
### ¿Cuántos genes tienes? Sino te sale ninguno, justifica por qué. En caso de que sí que te salgan, ¿cuántos salen sobreexpresados y cuántos reprimidos? (1 pto)

#no obtengo ningun gen porque el valor de p obtenido en el ejercicio 5 es de 0.1 y por tanto no se cumple la condición
idx <- which(tabla$pvalue < 0.05)
deg <- tabla[idx, ]

cat("Genes diferencialmente expresados (p < 0.05):", nrow(deg), "\n")
cat("p-value mínimo obtenido:", min(tabla$pvalue, na.rm = TRUE), "\n")

if (nrow(deg) > 0) {
  sobre <- deg[deg$Media_Cond > deg$Media_Control, ]
  repri <- deg[deg$Media_Cond < deg$Media_Control, ]
  cat("Sobreexpresados:", nrow(sobre), "\n")
  cat("Reprimidos:", nrow(repri), "\n")
  print(deg[, 1])
} else {
  cat("Ningún gen cumple p < 0.05: sobreexpresados = 0, reprimidos = 0\n")
}

### 7.- Por último, realiza un heatmap de los genes diferencialmente expresados
### Emplea la Práctica de R como referencia. (2 pts)
install.packages("gplots")          
install.packages("RColorBrewer")    
library(gplots)
library(RColorBrewer)

if (nrow(deg) >= 2) {
  genes_hm <- deg
  titulo <- "Heatmap de genes diferencialmente expresados"
} else {
  
  tabla$log2FC <- log2((tabla$Media_Cond + 1) / (tabla$Media_Control + 1))
  orden <- order(tabla$pvalue, -abs(tabla$log2FC))
  genes_hm <- tabla[orden, ][1:50, ]
  titulo <- "Heatmap de los 50 genes con menor p-valor (no significativos)"
}

filtered <- log2(as.matrix(genes_hm[, 2:7]) + 1)
rownames(filtered) <- make.unique(as.character(genes_hm[, 1]))
filtered <- filtered[apply(filtered, 1, sd) > 0, ]

rowv <- as.dendrogram(hclust(as.dist(1 - cor(t(filtered)))))
colv <- as.dendrogram(hclust(dist(t(filtered))))

heatmap.2(filtered, Rowv = rowv, Colv = colv, cexCol = 0.7,
          col = rev(redblue(256)), scale = "row", labRow = FALSE,
          trace = "none",
          ColSideColors = c(rep(col_control, 3), rep(col_cond, 3)),
          main = titulo)

pdf("Heatmap_DE.pdf")
heatmap.2(filtered, Rowv = rowv, Colv = colv, cexCol = 0.7,
          col = rev(redblue(256)), scale = "row", labRow = FALSE,
          trace = "none",
          ColSideColors = c(rep(col_control, 3), rep(col_cond, 3)),
          main = titulo)
dev.off()