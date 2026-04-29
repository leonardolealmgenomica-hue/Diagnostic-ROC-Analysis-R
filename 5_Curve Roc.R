## Curvas ROC ejemplos 
## 10.09.2025 
#recuperar memoria ram
rm(list = ls())
#.rs.restartR()

#install.packages("pROC")
#install.packages("ROCR")
library(foreign) # llamar bases de datos de tipo SPSS++++
library(finalfit)# tablas y pruebas estadisticas, analisis de regresion univariante y multivariante
library(arsenal) 
library(pROC)
library(ROCR)#ROCR was originally developed at the Max Planck Institute for Informatics
library(dplyr)
library(ggpubr)
library(forcats)

#llamar base de datos spss
data<-read.spss("0_BASE_HIV_Fake.sav", use.value.labels = TRUE, to.data.frame = TRUE) 



## CURVA Y CODIGO BASAL DEL DR. ALEXIS JOSE
################################################################################
# curva roc mas completa, pero sin valor de p-value
roc_i <- roc(data$DanoAvanzado, data$IVSA,
            # legacy.axes=TRUE,
             ci=TRUE, 
             #boot.n=2000, 
             ci.alpha=0.9, 
             #stratified=TRUE,
             plot=TRUE, 
             auc.polygon=TRUE, 
             max.auc.polygon=TRUE, 
             #grid=TRUE,
             print.auc=TRUE, 
             print.thres='best', 
             print.thres.best.method='y',
             print.thres.adj=c(-0.05, 1.25),#,c(-0.05, 2.0),c(-0.05, 5.0)),
            # print.thres.pattern="Cut-off: %.3f \n\nSp: %.3f \nSe: %.3f",
             print.thres.pattern.cex = 1.5,
             print.auc.cex = 1.5,
             print.auc.y=0.2,
             print.auc.x=0.8,
             cex.axis=1.5,
             cex.lab=1.5,
             print.thres.pch=16,
             print.thres.cex=2.0,
             cex.main=1.5,
             # col, lty and lwd for the ROC line only
             auc.polygon.col="white",# color de auc 
             #grid.col="red",#color de la gradilla
             col="darkred",#color de la linea roc
             #print.auc.col="black"
             )# color de la leyenda 


plot(ci(roc_i, of = "thresholds", thresholds = "best")) # add one threshold

text(0.8, 0.1, labels=paste("p-value = 0.01095788", format.pval(roc_i$p.value)), adj=c(0, .5))# el valor de p lo calcule con SPSS
legend("bottomright", legend=c("IVSA"), col=c("darkred"), lwd=2)#leyenda

#option A
#grafico de comparacion para ver el valor de p-value
my_comp <- list( c("F1-F2", "F3-F4"))

age2 <- ggboxplot(data=subset(data, !is.na(DanoAvanzado)), x = "DanoAvanzado", y = "IVSA",
                  color = "DanoAvanzado", palette = "jco", binwidth = 1) + 
  stat_compare_means(label.y = 70, label.x = 1) + stat_compare_means(comparisons = my_comp)
age2

#option B
p_value <- wilcox.test(IVSA ~ DanoAvanzado, data = data)$p.value
p_value

## CURVA Y CODIGO PARA PRIMER GRAFICO ROC
################################################################################
# 1) Cargar datos (SPSS)
data <- read.spss("0_BASE_HIV_Fake.sav", use.value.labels = TRUE, to.data.frame = TRUE)

# 2) Selección y saneamiento de variables para ROC 1
#    Preferimos APRIINDEX continua; si no existe/está vacía, usamos apriindexref1apri1.051
has_apri <- "APRIINDEX" %in% names(data)
has_apri_alt <- "apriindexref1apri1.051" %in% names(data)

data <- data %>%
  mutate(
    DanoAvanzado = as.factor(DanoAvanzado),              # asegurar factor
    DanoAvanzado = fct_drop(DanoAvanzado),               # quitar niveles vacíos
    APRI_num = case_when(
      has_apri ~ suppressWarnings(as.numeric(as.character(APRIINDEX))),
      !has_apri & has_apri_alt ~ suppressWarnings(as.numeric(as.character(apriindexref1apri1.051))),
      TRUE ~ NA_real_
    )
  )

# Opcional: ordenar los niveles del desenlace (primero "No", luego "Sí")
# Ajusta estos labels a tu codificación real:
if (!is.null(levels(data$DanoAvanzado))) {
  # Intenta reordenar si identifica etiquetas típicas
  if (all(c("No","Sí") %in% levels(data$DanoAvanzado))) {
    data$DanoAvanzado <- fct_relevel(data$DanoAvanzado, "No","Sí")
  }
}

# 3) Filtrar NA en predictor/desenlace
df_roc <- data %>% filter(!is.na(APRI_num), !is.na(DanoAvanzado))

# 4) Curva ROC (APRI vs DanoAvanzado)
#    direction = ">" asume que valores mayores de APRI indican mayor probabilidad de daño avanzado
roc_i <- roc(response = df_roc$DanoAvanzado,
             predictor = df_roc$APRI_num,
             ci = TRUE,
             ci.alpha = 0.90,
             direction = ">",
             plot = TRUE,
             auc.polygon = TRUE,
             max.auc.polygon = TRUE,
             print.auc = TRUE,
             print.thres = "best",
             print.thres.best.method = "y", # Youden
             print.thres.adj = c(-0.05, 1.25),
             print.thres.pattern.cex = 1.5,
             print.auc.cex = 1.5,
             print.auc.y = 0.2,
             print.auc.x = 0.8,
             cex.axis = 1.5,
             cex.lab = 1.5,
             print.thres.pch = 16,
             print.thres.cex = 2.0,
             cex.main = 1.5,
             auc.polygon.col = "white",
             col = "darkred")

# Intervalo de confianza del umbral "óptimo" (Youden)
plot(ci(roc_i, of = "thresholds", thresholds = "best"))

# 5) p-value asociado (opciones)
# Opción A: prueba no paramétrica (equivalente a AUC vs 0.5) usando Wilcoxon/Mann–Whitney sobre el predictor
p_value_mw <- wilcox.test(APRI_num ~ DanoAvanzado, data = df_roc)$p.value

# Opción B: prueba de AUC > 0.5 con pROC (DeLong frente a 0.5)
# Nota: roc.test suele compararse entre dos ROCs; para H0: AUC=0.5, usamos "method='delong'" con objeto único
p_value_mw <- wilcox.test(APRI_num ~ DanoAvanzado, data = df_roc)$p.value
p_value_mw

# Anotar el p-value en la figura (elige uno de los dos)
text(0.05, 0.05,
     labels = paste0("p (DeLong) = ", format.pval(p_value_mw, digits = 3)),
     adj = c(0, 0))


# 6) Visual auxiliar: comparación de APRI por estado (para contexto del p-value)
my_comp <- list(c("No","Sí"))  # Ajustar a tus niveles reales
g_aux <- ggboxplot(data = df_roc, x = "DanoAvanzado", y = "APRI_num",
                   color = "DanoAvanzado", palette = "jco") +
  stat_compare_means(label.y = max(df_roc$APRI_num, na.rm = TRUE) * 0.95) +
  stat_compare_means(comparisons = my_comp)
g_aux

# 7) Extra: extraer el mejor punto de corte y métricas
best_coords <- coords(roc_i, x = "best", best.method = "youden",
                      ret = c("threshold","sensitivity","specificity","ppv","npv"))
best_coords


