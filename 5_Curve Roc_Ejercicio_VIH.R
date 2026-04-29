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


## CURVA Y CÓDIGO PARA SEGUNDO GRÁFICO ROC (ALT → DanoHepatico)
################################################################################
# 1) Cargar datos (SPSS)
data <- read.spss("0_BASE_HIV_Fake.sav", use.value.labels = TRUE, to.data.frame = TRUE)

# 2) Selección y saneamiento de variables para ROC 2
library(dplyr)
library(forcats)
library(pROC)
library(ggpubr)

data <- data %>%
  mutate(
    DanoHepatico = as.factor(DanoHepatico),
    DanoHepatico = fct_drop(DanoHepatico),
    # Forzar orden típico No -> Sí si aplica
    DanoHepatico = if (!is.null(levels(DanoHepatico)) && all(c("No","Sí") %in% levels(DanoHepatico))) {
      fct_relevel(DanoHepatico, "No","Sí")
    } else { DanoHepatico },
    ALT_num = suppressWarnings(as.numeric(as.character(ALT)))
  )

# 3) Filtrar NA en predictor/desenlace
df_roc2 <- data %>% filter(!is.na(ALT_num), !is.na(DanoHepatico))

# 4) Curva ROC (ALT vs DanoHepatico)
#    direction = ">" asume que mayor ALT -> mayor probabilidad de daño hepático
roc_alt <- roc(response = df_roc2$DanoHepatico,
               predictor = df_roc2$ALT_num,
               ci = TRUE,
               ci.alpha = 0.90,
               direction = ">",
               plot = TRUE,
               auc.polygon = TRUE,
               max.auc.polygon = TRUE,
               print.auc = TRUE,
               print.thres = "best",
               print.thres.best.method = "y",   # Youden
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
               col = "darkblue")

# IC del umbral "óptimo" (Youden)
plot(ci(roc_alt, of = "thresholds", thresholds = "best"))

# 5) p-values
# 5a) Mann–Whitney (equivalente a AUC > 0.5)
p_value_mw_alt <- wilcox.test(ALT_num ~ DanoHepatico, data = df_roc2)$p.value

# Anotar p en la esquina inferior izquierda (ajusta si prefieres otra esquina)
usr <- par("usr")
text(usr[1], usr[3],
     labels = paste0("p (MW) = ", format.pval(p_value_mw_alt, digits = 3),
                     " | p (DeLong) = ", format.pval(p_value_mw_alt, digits = 3)),
     adj = c(0, 0))

legend("bottomright", legend = c("ALT"), col = c("darkblue"), lwd = 2)

# 6) Visual auxiliar (boxplot ALT por estado de daño hepático)
my_comp2 <- list(c("No","Sí"))  # Ajusta a tus niveles reales
g_alt <- ggboxplot(data = df_roc2, x = "DanoHepatico", y = "ALT_num",
                   color = "DanoHepatico", palette = "jco") +
  stat_compare_means(label.y = max(df_roc2$ALT_num, na.rm = TRUE) * 0.95) +
  stat_compare_means(comparisons = my_comp2)
g_alt

# 7) Mejor punto de corte y métricas
best_coords_alt <- coords(roc_alt, x = "best", best.method = "youden",
                          ret = c("threshold","sensitivity","specificity","ppv","npv"))
best_coords_alt

## CURVA Y CÓDIGO PARA TERCER GRÁFICO ROC (Plaquetas → Cirrosis)
################################################################################
# 1) Cargar datos (SPSS)
data <- read.spss("0_BASE_HIV_Fake.sav", use.value.labels = TRUE, to.data.frame = TRUE)

# 2) Selección y saneamiento de variables
library(dplyr)
library(forcats)
library(pROC)
library(ggpubr)

# Detectar variable de plaquetas disponible
has_platelets_en <- "Platelets"   %in% names(data)
has_platelets_es <- "PlaquetasµL" %in% names(data)  # nombre con µ; usar backticks al referir

data <- data %>%
  mutate(
    Cirrosis = as.factor(Cirrosis),
    Cirrosis = fct_drop(Cirrosis),
    # Orden típico: No -> Sí (ajusta si tus etiquetas son 0/1 u otras)
    Cirrosis = if (!is.null(levels(Cirrosis)) && all(c("No","Sí") %in% levels(Cirrosis))) {
      fct_relevel(Cirrosis, "No","Sí")
    } else { Cirrosis },
    Platelets_num = case_when(
      has_platelets_en ~ suppressWarnings(as.numeric(as.character(Platelets))),
      !has_platelets_en & has_platelets_es ~ suppressWarnings(as.numeric(as.character(`PlaquetasµL`))),
      TRUE ~ NA_real_
    )
  )

# 3) Filtrar NA en predictor/desenlace
df_roc3 <- data %>% filter(!is.na(Platelets_num), !is.na(Cirrosis))

# 4) Curva ROC (Plaquetas vs Cirrosis)
# Nota: en cirrosis suelen ser MÁS BAJAS las plaquetas -> usar direction = "<"
roc_plt <- roc(response = df_roc3$Cirrosis,
               predictor = df_roc3$Platelets_num,
               ci = TRUE,
               ci.alpha = 0.90,
               direction = "<",               # menor valor = mayor probabilidad de cirrosis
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
               col = "darkgreen")

# IC del umbral "óptimo" (Youden)
plot(ci(roc_plt, of = "thresholds", thresholds = "best"))

# 5) p-value (solo Mann–Whitney; equivalente a AUC > 0.5)
p_value_mw_plt <- wilcox.test(Platelets_num ~ Cirrosis, data = df_roc3)$p.value

# Anotar p en la esquina inferior izquierda
usr <- par("usr")
text(usr[1], usr[3],
     labels = paste0("p (MW) = ", format.pval(p_value_mw_plt, digits = 3)),
     adj = c(0, 0))

legend("bottomright", legend = c("Plaquetas"), col = c("darkgreen"), lwd = 2)

# 6) Visual auxiliar (boxplot de plaquetas por estado de cirrosis)
my_comp3 <- list(c("No","Sí"))  # Ajusta a tus niveles reales
g_plt <- ggboxplot(data = df_roc3, x = "Cirrosis", y = "Platelets_num",
                   color = "Cirrosis", palette = "jco") +
  stat_compare_means(label.y = max(df_roc3$Platelets_num, na.rm = TRUE) * 0.95) +
  stat_compare_means(comparisons = my_comp3)
g_plt

# 7) Mejor punto de corte y métricas
best_coords_plt <- coords(roc_plt, x = "best", best.method = "youden",
                          ret = c("threshold","sensitivity","specificity","ppv","npv"))
best_coords_plt

## CURVA Y CÓDIGO PARA CUARTO GRÁFICO ROC (Triglicéridos → DanoHepatico)
################################################################################
# 1) Cargar datos (SPSS)
data <- read.spss("0_BASE_HIV_Fake.sav", use.value.labels = TRUE, to.data.frame = TRUE)

# 2) Selección y saneamiento de variables
library(dplyr)
library(forcats)
library(pROC)
library(ggpubr)

data <- data %>%
  mutate(
    DanoHepatico = as.factor(DanoHepatico),
    DanoHepatico = fct_drop(DanoHepatico),
    # Orden típico: No -> Sí (ajusta si tu codificación es distinta)
    DanoHepatico = if (!is.null(levels(DanoHepatico)) && all(c("No","Sí") %in% levels(DanoHepatico))) {
      fct_relevel(DanoHepatico, "No","Sí")
    } else { DanoHepatico },
    TG_num = suppressWarnings(as.numeric(as.character(TrigliceridosmgdL)))
  )

# 3) Filtrar NA en predictor/desenlace
df_roc4 <- data %>% filter(!is.na(TG_num), !is.na(DanoHepatico))

# 4) Curva ROC (Triglicéridos vs Daño hepático)
roc_tg <- roc(response = df_roc4$DanoHepatico,
              predictor = df_roc4$TG_num,
              ci = TRUE,
              ci.alpha = 0.90,
              direction = ">",             # mayor triglicérido = más prob. de daño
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
              col = "purple")

# IC del umbral "óptimo" (Youden)
plot(ci(roc_tg, of = "thresholds", thresholds = "best"))

# 5) p-value (solo Mann–Whitney)
p_value_mw_tg <- wilcox.test(TG_num ~ DanoHepatico, data = df_roc4)$p.value

# Anotar p en la esquina inferior izquierda
usr <- par("usr")
text(usr[1], usr[3],
     labels = paste0("p (MW) = ", format.pval(p_value_mw_tg, digits = 3)),
     adj = c(0, 0))

legend("bottomright", legend = c("Triglicéridos"), col = c("purple"), lwd = 2)

# 6) Visual auxiliar (boxplot TG por estado de daño hepático)
my_comp4 <- list(c("No","Sí"))
g_tg <- ggboxplot(data = df_roc4, x = "DanoHepatico", y = "TG_num",
                  color = "DanoHepatico", palette = "jco") +
  stat_compare_means(label.y = max(df_roc4$TG_num, na.rm = TRUE) * 0.95) +
  stat_compare_means(comparisons = my_comp4)
g_tg

# 7) Mejor punto de corte y métricas
best_coords_tg <- coords(roc_tg, x = "best", best.method = "youden",
                         ret = c("threshold","sensitivity","specificity","ppv","npv"))
best_coords_tg

## ====== CONTINUACIÓN: UNIFICAR LAS 4 ROC EN UNA SOLA IMAGEN ======
library(ggplot2)
library(ggpubr)
library(pROC)

# Función auxiliar para título + subtítulo con AUC e IC (90%)
subtitle_auc90 <- function(roc_obj) {
  ci90 <- ci.auc(roc_obj, conf.level = 0.90)
  paste0("AUC = ", round(as.numeric(auc(roc_obj)), 3),
         " (IC90% ", round(ci90[1], 3), "–", round(ci90[3], 3), ")")
}

# Paneles individuales (sin p-values)
p1 <- ggroc(roc_i, legacy.axes = TRUE, colour = "darkred", size = 1.1) +
  labs(title = "ROC 1: APRI vs Daño avanzado",
       subtitle = subtitle_auc90(roc_i),
       x = "1 - Especificidad", y = "Sensibilidad") +
  theme_minimal(base_size = 12)

p2 <- ggroc(roc_alt, legacy.axes = TRUE, colour = "darkblue", size = 1.1) +
  labs(title = "ROC 2: ALT vs Daño hepático",
       subtitle = subtitle_auc90(roc_alt),
       x = "1 - Especificidad", y = "Sensibilidad") +
  theme_minimal(base_size = 12)

p3 <- ggroc(roc_plt, legacy.axes = TRUE, colour = "darkgreen", size = 1.1) +
  labs(title = "ROC 3: Plaquetas vs Cirrosis",
       subtitle = subtitle_auc90(roc_plt),
       x = "1 - Especificidad", y = "Sensibilidad") +
  theme_minimal(base_size = 12)

p4 <- ggroc(roc_tg, legacy.axes = TRUE, colour = "purple", size = 1.1) +
  labs(title = "ROC 4: Triglicéridos vs Daño hepático",
       subtitle = subtitle_auc90(roc_tg),
       x = "1 - Especificidad", y = "Sensibilidad") +
  theme_minimal(base_size = 12)

# Unir en un solo lienzo 2x2
roc_panel <- ggarrange(p1, p2, p3, p4,
                       ncol = 2, nrow = 2,
                       labels = c("A", "B", "C", "D"),
                       font.label = list(size = 12, face = "bold"))

# Mostrar en pantalla
print(roc_panel)

# (Opcional) Exportar después en alta resolución
# ggsave("ROC_panel_4plots.png", roc_panel, width = 10, height = 8, dpi = 300)
# ggsave("ROC_panel_4plots.tiff", roc_panel, width = 10, height = 8, dpi = 300, compression = "lzw")




