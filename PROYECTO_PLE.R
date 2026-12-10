# 0. Librerías ------------------------------------------------------------
library(tidyverse)
library(FactoMineR)
library(factoextra)
library(cluster)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(gganimate)
library(gifski)
library(dtwclust)
library(here)

# 1. Datos ----------------------------------------------------------------
datos <- read_csv(
  here("datos_ONU", "datos", "WPP2024_Demographic_Indicators_Medium_csv.gz"),
  show_col_types = FALSE
)

codigos <- c("COL","BRA","ARG","BOL","CHL","CRI","CUB","ECU","SLV","GTM","HTI",
             "HND","MEX","NIC","PAN","PRY","PER","PRI","DOM","URY","VEN")
nombres <- c("Colombia","Brasil","Argentina","Bolivia","Chile","Costa Rica","Cuba",
             "Ecuador","El Salvador","Guatemala","Haití","Honduras","México",
             "Nicaragua","Panamá","Paraguay","Perú","Puerto Rico",
             "República Dominicana","Uruguay","Venezuela")

vars_clust <- c("IMR", "Q0040", "Q1550", "LEx", "LE65", "TFR", "MAC", "CBR", "CNMR", "PopGrowthRate")

panel <- datos %>%
  filter(ISO3_code %in% codigos, Variant == "Medium", Time >= 2023, Time <= 2100) %>%
  select(ISO3_code, Time, all_of(vars_clust)) %>%
  mutate(Pais = factor(ISO3_code, levels = codigos, labels = nombres)) %>%
  arrange(Pais, Time)

# 2. ACP con signo determinista en PC1 ------------------------------------
X <- as.data.frame(panel[, vars_clust])
rownames(X) <- paste(panel$ISO3_code, panel$Time, sep = "_")

pca <- PCA(X, scale.unit = TRUE, ncp = ncol(X), graph = FALSE)

# Fijar signo de PC1 para que LEx tenga carga negativa (coherente con Tabla 5)
if (cor(pca$ind$coord[, 1], panel$LEx) > 0) {
  pca$ind$coord[, 1] <- -pca$ind$coord[, 1]
  pca$var$coord[, 1] <- -pca$var$coord[, 1]
}

print(round(head(pca$eig, 5), 2))
scores <- pca$ind$coord[, 1:3]

# 3. Silueta exacta para k = 2..8 (panel país-año) ------------------------
sil_panel <- sapply(2:8, function(kk) {
  set.seed(123)
  pam(scores, k = kk)$silinfo$avg.width
})
print(tibble(k = 2:8, silueta_media = round(sil_panel, 4)))

k <- 2
set.seed(123)
pam_fit <- pam(scores, k = k)
cat("Silueta media (panel, k=2):", round(pam_fit$silinfo$avg.width, 4), "\n")
cat("Medoids panel (país_año):", rownames(scores)[pam_fit$id.med], "\n")

panel$cl_raw <- pam_fit$clustering

## 3.1. Ordenar grupos por esperanza de vida media (G1 = menor LEx) -------
orden <- panel %>%
  group_by(cl_raw) %>%
  summarise(LEx_medio = mean(LEx)) %>%
  arrange(LEx_medio) %>%
  mutate(Grupo = factor(paste0("G", row_number())))

panel <- panel %>% left_join(select(orden, cl_raw, Grupo), by = "cl_raw")

## 3.2. Perfil de cada grupo ----------------------------------------------
perfil <- panel %>%
  group_by(Grupo) %>%
  summarise(n = n(), across(all_of(vars_clust), ~ round(mean(.x), 2)))
print(perfil)

# 4. Mapa de América Latina -----------------------------------------------
mundo   <- ne_countries(scale = "medium", returnclass = "sf")
latam   <- mundo %>% filter(adm0_a3 %in% codigos) %>% select(adm0_a3, geometry)
mapa_cl <- latam %>% inner_join(panel, by = c("adm0_a3" = "ISO3_code"))

caja <- coord_sf(xlim = c(-118, -34), ylim = c(-56, 33), expand = FALSE)

pal <- setNames(c("#d73027", "#4575b4")[1:k], levels(panel$Grupo))
anios <- c(2023, 2040, 2060, 2080, 2100)

# 5. Tabla país × año (cuándo cambia cada país de grupo) ------------------
orden_pais <- panel %>% filter(Time == 2023) %>% arrange(LEx) %>% pull(Pais)

cambios <- panel %>%
  group_by(Pais) %>%
  arrange(Time) %>%
  filter(Grupo != lag(Grupo)) %>%
  transmute(Pais, Anio_cambio = Time, Nuevo_grupo = Grupo)
print(cambios, n = Inf)

# 6. DTW + PAM reproducible y justificación separada de k = 3 -------------
panel$PC1 <- scores[, 1]
series <- lapply(split(panel, panel$ISO3_code), function(d) d$PC1[order(d$Time)])

dtw_args <- tsclust_args(dist = list(
  window.size = NULL,             # Sin restricción de ventana (sin banda Sakoe-Chiba)
  norm = "L1",                    # Norma L1 (valor por defecto de dtw_basic)
  step.pattern = dtw::symmetric2, # Patrón de pasos symmetric2
  normalize = FALSE               # Sin normalización de la distancia por longitud
))

sil_dtw <- sapply(2:6, function(kk) {
  fit_k <- tsclust(series, type = "partitional", k = kk,
                   preproc = NULL,          # Sin normalización previa de series
                   distance = "dtw_basic", centroid = "pam",
                   args = dtw_args, trace = FALSE, seed = 123)
  as.numeric(cvi(fit_k, type = "Sil"))
})
print(tibble(k = 2:6, silueta_dtw = round(sil_dtw, 4)))

# Ajuste final k = 3
tray <- tsclust(series, type = "partitional", k = 3,
                preproc = NULL,
                distance = "dtw_basic", centroid = "pam",
                args = dtw_args, trace = FALSE, seed = 123)

medoids_iso <- names(series)[tray@clusinfo$medoid]
cat("Silueta media (trayectorias DTW, k=3):", round(as.numeric(cvi(tray, type = "Sil")), 4), "\n")
cat("Medoids DTW (ISO3):", medoids_iso, "\n")

tray_df <- tibble(adm0_a3 = names(series), Trayectoria = factor(tray@cluster))

# 7. Creación de carpeta figuras/ y exportación reproducible --------------
dir_figuras <- here("figuras")
dir.create(dir_figuras, showWarnings = FALSE, recursive = TRUE)

tema_mapa <- theme_minimal() +
  theme(axis.text = element_blank(), panel.grid = element_blank())

## 7.1. Silueta -> fig_silueta.png ----------------------------------------
p_sil <- fviz_nbclust(scores, pam, method = "silhouette", k.max = 8) +
  labs(title = "Número óptimo de clusters — panel 2023-2100")

ggsave(here("figuras", "fig_silueta.png"), p_sil,
       width = 6, height = 4, dpi = 300, bg = "white")

## 7.2. Mapas en años clave -> fig_mapas_anios.png ------------------------
p_mapas <- ggplot() +
  geom_sf(data = mundo, fill = "grey92", color = "white", linewidth = 0.1) +
  geom_sf(data = filter(mapa_cl, Time %in% anios),
          aes(fill = Grupo), color = "white", linewidth = 0.2) +
  scale_fill_manual(values = pal) +
  facet_wrap(~ Time, nrow = 1) +
  caja +
  labs(title = "Evolución de los clusters demográficos en América Latina",
       subtitle = "PCA + PAM sobre el panel 2023-2100 (10 indicadores demográficos)",
       fill = "Grupo\n(G1 = menor LEx)") +
  tema_mapa

ggsave(here("figuras", "fig_mapas_anios.png"), p_mapas,
       width = 14, height = 5, dpi = 300, bg = "white")

## 7.3. Heatmap país x año -> fig_heatmap.png -----------------------------
p_heat <- ggplot(panel, aes(Time, factor(Pais, levels = orden_pais), fill = Grupo)) +
  geom_tile(color = "white") +
  scale_fill_manual(values = pal) +
  labs(x = "Año", y = NULL, title = "Trayectoria de grupo por país") +
  theme_minimal()

ggsave(here("figuras", "fig_heatmap.png"), p_heat,
       width = 8, height = 6, dpi = 300, bg = "white")

## 7.4. Mapa trayectorias DTW -> fig_dtw.png ------------------------------
p_dtw <- latam %>%
  inner_join(tray_df, by = "adm0_a3") %>%
  ggplot() +
  geom_sf(data = mundo, fill = "grey92", color = "white", linewidth = 0.1) +
  geom_sf(aes(fill = Trayectoria), color = "white") +
  caja +
  labs(title = "Tipos de trayectoria demográfica (DTW + PAM, PC1 2023-2100)") +
  tema_mapa

ggsave(here("figuras", "fig_dtw.png"), p_dtw,
       width = 6, height = 7, dpi = 300, bg = "white")

## 7.5. Curvas trayectorias DTW -> trayectorias_dtw.png -------------------
panel_tray <- panel %>%
  left_join(tray_df, by = c("ISO3_code" = "adm0_a3")) %>%
  mutate(es_medoid = ISO3_code %in% medoids_iso)

curves_dtw <- ggplot(panel_tray, aes(x = Time, y = PC1, group = ISO3_code)) +
  geom_line(alpha = 0.4, color = "grey40") +
  geom_line(data = filter(panel_tray, es_medoid),
            aes(color = Trayectoria), linewidth = 1.2) +
  facet_wrap(~ Trayectoria, labeller = labeller(Trayectoria = function(x) paste("Trajectory", x))) +
  labs(x = "Year", y = "PC1", color = "Medoid") +
  theme_minimal()

ggsave(here("figuras", "trayectorias_dtw.png"),
       plot = curves_dtw,
       width = 10, height = 4.5, dpi = 300, bg = "white")

## 7.6. Verificación de archivos generados --------------------------------
cat("Figuras guardadas en:", normalizePath(dir_figuras), "\n")
print(list.files(dir_figuras))


# 8. AUDITORÍA, TABLAS AUXILIARES ==============================================================================

dir.create("salidas", showWarnings = FALSE, recursive = TRUE)

# Diccionario ISO3 -> nombre en inglés (para salidas LaTeX) y español
dicc_paises <- tibble(
  ISO3_code = codigos,
  Pais_es   = nombres,
  Pais_en   = c(
    "Colombia", "Brazil", "Argentina", "Bolivia", "Chile", "Costa Rica", "Cuba",
    "Ecuador", "El Salvador", "Guatemala", "Haiti", "Honduras", "Mexico",
    "Nicaragua", "Panama", "Paraguay", "Peru", "Puerto Rico",
    "Dominican Republic", "Uruguay", "Venezuela"
  )
)


# 9. MEDOIDES DTW (k = 3) ORDENADOS POR PC1 INICIAL (2023)----------------
## 9.1. Identificar el país medoide de cada cluster crudo comparando contra traycentroids--------------
medoides_crudos <- tibble(
  cl_dtw_raw  = seq_along(tray@centroids),
  Medoid_ISO3 = sapply(tray@centroids, function(cent) {
    names(series)[which.min(sapply(series, function(s) sum(abs(s - cent))))]
  })
)

## 9.2. Calcular PC1 medio en 2023 por cluster crudo para reordenar trayectorias---------
orden_dtw <- panel %>%
  filter(Time == 2023) %>%
  left_join(
    tibble(ISO3_code = names(series), cl_dtw_raw = as.integer(tray@cluster)),
    by = "ISO3_code"
  ) %>%
  group_by(cl_dtw_raw) %>%
  summarise(PC1_2023_medio = mean(PC1), .groups = "drop") %>%
  arrange(PC1_2023_medio) %>%
  mutate(
    # Menor PC1 inicial -> 1; intermedio -> 3; mayor PC1 inicial -> 2
    Trayectoria_ord = c(1L, 3L, 2L)
  )

medoides_dtw <- orden_dtw %>%
  left_join(medoides_crudos, by = "cl_dtw_raw") %>%
  left_join(dicc_paises, by = c("Medoid_ISO3" = "ISO3_code")) %>%
  arrange(Trayectoria_ord) %>%
  select(Trayectoria = Trayectoria_ord, cl_dtw_raw, Medoid_ISO3,
         Medoid_es = Pais_es, Medoid_en = Pais_en, PC1_2023_medio)

cat("\n=== 1. MEDOIDES DTW (k = 3) ===\n")
print(medoides_dtw)
write_csv(medoides_dtw, "salidas/01_medoides_dtw.csv")

latex_medoides <- sprintf(
  "representative medoids: %s (Trajectory 1), %s (Trajectory 2), and %s (Trajectory 3)",
  medoides_dtw$Medoid_en[medoides_dtw$Trayectoria == 1],
  medoides_dtw$Medoid_en[medoides_dtw$Trayectoria == 2],
  medoides_dtw$Medoid_en[medoides_dtw$Trayectoria == 3]
)
cat("Línea LaTeX (medoides):\n", latex_medoides, "\n")


# 10. MEMBRESÍA DTW (país, trayectoria, PC1 en 2023 y 2100) + FILAS LATEX------------------------------------------------------------------------------

membresia_dtw <- panel %>%
  filter(Time %in% c(2023, 2100)) %>%
  select(ISO3_code, Time, PC1) %>%
  pivot_wider(names_from = Time, values_from = PC1, names_prefix = "PC1_") %>%
  left_join(
    tibble(ISO3_code = names(series), cl_dtw_raw = as.integer(tray@cluster)),
    by = "ISO3_code"
  ) %>%
  left_join(select(orden_dtw, cl_dtw_raw, Trayectoria = Trayectoria_ord), by = "cl_dtw_raw") %>%
  left_join(dicc_paises, by = "ISO3_code") %>%
  arrange(Trayectoria, Pais_en) %>%
  select(Trayectoria, ISO3_code, Pais_es, Pais_en, PC1_2023, PC1_2100) %>%
  mutate(PC1_2023 = round(PC1_2023, 3), PC1_2100 = round(PC1_2100, 3))

cat("\n=== 2. MEMBRESÍA DTW ===\n")
print(membresia_dtw, n = Inf)
write_csv(membresia_dtw, "salidas/02_membresia_dtw.csv")

conteo_dtw <- membresia_dtw %>%
  group_by(Trayectoria) %>%
  summarise(
    n = n(),
    Paises_en = paste(sort(Pais_en), collapse = ", "),
    Paises_es = paste(sort(Pais_es), collapse = ", "),
    .groups = "drop"
  )

pri_tray <- membresia_dtw %>% filter(ISO3_code == "PRI") %>% pull(Trayectoria)
cat("\nConteo por trayectoria (esperado: T1=11, T2=2, T3=8):\n")
print(select(conteo_dtw, Trayectoria, n))
cat(sprintf("Puerto Rico (PRI) queda asignado a la Trayectoria %d.\n", pri_tray))

latex_tabla_dtw <- sprintf(
  "Trajectory %d & %d & %s \\\\",
  conteo_dtw$Trayectoria, conteo_dtw$n, conteo_dtw$Paises_en
)
cat("\nFilas LaTeX para tabla de membresía DTW (Trayectoria, n, países):\n")
cat(paste(latex_tabla_dtw, collapse = "\n"), "\n")


# 11. REVERSIBILIDAD DE G2 A G1 EN EL PANEL PAÍS-AÑO ------------------------------------------------------------------------------

reversibilidad <- panel %>%
  arrange(ISO3_code, Time) %>%
  group_by(ISO3_code) %>%
  summarise(
    primer_anio_G2 = if (any(Grupo == "G2")) min(Time[Grupo == "G2"]) else NA_real_,
    n_anios_G1_despues = if (is.na(primer_anio_G2)) {
      0L
    } else {
      sum(Grupo == "G1" & Time > primer_anio_G2)
    },
    anios_reversion_G1 = if (is.na(primer_anio_G2)) {
      "Nunca entra a G2"
    } else {
      anios_rev <- Time[Grupo == "G1" & Time > primer_anio_G2]
      if (length(anios_rev) == 0) "Ninguno" else paste(anios_rev, collapse = ", ")
    },
    # Primer año a partir del cual permanece en G2 ininterrumpidamente hasta 2100
    primer_anio_G2_permanente = {
      if (Grupo[Time == max(Time)] != "G2") {
        NA_real_
      } else if (!any(Grupo == "G1")) {
        min(Time)
      } else {
        ultimo_G1 <- max(Time[Grupo == "G1"])
        min(Time[Time > ultimo_G1])
      }
    },
    .groups = "drop"
  ) %>%
  left_join(dicc_paises, by = "ISO3_code") %>%
  select(ISO3_code, Pais_es, Pais_en, primer_anio_G2,
         n_anios_G1_despues, anios_reversion_G1, primer_anio_G2_permanente) %>%
  arrange(primer_anio_G2, Pais_en)

n_paises_reversion <- sum(reversibilidad$n_anios_G1_despues > 0, na.rm = TRUE)

cat("\n=== 3. REVERSIBILIDAD G2 -> G1 ===\n")
print(reversibilidad, n = Inf)
cat(sprintf("Países con al menos una reversión de G2 a G1: %d de 21.\n", n_paises_reversion))
write_csv(reversibilidad, "salidas/03_reversibilidad.csv")

# Comparación entre tabla original (primer año en G2) y permanencia continua hasta 2100
comparacion_permanencia <- reversibilidad %>%
  filter(!is.na(primer_anio_G2) & primer_anio_G2 > 2023) %>%
  mutate(
    diferencia_anios = primer_anio_G2_permanente - primer_anio_G2,
    coincide = (primer_anio_G2 == primer_anio_G2_permanente)
  )

if (n_paises_reversion > 0) {
  cat("\nSe detectaron reversiones. Comparación primer año G2 vs. permanencia hasta 2100:\n")
  print(comparacion_permanencia, n = Inf)
  write_csv(comparacion_permanencia, "salidas/03b_comparacion_permanencia_G2.csv")
} else {
  cat("No hubo reversiones: la tabla de primer año en G2 coincide exactamente con la permanencia continua hasta 2100.\n")
  write_csv(comparacion_permanencia, "salidas/03b_comparacion_permanencia_G2.csv")
}

# 12. VERSIONES DE R Y PAQUETES + sessionInfo() + AÑOS DE CITACIÓN ------------------------------------------------------------------------------

paquetes_clave <- c("FactoMineR", "cluster", "factoextra", "dtwclust")

versiones_df <- tibble(
  Componente = c("R", paquetes_clave),
  Version    = c(
    paste(R.version$major, R.version$minor, sep = "."),
    sapply(paquetes_clave, function(p) as.character(packageVersion(p)))
  ),
  Anio_citacion = c(
    paste(unique(unlist(lapply(citation(), function(x) x$year))), collapse = "; "),
    sapply(paquetes_clave, function(p) {
      cit <- citation(p)
      paste(unique(unlist(lapply(cit, function(x) x$year))), collapse = "; ")
    })
  )
)

cat("\n=== 4. VERSIONES Y CITACIONES ===\n")
cat("R.version.string:", R.version.string, "\n")
print(versiones_df)
write_csv(versiones_df, "salidas/04_versiones_paquetes.csv")

# Guardar sessionInfo() completo en .txt
capture.output(sessionInfo(), file = "salidas/04_sessionInfo.txt")

# Guardar citas completas (formato BibTeX) para verificar bibliografía
citas_txt <- c(
  "=== R BASE ===", capture.output(toBibtex(citation())),
  unlist(lapply(paquetes_clave, function(p) {
    c(paste0("\n=== ", p, " ==="), capture.output(toBibtex(citation(p))))
  }))
)
writeLines(citas_txt, "salidas/04_citas_bibtex.txt")

latex_versiones <- sprintf(
  "R %s; FactoMineR %s; cluster %s; factoextra %s; dtwclust %s",
  versiones_df$Version[versiones_df$Componente == "R"],
  versiones_df$Version[versiones_df$Componente == "FactoMineR"],
  versiones_df$Version[versiones_df$Componente == "cluster"],
  versiones_df$Version[versiones_df$Componente == "factoextra"],
  versiones_df$Version[versiones_df$Componente == "dtwclust"]
)
cat("Línea LaTeX (versiones):\n", latex_versiones, "\n")

# 13. SIGNOS Y CARGAS DE PC1, PC2 Y PC3 ------------------------------------------------------------------------------

cargas_pca <- as.data.frame(round(pca$var$coord[, 1:3], 3)) %>%
  rownames_to_column(var = "Variable") %>%
  as_tibble()

cor_signos <- tibble(
  Componente  = c("PC1", "PC2", "PC3"),
  Variable    = c("LEx", "CNMR", "MAC"),
  Correlacion = round(c(
    cor(scores[, 1], panel$LEx),
    cor(scores[, 2], panel$CNMR),
    cor(scores[, 3], panel$MAC)
  ), 4),
  Signo       = ifelse(Correlacion >= 0, "Positivo", "Negativo")
)

cat("\n=== 5. CARGAS Y SIGNOS DE PC1, PC2 Y PC3 ===\n")
print(cargas_pca, n = Inf)
print(cor_signos)
write_csv(cargas_pca, "salidas/05_cargas_pca.csv")
write_csv(cor_signos, "salidas/05_correlaciones_signos_pca.csv")

frase_signos <- sprintf(
  "En esta ejecución, PC1 tiene signo %s respecto a LEx (r = %.3f), PC2 tiene signo %s respecto a CNMR (r = %.3f) y PC3 tiene signo %s respecto a MAC (r = %.3f).",
  tolower(cor_signos$Signo[1]), cor_signos$Correlacion[1],
  tolower(cor_signos$Signo[2]), cor_signos$Correlacion[2],
  tolower(cor_signos$Signo[3]), cor_signos$Correlacion[3]
)
cat(frase_signos, "\n")


scores_fijos <- scores
cargas_fijas <- pca$var$coord[, 1:3]

if (cor(scores_fijos[, 2], panel$CNMR) < 0) {
  scores_fijos[, 2] <- -scores_fijos[, 2]
  cargas_fijas[, 2] <- -cargas_fijas[, 2]
}
if (cor(scores_fijos[, 3], panel$MAC) < 0) {
  scores_fijos[, 3] <- -scores_fijos[, 3]
  cargas_fijas[, 3] <- -cargas_fijas[, 3]
}
