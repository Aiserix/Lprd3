# Carpetas de salida: todas las figuras y tablas se guardan aquí automáticamente
dir.create("salida/figuras", recursive = TRUE, showWarnings = FALSE)
dir.create("salida/tablas",  recursive = TRUE, showWarnings = FALSE)

knitr::opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE,
                      fig.width = 7, fig.height = 4.5, dpi = 150,
                      dev = "png", fig.path = "salida/figuras/")  # cada gráfico se guarda como PNG
set.seed(2026)   # semilla fija para reproducibilidad
options(scipen = 999, digits = 4)

paquetes <- c("dplyr", "readr", "tidyr", "ggplot2", "broom", "knitr",
              "car", "pROC", "ResourceSelection", "brant", "sandwich",
              "lmtest", "MASS", "zip")

install.packages("sandwich")
install.packages("brant")

nuevos <- paquetes[!paquetes %in% rownames(installed.packages())]
if (length(nuevos) > 0) install.packages(nuevos, repos = "<https://cloud.r-project.org>")
invisible(lapply(paquetes, library, character.only = TRUE))
# Nota: MASS se usa siempre con el prefijo MASS:: para no enmascarar dplyr::select

# Formato de valores p
fmt_p <- function(p) ifelse(is.na(p), NA_character_,
                            ifelse(p < 0.001, "<0.001", formatC(p, digits = 3, format = "f")))

# Gráfico de bosque para razones (OR / IRR) con IC 95 %
grafico_bosque <- function(tabla, titulo, etiqueta_x) {
  ggplot(tabla, aes(x = estimate, y = reorder(term, estimate))) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = conf.low, xmax = conf.high)) +
    scale_x_log10() +
    labs(title = titulo, x = etiqueta_x, y = NULL) +
    theme_minimal(base_size = 12)
}

archivo <- "C:/Users/PC/Downloads/s02_treat_artritis.csv"
ruta <- c(archivo, file.path("datos", archivo))
ruta <- ruta[file.exists(ruta)][1]
if (is.na(ruta)) stop("No se encontró '", archivo, "'. Colóquelo junto al .Rmd o en la carpeta 'datos/'.")

datos_crudos <- read_csv(ruta, show_col_types = FALSE,
                         locale = locale(encoding = "UTF-8"))
glimpse(datos_crudos)

si_no <- function(x) factor(x, levels = c("No", "Sí"))

datos <- datos_crudos %>%
  mutate(
    across(c(Esteroides_Mayor5mg, DMARDs, Biologicos, sDMARDs,
             Tamizaje_Osteoporosis, CDAI_Medido, DAS28_Medido), si_no),
    Sexo       = factor(Sexo, levels = c("Femenino", "Masculino")),
    Grupo_Edad = factor(Grupo_Edad, levels = c("40 a 70 años", "75 años o más")),
    # Categorías de actividad de la enfermedad según CDAI (variable ORDINAL)
    CDAI_cat   = cut(CDAI, breaks = c(-Inf, 2.8, 10, 22, Inf),
                     labels = c("Remisión", "Baja", "Moderada", "Alta"),
                     ordered_result = TRUE)
  )

# Datos faltantes por variable
datos %>% summarise(across(everything(), ~ sum(is.na(.)))) %>%
  pivot_longer(everything(), names_to = "Variable", values_to = "NA") %>%
  kable(caption = "Valores faltantes por variable")

table(datos$CDAI_cat, useNA = "ifany")

datos %>% select(Edad, Anios_Dx, CDAI, DAS28) %>%
  pivot_longer(everything(), names_to = "Variable", values_to = "valor") %>%
  group_by(Variable) %>%
  summarise(n = sum(!is.na(valor)), Media = mean(valor, na.rm = TRUE),
            DE = sd(valor, na.rm = TRUE), Mediana = median(valor, na.rm = TRUE),
            Q1 = quantile(valor, .25, na.rm = TRUE), Q3 = quantile(valor, .75, na.rm = TRUE),
            Min = min(valor, na.rm = TRUE), Max = max(valor, na.rm = TRUE)) %>%
  kable(digits = 2, caption = "Estadística descriptiva de variables numéricas")

prueba_chi <- function(data, x, y) {
  tab  <- table(data[[x]], data[[y]])
  ch   <- suppressWarnings(chisq.test(tab, correct = FALSE))
  ch_y <- suppressWarnings(chisq.test(tab))              # con corrección de Yates (2x2)
  fi   <- if (all(dim(tab) == 2)) fisher.test(tab)$p.value else NA_real_
  n    <- sum(tab)
  tibble(Variable = x, n = n,
         Chi2 = unname(ch$statistic), gl = unname(ch$parameter),
         p = ch$p.value, p_Yates = ch_y$p.value, p_Fisher = fi,
         V_Cramer = sqrt(unname(ch$statistic) / (n * (min(dim(tab)) - 1))),
         Esperada_min = min(ch$expected))
}

vars_chi <- c("Grupo_Edad", "Sexo", "Esteroides_Mayor5mg", "Biologicos", "DMARDs")

resultados_chi <- bind_rows(lapply(vars_chi, function(v)
  prueba_chi(datos, v, "Tamizaje_Osteoporosis"))) %>%
  mutate(p_Holm = p.adjust(p, method = "holm"))

kable(resultados_chi, digits = 4,
      caption = "Chi-cuadrado: cada variable vs. Tamizaje de osteoporosis (p_Holm = ajuste por comparaciones múltiples)")

# Tabla de contingencia, porcentajes por fila y residuos estandarizados (ejemplo: Esteroides)
tab_est <- table(Esteroides = datos$Esteroides_Mayor5mg,
                 Tamizaje   = datos$Tamizaje_Osteoporosis)
tab_est
round(prop.table(tab_est, 1) * 100, 1)   # % por fila
chisq.test(tab_est)$stdres               # |residuo| > 1.96 indica celdas que más contribuyen

datos %>% filter(!is.na(Esteroides_Mayor5mg), !is.na(Tamizaje_Osteoporosis)) %>%
  ggplot(aes(x = Esteroides_Mayor5mg, fill = Tamizaje_Osteoporosis)) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Esteroides > 5 mg", y = "Proporción", fill = "Tamizaje\nosteoporosis",
       title = "Tamizaje de osteoporosis según uso de esteroides") +
  theme_minimal(base_size = 12)

d_log <- datos %>%
  filter(!is.na(Tamizaje_Osteoporosis), !is.na(Anios_Dx),
         !is.na(Esteroides_Mayor5mg), !is.na(Biologicos))

m_log <- glm(Tamizaje_Osteoporosis ~ Edad + Sexo + Anios_Dx +
               Esteroides_Mayor5mg + Biologicos,
             data = d_log, family = binomial(link = "logit"))

summary(m_log)
cat("\nn usado en el modelo:", nobs(m_log), "\n")

or_log <- tidy(m_log, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>%
  mutate(p.value = fmt_p(p.value))
kable(or_log, digits = 3, caption = "Odds ratios (IC 95 % por verosimilitud perfilada)")
grafico_bosque(or_log %>% mutate(p.value = NULL), "Regresión logística: OR e IC 95 %", "Odds ratio (escala log)")

# Prueba de razón de verosimilitud global
lr <- m_log$null.deviance - m_log$deviance
cat("LR chi2 =", round(lr, 2), "gl =", m_log$df.null - m_log$df.residual,
    "p =", fmt_p(pchisq(lr, m_log$df.null - m_log$df.residual, lower.tail = FALSE)), "\n")

# Pseudo R2 (Cox-Snell y Nagelkerke)
n_log <- nobs(m_log)
r2_cs  <- 1 - exp((m_log$deviance - m_log$null.deviance) / n_log)
r2_nag <- r2_cs / (1 - exp(-m_log$null.deviance / n_log))
cat("R2 Cox-Snell =", round(r2_cs, 3), "| R2 Nagelkerke =", round(r2_nag, 3), "\n")

# Hosmer-Lemeshow (p > 0.05 sugiere buen ajuste)
print(ResourceSelection::hoslem.test(m_log$y, fitted(m_log), g = 10))

# Multicolinealidad (VIF < 5 aceptable)
print(car::vif(m_log))

# Curva ROC / AUC
roc_log <- pROC::roc(m_log$y, fitted(m_log), quiet = TRUE)
cat("AUC =", round(pROC::auc(roc_log), 3),
    " IC95%:", round(pROC::ci.auc(roc_log)[c(1, 3)], 3), "\n")
plot(roc_log, main = "Curva ROC - modelo logístico", print.auc = TRUE)

# Matriz de clasificación con punto de corte 0.5
pred <- as.integer(fitted(m_log) >= 0.5)
tab_clas <- table(Observado = m_log$y, Predicho = pred)
tab_clas
cat("Exactitud =", round(sum(diag(tab_clas)) / sum(tab_clas), 3), "\n")

d_ord <- datos %>%
  filter(!is.na(CDAI_cat), !is.na(Anios_Dx),
         !is.na(Biologicos), !is.na(Esteroides_Mayor5mg))

m_ord <- MASS::polr(CDAI_cat ~ Edad + Sexo + Anios_Dx + Biologicos + Esteroides_Mayor5mg,
                    data = d_ord, Hess = TRUE)
cat("n usado en el modelo:", nrow(d_ord), "\n")
table(d_ord$CDAI_cat)
summary(m_ord)

ctab  <- coef(summary(m_ord))
k     <- length(coef(m_ord))
ic    <- suppressMessages(confint(m_ord))      # IC por verosimilitud perfilada

or_ord <- tibble(
  term      = names(coef(m_ord)),
  estimate  = exp(coef(m_ord)),
  conf.low  = exp(ic[, 1]),
  conf.high = exp(ic[, 2]),
  p.value   = 2 * pnorm(abs(ctab[1:k, "t value"]), lower.tail = FALSE)
)
kable(or_ord %>% mutate(p.value = fmt_p(p.value)), digits = 3,
      caption = "Odds ratios acumulados (OR > 1: mayor probabilidad de categorías más altas de actividad)")
grafico_bosque(or_ord, "Regresión ordinal: OR e IC 95 %", "Odds ratio (escala log)")

# Prueba de Brant: p > 0.05 en cada variable => se cumple el supuesto
brant::brant(m_ord)

# Razón de verosimilitud frente al modelo nulo
m_ord0 <- MASS::polr(CDAI_cat ~ 1, data = d_ord)
anova(m_ord0, m_ord)

# Multicolinealidad (VIF sobre un modelo lineal auxiliar)
car::vif(lm(as.numeric(CDAI_cat) ~ Edad + Sexo + Anios_Dx + Biologicos + Esteroides_Mayor5mg,
            data = d_ord))

d_pois <- datos %>%
  filter(!is.na(Anios_Dx), !is.na(Esteroides_Mayor5mg),
         !is.na(Biologicos), !is.na(DMARDs))

cat("Media =", round(mean(d_pois$Anios_Dx), 2),
    "| Varianza =", round(var(d_pois$Anios_Dx), 2), "\n")

m_pois <- glm(Anios_Dx ~ Edad + Sexo + Esteroides_Mayor5mg + Biologicos + DMARDs,
              data = d_pois, family = poisson(link = "log"))
summary(m_pois)

disp <- sum(residuals(m_pois, type = "pearson")^2) / df.residual(m_pois)
p_disp <- pchisq(sum(residuals(m_pois, type = "pearson")^2),
                 df.residual(m_pois), lower.tail = FALSE)
cat("Razón de dispersión (Pearson chi2 / gl) =", round(disp, 2),
    "| p =", fmt_p(p_disp), "\n")
cat("Regla práctica: ~1 = Poisson adecuado; >1.5 = sobredispersión.\n")

# 1) Errores estándar robustos (sandwich)
rob <- lmtest::coeftest(m_pois, vcov = sandwich::vcovHC(m_pois, type = "HC0"))
irr_rob <- tibble(term = rownames(rob), estimate = exp(rob[, 1]),
                  conf.low  = exp(rob[, 1] - 1.96 * rob[, 2]),
                  conf.high = exp(rob[, 1] + 1.96 * rob[, 2]),
                  p.value = rob[, 4]) %>% filter(term != "(Intercept)")

# 2) Cuasi-Poisson
m_qp <- glm(Anios_Dx ~ Edad + Sexo + Esteroides_Mayor5mg + Biologicos + DMARDs,
            data = d_pois, family = quasipoisson(link = "log"))

# 3) Binomial negativa
m_nb <- MASS::glm.nb(Anios_Dx ~ Edad + Sexo + Esteroides_Mayor5mg + Biologicos + DMARDs,
                     data = d_pois)

cat("AIC Poisson =", round(AIC(m_pois), 1), "| AIC Binomial negativa =", round(AIC(m_nb), 1), "\n")
cat("theta (NB) =", round(m_nb$theta, 2), "\n")
summary(m_nb)

irr_pois <- tidy(m_pois, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>% mutate(Modelo = "Poisson")
irr_nb <- tidy(m_nb, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>% mutate(Modelo = "Binomial negativa")

kable(bind_rows(irr_pois, irr_nb) %>%
        select(Modelo, term, estimate, conf.low, conf.high, p.value) %>%
        mutate(p.value = fmt_p(p.value)),
      digits = 3, caption = "IRR (razón de medias) con IC 95 %")

kable(irr_rob %>% mutate(p.value = fmt_p(p.value)), digits = 3,
      caption = "Poisson con errores estándar robustos (HC0)")

grafico_bosque(irr_nb, "Binomial negativa: IRR e IC 95 %", "Razón de medias (escala log)")

vars_num <- c("Edad", "Anios_Dx", "CDAI", "DAS28")
sapply(vars_num, function(v) {
  x <- datos[[v]][!is.na(datos[[v]])]
  shapiro.test(x)$p.value
}) %>% round(5) %>% tibble::enframe(name = "Variable", value = "p_Shapiro-Wilk") %>% kable()

cor_par <- function(data, x, y, metodo) {
  d  <- data %>% select(all_of(c(x, y))) %>% drop_na()
  ct <- suppressWarnings(cor.test(d[[x]], d[[y]], method = metodo, exact = FALSE))
  tibble(Par = paste(x, "vs", y),
         Metodo = ifelse(metodo == "spearman", "Spearman (rho)", "Kendall (tau-b)"),
         n = nrow(d), Coeficiente = unname(ct$estimate), p = ct$p.value)
}

pares <- list(c("Edad", "Anios_Dx"), c("Edad", "CDAI"), c("Edad", "DAS28"),
              c("Anios_Dx", "CDAI"), c("Anios_Dx", "DAS28"), c("CDAI", "DAS28"))

res_cor <- bind_rows(lapply(pares, function(p)
  bind_rows(cor_par(datos, p[1], p[2], "spearman"),
            cor_par(datos, p[1], p[2], "kendall")))) %>%
  group_by(Metodo) %>%
  mutate(p_Holm = p.adjust(p, method = "holm")) %>%
  ungroup()

kable(res_cor %>% mutate(p = fmt_p(p), p_Holm = fmt_p(p_Holm)), digits = 3,
      caption = "Correlaciones por pares (casos completos de cada par; p_Holm ajusta comparaciones múltiples)")

cat("Spearman\n")
round(cor(datos[vars_num], method = "spearman", use = "pairwise.complete.obs"), 3)
cat("\nKendall (tau-b)\n")
round(cor(datos[vars_num], method = "kendall", use = "pairwise.complete.obs"), 3)

ggplot(datos, aes(CDAI, DAS28)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "loess", se = TRUE, colour = "firebrick") +
  labs(title = "CDAI vs DAS28 (relación monótona)") +
  theme_minimal(base_size = 12)

ggplot(datos, aes(Edad, Anios_Dx)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "loess", se = TRUE, colour = "firebrick") +
  labs(title = "Edad vs años desde el diagnóstico") +
  theme_minimal(base_size = 12)

tibble(
  Analisis = c("Chi-cuadrado", "Regresión logística binaria", "Regresión logística ordinal",
               "Regresión de Poisson / NB", "Spearman y Kendall"),
  Respuesta = c("Tamizaje_Osteoporosis", "Tamizaje_Osteoporosis", "CDAI_cat (ordinal)",
                "Anios_Dx (conteo)", "Edad, Anios_Dx, CDAI, DAS28"),
  n = c(paste(range(resultados_chi$n), collapse = "-"), nobs(m_log), nrow(d_ord),
        nobs(m_pois), "según el par")
) %>% kable(caption = "Resumen de los análisis ejecutados")

# Tablas de resultados en CSV
tablas <- list(
  chi_cuadrado         = resultados_chi,
  logistica_binaria_OR = or_log,
  logistica_ordinal_OR = or_ord,
  poisson_IRR          = irr_pois,
  binomial_negativa_IRR = irr_nb,
  poisson_robusto_IRR  = irr_rob,
  correlaciones        = res_cor
)
for (nm in names(tablas)) {
  write_csv(tablas[[nm]], file.path("salida/tablas", paste0(nm, ".csv")))
}
write_csv(datos, "salida/tablas/datos_preparados.csv")

# Modelos ajustados (se pueden volver a cargar con readRDS)
saveRDS(list(logistica = m_log, ordinal = m_ord, poisson = m_pois,
             cuasipoisson = m_qp, binomial_negativa = m_nb),
        "salida/modelos.rds")
