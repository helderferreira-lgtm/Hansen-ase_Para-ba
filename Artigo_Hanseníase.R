# ==============================================================================
# PROJETO: ANÁLISE ESPACIAL DA HANSENÍASE NA PARAÍBA (2020-2024)
# AUTOR: Hélder de Almeida Ferreira
# OBJETIVO: Análise epidemiológica e autocorrelação espacial (LISA / Box Map)
# ==============================================================================

# 1. CARREGAMENTO DOS PACOTES (Apenas os estritamente necessários e atualizados)
library(sf)
library(spdep)
library(tmap)
library(ggplot2)
library(dplyr)
library(readxl)
library(ggspatial)
library(classInt)
library(tidyr)
library(lubridate)

# ==============================================================================
# 2. IMPORTAÇÃO DOS DADOS (Configurado para caminhos relativos / R Project)
# ==============================================================================

# Shapefile dos municípios da Paraíba (Coloque o arquivo .shp e seus anexos na pasta)
mapa_pb <- st_read("PB_Municipios_2024.shp")

# Banco de dados bruto (Notificações individuais do SINAN)
dados <- read_excel("Hanseniase_2020_2024_PB.xltx")

# Banco de dados consolidado com as taxas calculadas por município
dadospb <- read_excel("analise_taxas_hanseniase_PB.xlsx")

# ==============================================================================
# 3. COMPATIBILIZAÇÃO E TRATAMENTO DA GEOMETRIA
# ==============================================================================

# Junção dos dados estatísticos com a malha espacial
Shapedados <- merge(mapa_pb, dadospb, by = "NM_MUN", all.x = TRUE)

# Substituição de valores ausentes (NAs) por zero nas taxas epidemiológicas
colunas_taxas <- c("taxa_2020", "taxa_2021", "taxa_2022", "taxa_2023", "taxa_2024")
Shapedados <- Shapedados %>%
  mutate(across(all_of(colunas_taxas), ~replace_na(., 0)))

# Garantir a fixação do objeto como classe sf (Spatial Features)
Shapedados <- st_as_sf(Shapedados)

# ==============================================================================
# 4. MAPA DA REGIÃO DE ESTUDO (Localização dos Municípios)
# ==============================================================================
ggplot(data = mapa_pb) +
  geom_sf(fill = "#f2f2f2", color = "gray30", size = 0.3) + 
  geom_sf_text(aes(label = NM_MUN), size = 1.5, color = "gray20", check_overlap = TRUE) + 
  theme_bw() + 
  theme(
    panel.grid.major = element_line(color = "transparent"), 
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    axis.text = element_text(size = 9, color = "black")
  ) +
  labs(title = "", x = "Longitude", y = "Latitude") +
  annotation_scale(location = "bl", width_hint = 0.3, style = "ticks", text_size = 8) +
  annotation_north_arrow(
    location = "tr", which_north = "true", 
    pad_x = unit(0.05, "in"), pad_y = unit(0.05, "in"), 
    style = north_arrow_fancy_orienteering(
      fill = c("grey10", "white"), line_col = "grey20", text_size = 8
    )
  )

# ==============================================================================
# 5. ANÁLISE DESCRITIVA E EPIDEMIOLÓGICA (Perfil Sociodemográfico)
# ==============================================================================

df_processado <- dados %>%
  mutate(
    # Limpeza da Idade (padrão SINAN com prefixo de codificação)
    idade = as.numeric(gsub("^40", "", as.character(NU_IDADE_N))),
    
    # Tratamento cronológico
    DT_NOTIFIC = as.Date(DT_NOTIFIC),
    ano_notific = format(DT_NOTIFIC, "%Y"),
    
    # Categorização etária com foco epidemiológico em transmissão ativa (<15 anos)
    faixa_etaria = case_when(
      idade <= 14 ~ "<15 anos",
      idade >= 15 & idade <= 24 ~ "15 a 24 anos",
      idade >= 25 & idade <= 49 ~ "25 a 49 anos",
      idade >= 50 & idade <= 59 ~ "50 a 59 anos",
      idade >= 60 ~ "60 >",
      TRUE ~ "Ignorado"
    ),
    faixa_etaria = factor(faixa_etaria, levels = c(
      "<15 anos", "15 a 24 anos", "25 a 49 anos", "50 a 59 anos", "60 >", "Ignorado"
    )),
    
    # Formatação de variáveis categóricas
    sexo = factor(CS_SEXO, levels = c("F", "M"), labels = c("Feminino", "Masculino")),
    raca = factor(replace_na(as.numeric(CS_RACA), 9), 
                  levels = c(1, 2, 3, 4, 5, 9), 
                  labels = c("Branca", "Preta", "Amarela", "Parda", "Indígena", "Ignorado"))
  ) %>%
  filter(ano_notific %in% c("2020", "2021", "2022", "2023", "2024"))

# Cálculo de Proporções Anuais para as tabelas do manuscrito
prop_sexo_ano  <- df_processado %>% group_by(ano_notific, sexo) %>% summarise(n = n(), .groups = "drop_last") %>% mutate(proporcao = (n / sum(n)) * 100)
prop_faixa_ano <- df_processado %>% group_by(ano_notific, faixa_etaria) %>% summarise(n = n(), .groups = "drop_last") %>% mutate(proporcao = (n / sum(n)) * 100)
prop_raca_ano  <- df_processado %>% group_by(ano_notific, raca) %>% summarise(n = n(), .groups = "drop_last") %>% mutate(proporcao = (n / sum(n)) * 100)

# ==============================================================================
# 6. ANÁLISE ESPACIAL - DISTRIBUIÇÃO DAS TAXAS BRUTAS
# ==============================================================================

# Definições de Parâmetros Oficiais do DATASUS (Classificação de Risco)
limites_taxa <- c(0, 2.00, 10.00, 20.00, 40.00, Inf)
rotulos_risco <- c("<2,00 (Baixa)", "2,00-9,99 (Média)", "10,00-19,99 (Alta)", "20,00-39,99 (Muito Alta)", ">40,00 (Hiperendêmica)")
paleta_risco <- "Reds"

# Geração dos Mapas Anuais Corrigidos
mapa_2020 <- tm_shape(Shapedados) + tm_polygons("taxa_2020", style = "fixed", breaks = limites_taxa, labels = rotulos_risco, palette = paleta_risco, title = "Taxa / 100 mil hab.", border.col = "white", lwd = 0.5) + tm_compass(type = "8star", position = c("left", "bottom"), size = 1.5) + tm_scale_bar(position = c("left", "bottom"), text.size = 0.5) + tm_layout(frame = FALSE, inner.margins = c(0.1, 0.02, 0.08, 0.02))
mapa_2021 <- tm_shape(Shapedados) + tm_polygons("taxa_2021", style = "fixed", breaks = limites_taxa, labels = rotulos_risco, palette = paleta_risco, title = "Taxa / 100 mil hab.", border.col = "white", lwd = 0.5) + tm_compass(type = "8star", position = c("left", "bottom"), size = 1.5) + tm_scale_bar(position = c("left", "bottom"), text.size = 0.5) + tm_layout(frame = FALSE, inner.margins = c(0.1, 0.02, 0.08, 0.02))
mapa_2022 <- tm_shape(Shapedados) + tm_polygons("taxa_2022", style = "fixed", breaks = limites_taxa, labels = rotulos_risco, palette = paleta_risco, title = "Taxa / 100 mil hab.", border.col = "white", lwd = 0.5) + tm_compass(type = "8star", position = c("left", "bottom"), size = 1.5) + tm_scale_bar(position = c("left", "bottom"), text.size = 0.5) + tm_layout(frame = FALSE, inner.margins = c(0.1, 0.02, 0.08, 0.02)) # CORRIGIDO
mapa_2023 <- tm_shape(Shapedados) + tm_polygons("taxa_2023", style = "fixed", breaks = limites_taxa, labels = rotulos_risco, palette = paleta_risco, title = "Taxa / 100 mil hab.", border.col = "white", lwd = 0.5) + tm_compass(type = "8star", position = c("left", "bottom"), size = 1.5) + tm_scale_bar(position = c("left", "bottom"), text.size = 0.5) + tm_layout(frame = FALSE, inner.margins = c(0.1, 0.02, 0.08, 0.02)) # CORRIGIDO
mapa_2024 <- tm_shape(Shapedados) + tm_polygons("taxa_2024", style = "fixed", breaks = limites_taxa, labels = rotulos_risco, palette = paleta_risco, title = "Taxa / 100 mil hab.", border.col = "white", lwd = 0.5) + tm_compass(type = "8star", position = c("left", "bottom"), size = 1.5) + tm_scale_bar(position = c("left", "bottom"), text.size = 0.5) + tm_layout(frame = FALSE, inner.margins = c(0.1, 0.02, 0.08, 0.02)) # CORRIGIDO

# Exemplo de plotagem de um ano específico
mapa_2024

# ==============================================================================
# 7. ANÁLISE DE AUTOCORRELAÇÃO ESPACIAL E CRIAÇÃO DOS INDICADORES LOCAL (LISA)
# ==============================================================================

# Criação da matriz de contiguidade padrão Rainha (Queen) e vetor de pesos estatísticos
viz <- poly2nb(Shapedados, queen = TRUE)
lw <- nb2listw(viz, style = "W", zero.policy = TRUE)

colunas_moran <- c("taxa_2020", "taxa_2021", "taxa_2022", "taxa_2023", "taxa_2024")
titulos_moran <- c("2020", "2021", "2022", "2023", "2024")

# Vetores de cores padronizados internacionalmente para Box Map e Significância
paleta_box <- c("Alto-Alto" = "#d73027", "Baixo-Baixo" = "#4575b4", "Alto-Baixo" = "#F8766D", "Baixo-Alto" = "#abd9e9", "N.sgf" = "#eeeeee")
paleta_signif <- c("0,1%" = "#b2182b", "1.0%" = "#ef8a62", "5.0%" = "#4575b4", "N.sgf" = "#eeeeee")

# Processamento computacional em Loop para o cálculo do Moran Local
for (i in 1:length(colunas_moran)) {
  var_atual <- colunas_moran[i]
  ano_atual <- titulos_moran[i]
  
  # Execução das permutações de Monte Carlo implicitamente para obtenção do p-valor
  lisa <- localmoran(Shapedados[[var_atual]], lw, zero.policy = TRUE)
  col_p <- grep("Pr", colnames(lisa), value = TRUE)[1]
  p_valores <- lisa[, col_p]
  
  # Definição dos eixos da defasagem espacial (Spatial Lag)
  lag_var <- lag.listw(lw, Shapedados[[var_atual]], zero.policy = TRUE)
  m_var <- mean(Shapedados[[var_atual]], na.rm = TRUE)
  m_lag <- mean(lag_var, na.rm = TRUE)
  
  nome_coluna_lisa <- paste0("cluster_", ano_atual)
  nome_coluna_signif <- paste0("signif_", ano_atual)
  
  # Classificação dos quadrantes do diagrama de espalhamento de Moran
  Shapedados[[nome_coluna_lisa]] <- factor(
    case_when(
      Shapedados[[var_atual]] >= m_var & lag_var >= m_lag & p_valores <= 0.05 ~ "Alto-Alto",
      Shapedados[[var_atual]] <= m_var & lag_var <= m_lag & p_valores <= 0.05 ~ "Baixo-Baixo",
      Shapedados[[var_atual]] >= m_var & lag_var <= m_lag & p_valores <= 0.05 ~ "Alto-Baixo",
      Shapedados[[var_atual]] <= m_var & lag_var >= m_lag & p_valores <= 0.05 ~ "Baixo-Alto",
      TRUE ~ "N.sgf"
    ), 
    levels = c("Alto-Alto", "Baixo-Baixo", "Alto-Baixo", "Baixo-Alto", "N.sgf")
  )
  
  # Fator de níveis críticos de significância p
  Shapedados[[nome_coluna_signif]] <- cut(
    p_valores, 
    breaks = c(0, 0.001, 0.01, 0.05, 1),
    labels = c("0,1%", "1.0%", "5.0%", "N.sgf"),
    include.lowest = TRUE
  )
}

# ==============================================================================
# 8. GERAÇÃO DOS PAINÉIS DE MAPAS COMBINADOS (Exemplo Anual)
# ==============================================================================

# Função auxiliar para automatizar a plotagem lado a lado do Box e do LISA de cada ano
plotar_painel_lisa <- function(ano) {
  col_box <- paste0("cluster_", ano)
  col_sig <- paste0("signif_", ano)
  
  mapa_box <- tm_shape(Shapedados) + 
    tm_polygons(col_box, palette = paleta_box, title = "Quadrante", border.col = "gray60", lwd = 0.3, showNA = FALSE) +
    tm_compass(type = "8star", position = c("right", "top"), size = 0.7) + 
    tm_scale_bar(position = c("left", "bottom"), text.size = 0.4) + 
    tm_layout(main.title = paste("Box Map -", ano), main.title.size = 0.9, main.title.position = "center", legend.outside = TRUE, frame = FALSE)
  
  mapa_sig <- tm_shape(Shapedados) + 
    tm_polygons(col_sig, palette = paleta_signif, title = "Significância (p)", border.col = "gray60", lwd = 0.3, showNA = FALSE) +
    tm_compass(type = "8star", position = c("right", "top"), size = 0.7) + 
    tm_scale_bar(position = c("left", "bottom"), text.size = 0.4) + 
    tm_layout(main.title = paste("LISA Map -", ano), main.title.size = 0.9, main.title.position = "center", legend.outside = TRUE, frame = FALSE)
  
  tmap_arrange(mapa_box, mapa_sig, ncol = 2)
}

# Exemplos de visualização dos painéis no R (Altere o ano para ver os outros)
plotar_painel_lisa("2020")
plotar_painel_lisa("2024")