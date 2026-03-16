#' @title Bacass Post Processing (BPP) Core Functions
#' @description Modular toolkit for analyzing and visualizing nf-core/bacass outputs.
#' @importFrom rlang .data
NULL

# ==============================================================================
# 1. INGESTION MODULE
# ==============================================================================

#' Read and Merge Bacass Summary
#'
#' @param summary_path Path to the `all_samples_summary.tsv` file.
#' @param metadata_path Optional. Path to a metadata CSV file. Must contain an `assembly` column.
#' @return A cleaned and joined tibble.
#' @export
read_bacass_summary <- function(summary_path, metadata_path = NULL) {

  if (!file.exists(summary_path)) stop("Summary file not found.")

  df_raw <- readr::read_tsv(summary_path, show_col_types = FALSE) |>
    janitor::clean_names()

  if (!is.null(metadata_path) && file.exists(metadata_path)) {
    meta <- readr::read_csv(metadata_path, show_col_types = FALSE) |>
      janitor::clean_names()

    if (!"assembly" %in% names(meta)) stop("Metadata must contain an 'assembly' column.")

    dados <- df_raw |> dplyr::left_join(meta, by = "assembly")
  } else {
    dados <- df_raw |> dplyr::mutate(grupo_padrao = "All Samples")
  }

  dados <- dados |>
    dplyr::mutate(
      barcode = stringr::str_remove(assembly, "_polished_genome"),
      total_length_mb = total_length / 1e6,
      dplyr::across(c(depth_major_contig, map_q_major_contig, cov_major_contig), as.numeric)
    ) |>
    tidyr::drop_na(reads_brutas, reads_usadas) |>
    # A CORREÇÃO: Ordem sequencial alfanumérica forçada
    dplyr::mutate(barcode = factor(barcode, levels = rev(stringr::str_sort(unique(barcode), numeric = TRUE))))

  return(dados)
}

# ==============================================================================
# 2. INTERNAL THEME
# ==============================================================================

#' BPP Internal Nature Theme
#' @noRd
theme_bpp <- function() {
  ggplot2::theme_classic(base_size = 8, base_family = "sans") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 10, hjust = 0),
      plot.subtitle = ggplot2::element_text(size = 8, color = "grey30", margin = ggplot2::margin(b = 8)),
      axis.title = ggplot2::element_text(size = 8, face = "bold"),
      axis.text = ggplot2::element_text(size = 7, color = "black"),
      legend.title = ggplot2::element_text(size = 8, face = "bold"),
      legend.text = ggplot2::element_text(size = 7),
      legend.position = "bottom",
      panel.grid.major.y = ggplot2::element_line(color = "grey90", linewidth = 0.3, linetype = "dashed")
    )
}

# ==============================================================================
# 3. VISUALIZATION MODULE
# ==============================================================================

#' Plot Technical PCA
#'
#' @param dados Dataframe from `read_bacass_summary()`.
#' @param aes_vars Character vector for aesthetics (1=Color, 2=Shape, 3=Size, 4=Facet).
#' @export
plot_technical_pca <- function(dados, aes_vars = NULL) {

  cols_pca <- c("len_usadas", "qual_usadas", "reads_usadas",
                "primary_mapped_percent", "depth_major_contig", "n50")

  pca_data <- dados |> tidyr::drop_na(dplyr::all_of(cols_pca))
  if(nrow(pca_data) < 3) return(NULL)

  pca_obj <- stats::prcomp(pca_data |> dplyr::select(dplyr::all_of(cols_pca)), scale. = TRUE)
  pca_plot <- as.data.frame(pca_obj$x) |> dplyr::bind_cols(pca_data)

  p <- ggplot2::ggplot(pca_plot, ggplot2::aes(x = PC1, y = PC2))

  if (is.null(aes_vars) || length(aes_vars) == 0) {
    p <- p + ggplot2::geom_point(alpha = 0.8, color = "#4DBBD5FF", size = 3)
  } else {
    if (length(aes_vars) >= 1) {
      p <- p + ggplot2::aes(color = as.factor(.data[[aes_vars[1]]])) +
        ggplot2::stat_ellipse(ggplot2::aes(fill = as.factor(.data[[aes_vars[1]]])),
                              geom = "polygon", alpha = 0.1, linetype = "dashed") +
        ggsci::scale_color_npg() + ggsci::scale_fill_npg()
    }
    if (length(aes_vars) >= 2) p <- p + ggplot2::aes(shape = as.factor(.data[[aes_vars[2]]]))
    if (length(aes_vars) >= 3) p <- p + ggplot2::aes(size = .data[[aes_vars[3]]]) else p <- p + ggplot2::aes(size = n50)
    if (length(aes_vars) >= 4) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data[[aes_vars[4]]]))

    p <- p + ggplot2::geom_point(alpha = 0.8)
  }

  p <- p +
    ggrepel::geom_text_repel(ggplot2::aes(label = barcode), size = 2, show.legend = FALSE, segment.size = 0.2) +
    ggplot2::labs(title = "Technical PCA of Sequencing",
                  x = paste0("PC1 (", round(summary(pca_obj)$importance[2,1]*100, 1), "%)"),
                  y = paste0("PC2 (", round(summary(pca_obj)$importance[2,2]*100, 1), "%)")) +
    theme_bpp()

  return(p)
}

#' Plot Assembly Evaluation 4D Scatter
#'
#' @param dados Dataframe from `read_bacass_summary()`.
#' @param aes_vars Character vector for aesthetics (1=Color, 2=Shape, 3=Facet). Note: Size is fixed to total_length_mb.
#' @export
plot_assembly_eval <- function(dados, aes_vars = NULL) {

  p <- ggplot2::ggplot(dados, ggplot2::aes(x = depth_major_contig, y = n50 / 1000))

  if (is.null(aes_vars) || length(aes_vars) == 0) {
    p <- p + ggplot2::geom_point(ggplot2::aes(size = total_length_mb, color = map_q_major_contig), alpha = 0.8) +
      ggplot2::scale_color_viridis_c(option = "plasma")
  } else {
    if (length(aes_vars) >= 1) p <- p + ggplot2::aes(color = as.factor(.data[[aes_vars[1]]])) + ggsci::scale_color_npg()
    if (length(aes_vars) >= 2) p <- p + ggplot2::aes(shape = as.factor(.data[[aes_vars[2]]]))
    if (length(aes_vars) >= 3) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data[[aes_vars[3]]]))

    p <- p + ggplot2::geom_point(ggplot2::aes(size = total_length_mb), alpha = 0.8)
  }

  p <- p +
    ggrepel::geom_text_repel(ggplot2::aes(label = barcode), size = 2, max.overlaps = 15) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_size_continuous(range = c(1, 4)) +
    ggplot2::labs(title = "Global Assembly Evaluation", x = "Depth (Log10)", y = "N50 (Kbp)") +
    theme_bpp()

  return(p)
}

#' Plot Filtering Impact (Dumbbell)
#'
#' @param dados Dataframe from `read_bacass_summary()`.
#' @param aes_vars Character vector. Only the first variable is used (for faceting), as colors are fixed.
#' @export
  plot_filtering <- function(dados, aes_vars = NULL) {

    p <- ggplot2::ggplot(dados) +
      ggplot2::geom_segment(ggplot2::aes(y = barcode, yend = barcode, x = reads_brutas, xend = reads_usadas),
                            color = "grey70", linewidth = 0.5) +
      ggplot2::geom_point(ggplot2::aes(y = barcode, x = reads_brutas, color = "Raw"), size = 1.5) +
      ggplot2::geom_point(ggplot2::aes(y = barcode, x = reads_usadas, color = "Processed"), size = 1.5) +
      ggplot2::scale_color_manual(values = c("Raw" = "#E64B35FF", "Processed" = "#4DBBD5FF"))

    if (!is.null(aes_vars) && length(aes_vars) >= 1) {
      p <- p + ggplot2::facet_wrap(ggplot2::vars(.data[[aes_vars[1]]]), scales = "free_y")
    }

    p <- p +
      ggplot2::scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
      ggplot2::labs(title = "Read Survival Post-Filtering", x = "Number of Reads", y = NULL, color = "Stage") +
      theme_bpp()

    return(p)
  }

#' Plot QC Boxplots
#'
#' @param dados Dataframe from `read_bacass_summary()`.
#' @param y_var The metric to plot on the Y axis (e.g., "qual_usadas", "n50").
#' @param aes_vars Character vector. 1=X-axis/Color, 2=Facet.
#' @export
plot_qc_box <- function(dados, y_var, aes_vars = NULL) {

  if (is.null(aes_vars) || length(aes_vars) == 0) {
    p <- ggplot2::ggplot(dados, ggplot2::aes(x = "", y = .data[[y_var]])) +
      ggplot2::geom_boxplot(alpha = 0.7, fill = "#4DBBD5FF", outlier.shape = NA, linewidth = 0.3)
  } else {
    p <- ggplot2::ggplot(dados, ggplot2::aes(x = as.factor(.data[[aes_vars[1]]]), y = .data[[y_var]], fill = as.factor(.data[[aes_vars[1]]]))) +
      ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA, linewidth = 0.3) +
      ggsci::scale_fill_npg()

    if (length(aes_vars) >= 2) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data[[aes_vars[2]]]))
  }

  p <- p +
    ggplot2::geom_jitter(width = 0.15, size = 1.2, alpha = 0.6, color = "black") +
    ggplot2::labs(y = y_var, x = NULL) +
    theme_bpp() +
    ggplot2::theme(legend.position = "none", axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  return(p)
}

#' Compare Multiple Assembly Runs
#'
#' @param ... Multiple dataframes generated by read_bacass_summary()
#' @return An invisible list containing individual plots
#' @export
compare_assemblies <- function(...) {

  # 1. Ingestão e Fusão
  lista_dados <- list(...)
  if (length(lista_dados) < 2) {
    stop("Por favor, forneça pelo menos dois objetos de dados para comparar.")
  }
  dados_comb <- dplyr::bind_rows(lista_dados)

  # 2. O Detetive de Variáveis
  var_testada <- NULL
  if (length(unique(dados_comb$min_read_len)) > 1) {
    var_testada <- "min_read_len"
  } else if (length(unique(dados_comb$min_q_score)) > 1) {
    var_testada <- "min_q_score"
  } else {
    stop("Não foi possível detectar variação em 'min_read_len' ou 'min_q_score'. As planilhas são idênticas?")
  }

  dados_comb[[var_testada]] <- as.factor(dados_comb[[var_testada]])

  # Limpeza e Ordenação Lógica do eixo Y (Menor no topo, Maior em baixo)
  dados_comb <- dados_comb |>
    dplyr::mutate(barcode_num = gsub("(?i)^barcode_?", "", barcode)) |>
    dplyr::mutate(
      # Converte para numérico, ordena de forma decrescente e fixa como fator.
      # O ggplot plota o primeiro fator embaixo, então o maior número ficará embaixo e o 1 no topo.
      barcode_num = factor(barcode_num, levels = as.character(sort(as.numeric(unique(barcode_num)), decreasing = TRUE)))
    )

  n_barcodes <- length(unique(dados_comb$barcode_num))

  # 3. Estética Padrão NPG
  tema_npg <- ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 11),
      axis.title = ggplot2::element_text(face = "bold", size = 10),
      axis.text = ggplot2::element_text(size = 9, color = "black"),
      strip.background = ggplot2::element_rect(fill = "gray95", color = NA),
      strip.text = ggplot2::element_text(face = "bold", size = 9),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(face = "bold", size = 10),
      legend.text = ggplot2::element_text(size = 9)
    )

  cores_hex <- c("#E64B35FF", "#4DBBD5FF", "#00A087FF", "#3C5488FF", "#F39B7FFF")
  paleta_fill <- ggplot2::scale_fill_manual(name = toupper(var_testada), values = cores_hex)

  # Função para forçar números naturais e remover notação científica do eixo X
  escala_x_limpa <- ggplot2::scale_x_continuous(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE))

  # =========================================================================
  # PAINEL A: Input Reads
  # =========================================================================
  df_p1 <- dados_comb |>
    dplyr::select(barcode_num, dplyr::all_of(var_testada),
                  reads_brutas, reads_usadas, len_brutas, len_usadas, qual_brutas, qual_usadas) |>
    tidyr::pivot_longer(
      cols = c(reads_usadas, len_usadas, qual_usadas),
      names_to = "metrica",
      values_to = "valor_usado"
    ) |>
    dplyr::mutate(
      valor_bruto = dplyr::case_when(
        metrica == "reads_usadas" ~ reads_brutas,
        metrica == "len_usadas" ~ len_brutas,
        metrica == "qual_usadas" ~ qual_brutas
      ),
      # Nova Ordem: Q-Score, Length (bp), Reads (total)
      metrica_label = factor(metrica,
                             levels = c("qual_usadas", "len_usadas", "reads_usadas"),
                             labels = c("Q-Score", "Length (bp)", "Reads (total)"))
    )

  p1 <- ggplot2::ggplot(df_p1) +
    ggplot2::geom_segment(
      ggplot2::aes(x = valor_bruto, xend = valor_usado, y = barcode_num, yend = barcode_num),
      color = "gray70", linewidth = 0.6, alpha = 0.6
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = valor_bruto, y = barcode_num),
      fill = "gray50", color = "gray20", shape = 23, size = 2.5, stroke = 0.5
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = valor_usado, y = barcode_num, fill = .data[[var_testada]]),
      shape = 21, color = "black", stroke = 0.4, size = 2.5, alpha = 0.7
    ) +
    ggplot2::facet_wrap(~metrica_label, scales = "free_x", nrow = 1) +
    paleta_fill + tema_npg + escala_x_limpa +
    ggplot2::labs(title = "A. Input Reads Filtering", x = NULL, y = "Barcode")

  # =========================================================================
  # PAINEL B: Assembly Metrics
  # =========================================================================
  df_p2 <- dados_comb |>
    # Converte N50 e Largest Contig para Megabases (Mb) para evitar números astronômicos
    dplyr::mutate(
      n50_mb = n50 / 1e6,
      largest_contig_mb = largest_contig / 1e6
    ) |>
    dplyr::select(barcode_num, dplyr::all_of(var_testada),
                  number_contigs, n50_mb, largest_contig_mb, total_length_mb) |>
    tidyr::pivot_longer(
      cols = -c(barcode_num, dplyr::all_of(var_testada)),
      names_to = "metrica",
      values_to = "valor"
    ) |>
    dplyr::mutate(
      # Nova Ordem: Contigs, N50, Largest Contig, Total Length
      metrica_label = factor(metrica,
                             levels = c("number_contigs", "n50_mb", "largest_contig_mb", "total_length_mb"),
                             labels = c("Contigs (total)", "N50 (Mb)", "Largest Contig (Mb)", "Total Length (Mb)"))
    )

  p2 <- ggplot2::ggplot(df_p2, ggplot2::aes(x = valor, y = barcode_num)) +
    ggplot2::geom_line(ggplot2::aes(group = barcode_num), linetype = "dashed", color = "gray70") +
    ggplot2::geom_point(
      ggplot2::aes(fill = .data[[var_testada]]),
      shape = 21, color = "black", stroke = 0.4, size = 2.5, alpha = 0.7
    ) +
    ggplot2::facet_wrap(~metrica_label, scales = "free_x", nrow = 1) +
    paleta_fill + tema_npg + escala_x_limpa +
    ggplot2::labs(title = "B. Assembly Evaluation", x = NULL, y = "Barcode")

  # =========================================================================
  # PAINEL C: Mapping Metrics
  # =========================================================================
  df_p3 <- dados_comb |>
    dplyr::select(barcode_num, dplyr::all_of(var_testada),
                  reads_mapeadas_percent, map_q_major_contig, base_q_major_contig,
                  depth_major_contig, cov_major_contig) |>
    tidyr::pivot_longer(
      cols = -c(barcode_num, dplyr::all_of(var_testada)),
      names_to = "metrica",
      values_to = "valor"
    ) |>
    dplyr::mutate(
      # Nova Ordem: % Mapped, Mapping Q, Base Q, Depth, Coverage
      metrica_label = factor(metrica,
                             levels = c("reads_mapeadas_percent", "map_q_major_contig", "base_q_major_contig", "depth_major_contig", "cov_major_contig"),
                             labels = c("% Mapped", "Mapping Q", "Base Q", "Depth", "Coverage"))
    )

  p3 <- ggplot2::ggplot(df_p3, ggplot2::aes(x = valor, y = barcode_num)) +
    ggplot2::geom_line(ggplot2::aes(group = barcode_num), linetype = "dashed", color = "gray70") +
    ggplot2::geom_point(
      ggplot2::aes(fill = .data[[var_testada]]),
      shape = 21, color = "black", stroke = 0.4, size = 2.5, alpha = 0.7
    ) +
    ggplot2::facet_wrap(~metrica_label, scales = "free_x", nrow = 1) +
    paleta_fill + tema_npg + escala_x_limpa +
    ggplot2::labs(title = "C. Mapping & Alignment Quality", x = NULL, y = "Barcode")

  # =========================================================================
  # SALVAMENTO AUTOMÁTICO
  # =========================================================================
  altura_dinamica <- max(8.27, (n_barcodes * 0.2) + 2.5)
  largura_a4 <- 11.69
  pasta_downloads <- file.path("~", "Downloads")

  ggplot2::ggsave(filename = file.path(pasta_downloads, "Painel_A_Input_Reads.png"),
                  plot = p1, width = largura_a4, height = altura_dinamica, dpi = 300, bg = "white")

  ggplot2::ggsave(filename = file.path(pasta_downloads, "Painel_B_Assembly.png"),
                  plot = p2, width = largura_a4, height = altura_dinamica, dpi = 300, bg = "white")

  ggplot2::ggsave(filename = file.path(pasta_downloads, "Painel_C_Mapping.png"),
                  plot = p3, width = largura_a4, height = altura_dinamica, dpi = 300, bg = "white")

  message("Sucesso! As três imagens foram salvas na resolução 300dpi em: ", pasta_downloads)

  return(invisible(list(reads = p1, assembly = p2, mapping = p3)))
}
