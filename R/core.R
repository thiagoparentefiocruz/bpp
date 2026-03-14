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
plot_filtering <- function(dados, aes_vars = NULL, var_start = "reads_brutas", var_end = "reads_usadas") {

  # Base do gráfico usando as variáveis dinâmicas
  p <- ggplot2::ggplot(dados) +
    # A barra do halter conectando as duas variáveis
    ggplot2::geom_segment(
      ggplot2::aes(
        x = .data[[var_start]],
        xend = .data[[var_end]],
        y = barcode,
        yend = barcode
      ),
      color = "gray70", linewidth = 1.5
    ) +
    # O peso inicial
    ggplot2::geom_point(
      ggplot2::aes(x = .data[[var_start]], y = barcode, color = "Início"),
      size = 4
    ) +
    # O peso final
    ggplot2::geom_point(
      ggplot2::aes(x = .data[[var_end]], y = barcode, color = "Fim"),
      size = 4
    ) +
    ggplot2::scale_color_manual(
      name = "Estágio",
      values = c("Início" = "#f8766d", "Fim" = "#00bfc4") # Cores salmão e azul piscina
    ) +
    ggplot2::labs(
      title = "Dumbbell Plot de Transição",
      subtitle = paste("Comparando", var_start, "vs", var_end),
      x = "Valor",
      y = "Barcode"
    ) +
    ggplot2::theme_minimal()

  # Adiciona os painéis (facets) se o usuário pedir (ex: min_length ou grupo)
  if (!is.null(aes_vars)) {
    p <- p + ggplot2::facet_wrap(ggplot2::syms(aes_vars), scales = "free_y")
  }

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
