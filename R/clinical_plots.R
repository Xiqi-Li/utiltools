#' plot_swimmer
#'
#' Produce a per-patient swimmer plot from a clinical data.frame.
#' Layers are added only when the corresponding column argument is supplied.
#'
#' @param df data.frame. One row per patient.
#' @param patient_id_col character. Column holding patient identifiers.
#' @param cohort_col character or NULL. Column for cohort grouping (brackets + labels).
#'   NULL → all patients in one block with no bracket.
#' @param os_weeks_col character. REQUIRED. Duration from treatment start to
#'   last follow-up or death (weeks). Drives the grey OS bar length and patient ordering.
#' @param pfs_weeks_col character or NULL. Duration from treatment start to first
#'   documented progression or last response assessment (weeks). Used as the x
#'   position of the response/progression marker when the patient progressed.
#' @param treatment_weeks_col character or NULL. Duration on treatment (weeks).
#'   Draws a filled overlay bar from 0 to this value.
#' @param vital_status_col character or NULL. Column containing alive/deceased labels.
#'   Draws an end-cap symbol (× for alive, ● for deceased) at the OS bar end.
#' @param alive_value character. Value in \code{vital_status_col} meaning alive.
#' @param deceased_value character. Value in \code{vital_status_col} meaning deceased.
#' @param best_response_col character or NULL. Column with best-response category
#'   (e.g. irCR/irPR/irSD/irPD or CR/PR/SD/PD). Draws a shape at the response
#'   marker x position, filled by response category.
#' @param response_levels character or NULL. Ordered factor levels for
#'   \code{best_response_col}. NULL → detected automatically from data.
#' @param response_colors named character or NULL. Fill colours keyed by response
#'   level. NULL → built-in palette covering irCR/irPR/irSD/irPD and CR/PR/SD/PD.
#' @param progressed_col character or NULL. Column with progression flag
#'   (e.g. "Yes"/"No"). When provided, the response marker shape encodes
#'   progression status (diamond = progressed, triangle = no progression), and
#'   \code{pfs_weeks_col} is used for the marker x position when the patient
#'   progressed.
#' @param progressed_value character. Value in \code{progressed_col} meaning
#'   the patient progressed.
#' @param clinical_benefit_col character or NULL. Column with clinical-benefit
#'   category (e.g. CB/NCB). Draws a filled square to the left of the OS bar.
#'   NULL → omitted.
#' @param cb_value character. Value meaning clinical benefit.
#' @param ncb_value character. Value meaning no clinical benefit.
#' @param cb_only logical. If TRUE, filter to \code{cb_value} patients only.
#' @param arrow_len numeric. Arrow extension length (weeks) drawn for alive
#'   patients still on treatment at the cutoff date (requires both
#'   \code{vital_status_col} and \code{treatment_weeks_col}).
#' @param bar_half numeric. Half-height of each patient bar (y-axis units).
#'
#' @return ggplot object.
#' @export
plot_swimmer <- function(
  df,
  patient_id_col       = "Patient_ID",
  cohort_col           = NULL,
  os_weeks_col,
  pfs_weeks_col        = NULL,
  treatment_weeks_col  = NULL,
  vital_status_col     = NULL,
  alive_value          = "Alive",
  deceased_value       = "Deceased",
  best_response_col    = NULL,
  response_levels      = NULL,
  response_colors      = NULL,
  progressed_col       = NULL,
  progressed_value     = "Yes",
  clinical_benefit_col = NULL,
  cb_value             = "CB",
  ncb_value            = "NCB",
  cb_only              = FALSE,
  arrow_len            = 2,
  bar_half             = 0.30
) {
  # ── 0. Validate ───────────────────────────────────────────────────────────────
  stopifnot(
    "`df` must be a data.frame"         = is.data.frame(df),
    "`patient_id_col` not in df"        = patient_id_col %in% names(df),
    "`os_weeks_col` not in df"          = os_weeks_col %in% names(df)
  )
  for (col in c(cohort_col, pfs_weeks_col, treatment_weeks_col,
                vital_status_col, best_response_col, progressed_col,
                clinical_benefit_col)) {
    if (!is.null(col))
      stopifnot(paste(col, "not found in df") = col %in% names(df))
  }

  # ── 1. Coerce types ──────────────────────────────────────────────────────────
  df[[patient_id_col]] <- as.character(df[[patient_id_col]])
  df[[os_weeks_col]]   <- suppressWarnings(as.numeric(df[[os_weeks_col]]))
  if (!is.null(pfs_weeks_col))
    df[[pfs_weeks_col]] <- suppressWarnings(as.numeric(df[[pfs_weeks_col]]))
  if (!is.null(treatment_weeks_col))
    df[[treatment_weeks_col]] <- suppressWarnings(as.numeric(df[[treatment_weeks_col]]))

  if (!is.null(progressed_col)) {
    df$.prog_flag <- dplyr::case_when(
      toupper(as.character(df[[progressed_col]])) %in%
        c("YES", "Y", "TRUE", "1") ~ "Yes",
      toupper(as.character(df[[progressed_col]])) %in%
        c("NO",  "N", "FALSE", "0") ~ "No",
      TRUE ~ NA_character_
    )
  }
  if (!is.null(vital_status_col)) {
    df$.vital <- dplyr::case_when(
      df[[vital_status_col]] == alive_value    ~ "Alive",
      df[[vital_status_col]] == deceased_value ~ "Deceased",
      TRUE ~ NA_character_
    )
  }

  # ── 2. Filter ─────────────────────────────────────────────────────────────────
  df <- df[!is.na(df[[os_weeks_col]]), , drop = FALSE]
  if (cb_only && !is.null(clinical_benefit_col)) {
    keep <- !is.na(df[[clinical_benefit_col]]) &
      df[[clinical_benefit_col]] == cb_value
    df <- df[keep, , drop = FALSE]
  }
  if (nrow(df) == 0L) stop("No rows remain after filtering.")

  # ── 3. Ordering key ──────────────────────────────────────────────────────────
  if (!is.null(progressed_col) && !is.null(pfs_weeks_col)) {
    progressed <- !is.na(df$.prog_flag) & df$.prog_flag == "Yes" &
      !is.na(df[[pfs_weeks_col]])
    df$.order_wks <- dplyr::if_else(progressed, df[[pfs_weeks_col]], df[[os_weeks_col]])
  } else {
    df$.order_wks <- df[[os_weeks_col]]
  }

  # ── 4. Layout: y indices ──────────────────────────────────────────────────────
  left_pad <- max(6, 0.06 * max(df[[os_weeks_col]], na.rm = TRUE))

  if (!is.null(cohort_col)) {
    df$.cohort <- as.character(df[[cohort_col]])
    cohort_blocks <- df %>%
      dplyr::group_by(.cohort) %>%
      dplyr::summarise(
        block_n     = dplyr::n(),
        first_order = min(.order_wks, na.rm = TRUE),
        .groups     = "drop"
      ) %>%
      dplyr::arrange(first_order) %>%
      dplyr::mutate(block_offset = cumsum(dplyr::lag(block_n, default = 0L)))

    df <- df %>%
      dplyr::left_join(
        dplyr::select(cohort_blocks, .cohort, block_offset),
        by = ".cohort"
      ) %>%
      dplyr::group_by(.cohort) %>%
      dplyr::arrange(.order_wks, .by_group = TRUE) %>%
      dplyr::mutate(.y = block_offset + dplyr::row_number()) %>%
      dplyr::ungroup()

    cohort_labels <- df %>%
      dplyr::group_by(.cohort) %>%
      dplyr::summarise(.y_lab = (min(.y) + max(.y)) / 2, .groups = "drop")

    bracket_pad  <- bar_half
    bracket_x    <- -left_pad * 0.98
    bracket_tick <- left_pad * 0.50
    brackets_df <- df %>%
      dplyr::group_by(.cohort) %>%
      dplyr::summarise(
        y_min = min(.y) - bracket_pad,
        y_max = max(.y) + bracket_pad,
        .groups = "drop"
      ) %>%
      dplyr::mutate(x_vert = bracket_x, x_tick = bracket_x + bracket_tick)
  } else {
    df <- df %>%
      dplyr::arrange(.order_wks) %>%
      dplyr::mutate(.y = dplyr::row_number())
    cohort_labels <- NULL
    brackets_df   <- NULL
    left_pad      <- 0
  }

  df$.pid_label <- sub("^pt_", "", df[[patient_id_col]])

  # ── 5. Event tables ───────────────────────────────────────────────────────────
  # Response marker x position
  if (!is.null(best_response_col)) {
    resp_x_src <- if (!is.null(treatment_weeks_col)) treatment_weeks_col else os_weeks_col
    if (!is.null(progressed_col) && !is.null(pfs_weeks_col)) {
      progressed <- !is.na(df$.prog_flag) & df$.prog_flag == "Yes"
      df$.resp_x <- dplyr::if_else(progressed, df[[pfs_weeks_col]], df[[resp_x_src]])
    } else {
      df$.resp_x <- df[[resp_x_src]]
    }

    resp_events <- df[!is.na(df[[best_response_col]]) & !is.na(df$.resp_x), , drop = FALSE]

    if (!is.null(progressed_col)) {
      resp_events <- resp_events[!is.na(resp_events$.prog_flag), , drop = FALSE]
      resp_events$.prog_label <- dplyr::if_else(
        resp_events$.prog_flag == "Yes", "Progressed", "No progression"
      )
    }

    # Build response color palette
    obs_levels <- sort(unique(resp_events[[best_response_col]]))
    if (is.null(response_levels)) response_levels <- obs_levels
    default_palette <- c(
      irCR = "white",  CR = "white",
      irPR = "#6AA000", PR = "#6AA000",
      irSD = "#00A4CE", SD = "#00A4CE",
      irPD = "#B974DF", PD = "#B974DF",
      `clinical PD` = "#E264A7", NE = "grey50"
    )
    if (is.null(response_colors)) {
      response_colors <- default_palette[names(default_palette) %in% response_levels]
      missing_lvls <- setdiff(response_levels, names(response_colors))
      if (length(missing_lvls)) {
        extra <- grDevices::hcl.colors(length(missing_lvls), palette = "Dark2")
        names(extra) <- missing_lvls
        response_colors <- c(response_colors, extra)
      }
    }
    response_levels <- intersect(
      c(names(response_colors), response_levels),
      response_levels
    )
    resp_events[[best_response_col]] <- factor(
      resp_events[[best_response_col]], levels = response_levels
    )
  } else {
    resp_events <- NULL
  }

  # Outcome end-cap
  censor_df <- NULL
  if (!is.null(vital_status_col)) {
    censor_df <- df[!is.na(df$.vital), , drop = FALSE]
    censor_df <- data.frame(
      .y      = censor_df$.y,
      .end_x  = censor_df[[os_weeks_col]],
      .censor = censor_df$.vital,
      stringsAsFactors = FALSE
    )
  }

  # CB/NCB square
  cb_square <- NULL
  if (!is.null(clinical_benefit_col)) {
    cb_sq_x <- if (!is.null(cohort_col)) -min(3, left_pad / 3) else -1.5
    cb_sq_df <- df[!is.na(df[[clinical_benefit_col]]), , drop = FALSE]
    cb_square <- data.frame(
      .y      = cb_sq_df$.y,
      .cb_x   = cb_sq_x,
      .cb_val = factor(cb_sq_df[[clinical_benefit_col]]),
      stringsAsFactors = FALSE
    )
  }

  # Arrow: alive and still on treatment at cutoff
  alive_on_treatment <- NULL
  if (!is.null(vital_status_col) && !is.null(treatment_weeks_col)) {
    aot <- df[
      !is.na(df$.vital) &
      df$.vital == "Alive" &
      (is.na(df[[treatment_weeks_col]]) |
       df[[treatment_weeks_col]] >= (df[[os_weeks_col]] - 0.5)),
    , drop = FALSE]
    if (nrow(aot) > 0L) {
      alive_on_treatment <- data.frame(
        .y = aot$.y,
        x0 = aot[[os_weeks_col]],
        x1 = aot[[os_weeks_col]] + arrow_len,
        stringsAsFactors = FALSE
      )
    }
  }

  # ── 6. Aesthetics ─────────────────────────────────────────────────────────────
  treatment_color <- "#868c96"
  censor_shapes   <- c(Alive = 4, Deceased = 16)
  censor_colors   <- c(Alive = "black", Deceased = "black")
  cb_fills        <- stats::setNames(c("#fc9696", "deepskyblue"), c(cb_value, ncb_value))
  prog_shapes     <- c(Progressed = 23, `No progression` = 24)

  # ── 7. Build plot ─────────────────────────────────────────────────────────────
  x_max     <- max(df[[os_weeks_col]], na.rm = TRUE)
  x_lim_max <- x_max + arrow_len + 3
  x_lim_min <- if (!is.null(cohort_col)) -left_pad else -3

  p <- ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = df,
      ggplot2::aes(
        xmin = 0, xmax = .data[[os_weeks_col]],
        ymin = .y - bar_half, ymax = .y + bar_half
      ),
      fill = "grey80", color = "grey55", linewidth = 0.4
    )

  # Treatment overlay
  if (!is.null(treatment_weeks_col)) {
    df_trt <- df[!is.na(df[[treatment_weeks_col]]), , drop = FALSE]
    p <- p +
      ggplot2::geom_rect(
        data = df_trt,
        ggplot2::aes(
          xmin = 0, xmax = .data[[treatment_weeks_col]],
          ymin = .y - bar_half, ymax = .y + bar_half,
          fill = "treatment"
        ),
        color = NA
      ) +
      ggplot2::scale_fill_manual(
        values = c(treatment = treatment_color), name = "Treatment"
      ) +
      ggnewscale::new_scale_fill()
  }

  # CB/NCB square
  if (!is.null(cb_square) && nrow(cb_square) > 0L) {
    p <- p +
      ggplot2::geom_point(
        data = cb_square,
        ggplot2::aes(x = .cb_x, y = .y, fill = .cb_val),
        shape = 22, size = 3.8, stroke = 0.7, color = "black"
      ) +
      ggplot2::scale_fill_manual(values = cb_fills, name = col_label(clinical_benefit_col)) +
      ggnewscale::new_scale_fill()
  }

  # Response marker
  if (!is.null(resp_events) && nrow(resp_events) > 0L) {
    if (!is.null(progressed_col) && ".prog_label" %in% names(resp_events)) {
      p <- p +
        ggplot2::geom_point(
          data = resp_events,
          ggplot2::aes(
            x = .resp_x, y = .y,
            fill = .data[[best_response_col]],
            shape = .prog_label
          ),
          size = 3.6, stroke = 0.9, color = "black"
        ) +
        ggplot2::scale_fill_manual(
          values = response_colors, name = col_label(best_response_col), drop = FALSE
        ) +
        ggplot2::scale_shape_manual(values = prog_shapes, name = col_label(progressed_col)) +
        ggplot2::guides(
          fill  = ggplot2::guide_legend(
            order = 3,
            override.aes = list(shape = 22, size = 4, color = "black", stroke = 0.9)
          ),
          shape = ggplot2::guide_legend(
            order = 4,
            override.aes = list(fill = "grey80", color = "black", size = 4, stroke = 0.9)
          )
        )
    } else {
      p <- p +
        ggplot2::geom_point(
          data = resp_events,
          ggplot2::aes(x = .resp_x, y = .y, fill = .data[[best_response_col]]),
          shape = 23, size = 3.4, stroke = 0.9, color = "black"
        ) +
        ggplot2::scale_fill_manual(
          values = response_colors, name = col_label(best_response_col), drop = FALSE
        ) +
        ggplot2::guides(
          fill = ggplot2::guide_legend(
            order = 3,
            override.aes = list(shape = 22, size = 4, color = "black", stroke = 0.9)
          )
        )
    }
  }

  # Outcome end-cap (new shape + color scales after fill resets)
  if (!is.null(censor_df) && nrow(censor_df) > 0L) {
    p <- p +
      ggnewscale::new_scale("shape") +
      ggnewscale::new_scale_color() +
      ggplot2::geom_point(
        data = censor_df,
        ggplot2::aes(x = .end_x, y = .y, shape = .censor, color = .censor),
        size = 3.4, stroke = 0.9
      ) +
      ggplot2::scale_shape_manual(values = censor_shapes, name = "Outcome") +
      ggplot2::scale_color_manual(values = censor_colors, name = "Outcome")
  }

  # Arrow (alive + on-treatment)
  if (!is.null(alive_on_treatment) && nrow(alive_on_treatment) > 0L) {
    p <- p +
      ggplot2::geom_segment(
        data = alive_on_treatment,
        ggplot2::aes(x = x0, xend = x1, y = .y, yend = .y),
        arrow = grid::arrow(length = grid::unit(0.18, "cm"), type = "closed"),
        color = "grey40", linewidth = 1
      )
  }

  # Vital status label (right of bar)
  if (!is.null(vital_status_col)) {
    df_status <- df[!is.na(df$.vital), , drop = FALSE]
    if (nrow(df_status) > 0L) {
      p <- p +
        ggplot2::geom_text(
          data = df_status,
          ggplot2::aes(x = .data[[os_weeks_col]] + 2, y = .y, label = .vital),
          hjust = 0, size = 3, color = "grey25", check_overlap = TRUE
        )
    }
  }

  # Cohort labels and brackets
  if (!is.null(cohort_col) && !is.null(cohort_labels)) {
    p <- p +
      ggplot2::geom_text(
        data = cohort_labels,
        ggplot2::aes(x = -left_pad * 0.9, y = .y_lab, label = .cohort),
        hjust = 0, size = 4.2, fontface = "bold"
      ) +
      ggplot2::geom_segment(
        data = brackets_df,
        ggplot2::aes(x = x_vert, xend = x_vert, y = y_min, yend = y_max),
        linewidth = 1.0, color = "black"
      ) +
      ggplot2::geom_segment(
        data = brackets_df,
        ggplot2::aes(x = x_vert, xend = x_tick, y = y_max, yend = y_max),
        linewidth = 1.0, color = "black"
      ) +
      ggplot2::geom_segment(
        data = brackets_df,
        ggplot2::aes(x = x_vert, xend = x_tick, y = y_min, yend = y_min),
        linewidth = 1.0, color = "black"
      )
  }

  # ── 8. Scales and theme ───────────────────────────────────────────────────────
  p +
    ggplot2::scale_y_continuous(
      name   = "Patient",
      breaks = df$.y,
      labels = df$.pid_label,
      expand = ggplot2::expansion(mult = c(0.02, 0.02))
    ) +
    ggplot2::scale_x_continuous(
      name   = "Time since commencement of therapy (weeks)",
      limits = c(x_lim_min, x_lim_max),
      expand = ggplot2::expansion(mult = c(0.01, 0.05))
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      legend.position    = "right",
      plot.margin        = ggplot2::margin(
        5.5, 30, 5.5, if (!is.null(cohort_col)) 40 else 10
      )
    )
}
