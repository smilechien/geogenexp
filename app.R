# app.R
# Flexible GEO / CSV visual dashboard
#
# Added / revised features:
# 1) Heatmap columns are ordered by Condition (Control / Case) and then SampleID.
# 2) Heatmap rows are ordered by p-value (equivalently by descending log10P).
# 3) Numeric input n (default 10) controls the top n up-regulated and top n down-regulated
#    rows used as the initial candidate set for AUC purification.
# 4) AUC purification removes one gene at a time if removing it improves the ROC AUC.
# 5) Final ROC curve is drawn with AUC and 95% CI.
# 6) A cluster dendrogram is drawn using the purified genes across the sample groups.
#
# Required packages:
# CRAN: shiny, umap, ggplot2, dplyr, ggrepel, DT, pheatmap, pROC
# Bioconductor: GEOquery, limma, Biobase, AnnotationDbi
# Optional for probe mapping: hgu133plus2.db

suppressPackageStartupMessages({
  library(shiny)
  library(GEOquery)
  library(limma)
  library(umap)
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
  library(DT)
  library(Biobase)
  library(AnnotationDbi)
  library(pheatmap)
  library(pROC)
  library(igraph)
  library(grid)
})

options(shiny.maxRequestSize = 200 * 1024^2)


# ============================================================
# Embedded REAL renderSSplot(85).R
# ============================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

# ---- device guard (robust) ---------------------------------------------------
ensure_device <- function(width = 12, height = 8, res = 144) {
  if (!is.null(grDevices::dev.list())) return(FALSE)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(filename = tempfile(fileext = ".png"),
                  width = width, height = height, units = "in", res = res)
  } else if (capabilities("png")) {
    png(filename = tempfile(fileext = ".png"),
        width = width, height = height, units = "in", res = res, type = "cairo")
  } else {
    pdf(file = tempfile(fileext = ".pdf"), width = width, height = height)
  }
  TRUE
}

# Build nodes0 if user didn't provide one
make_nodes0 <- function(sil_df, nodes = NULL) {
  if (is.data.frame(nodes) && all(c("name","carac") %in% names(nodes))) {
    dplyr::transmute(nodes,
                     name  = as.character(name),
                     carac = suppressWarnings(as.integer(carac)),
                     value = if ("value" %in% names(nodes)) as.numeric(value) else 1)
  } else {
    dplyr::transmute(sil_df,
                     name  = as.character(name),
                     carac = suppressWarnings(as.integer(carac)),
                     value = if ("value" %in% names(sil_df)) as.numeric(value) else 1)
  }
}

# ---- panel function -----------------------------------------------------------
render_panel <- function(
  sil_df,
  nodes0,
  results = NULL,                 # optional table with "OVERALL" and per-cluster rows
  res     = NULL,                 # optional list with res$W_km (weighted adjacency)
  nodes   = NULL,                 # optional nodes with value/value2 labels
  top_n   = NULL,                 # show top N rows (by value then SS). NULL = all
  font_scale = 1.30,
  aac_col = "#A23B3B",
  aac_side = c("left","right"),   # where to print AAC numbers relative to arrows
  gap_AAC_to_arrow_frac = 0.18,   # AAC ↔ arrows gap (fraction of plot width)
  gap_label_to_AAC_frac = 0.11,   # left labels ↔ AAC gap (fraction of plot width)
  neighbor_side = c("right","left"),     # which bar edge to anchor to (tip/start)
  neighbor_on_bar = TRUE,                 # <— NEW: draw label ON the colored bar
  neighbor_inset_frac_of_bar = 0.02,      # inset (as fraction of that bar's length)
  neighbor_at_bar_end = TRUE,             # ignored when neighbor_on_bar = TRUE
  neighbor_gap_frac   = 0.020,            # used only when drawing outside the bar
  footer_label = sprintf("Made at https://smilechien.shinyapps.io/zssplotauthor3/ on %s", Sys.Date()),
  footer_adj   = 0,
  footer_col   = "grey30"
) {
  aac_side <- match.arg(aac_side)
  neighbor_side <- match.arg(neighbor_side)






  # scales
  S <- function(x) x * font_scale
  labels_cex <- S(1.24); header_cex <- S(1.35); row3_cex <- S(1.20)
  over_cex <- S(1.30); right_cex <- S(1.25); aac_cex <- S(1.15)
  axis_cex <- S(1.00); title_cex <- S(1.10); footer_cex <- S(0.90)

  stopifnot(is.data.frame(sil_df), "name" %in% names(sil_df), "sil_width" %in% names(sil_df))
  if (is.null(top_n)) top_n <- nrow(sil_df)

  # helpers
  f2 <- function(x, d = 2) {
    x <- suppressWarnings(as.numeric(x))
    if (!is.finite(x)) return("")
    sprintf(paste0("%.", d, "f"), x)
  }

  clampU <- function(x, usr, pad = 0.01) {
    w <- diff(usr[1:2]); left <- usr[1] + pad*w; right <- usr[2] - pad*w
    pmax(pmin(x, right), left)
  }
  map_lwd <- function(w, lmin = 1.2, lmax = 4) {
    ifelse(!is.finite(w), 1.2, {
      w0 <- pmax(0, w); w1 <- w0 / (stats::quantile(w0, 0.95, na.rm = TRUE) + 1e-9)
      pmin(lmax, pmax(lmin, 1 + 3 * w1))
    })
  }
  measure_text_inches <- function(lbls, cex = 1) {
    out <- tryCatch(suppressWarnings(max(strwidth(as.character(lbls), units = "inches", cex = cex))),
                    error = function(e) NA_real_)
    if (is.finite(out)) out else 3
  }
  split_bold_left <- function(s) {
    m <- regexpr("\\s*\\(", s)
    if (m[1] > 0) { left <- substr(s, 1, m[1]-1); right <- substr(s, m[1], nchar(s)) } else { left <- s; right <- "" }
    list(left = left, right = right)
  }
  draw_mixed_right <- function(x, y, s, cex = labels_cex, col_left = "black", col_right = "black") {
    pr <- split_bold_left(s); wr <- strwidth(pr$right, units = "user", cex = cex, font = 1)
    text(x, y, pr$right, adj = c(1, 0.5), cex = cex, font = 1, col = col_right, xpd = NA)
    text(x - wr, y, pr$left,  adj = c(1, 0.5), cex = cex, font = 2, col = col_left,  xpd = NA)
  }
  to_user_dx <- function(dx_in) grconvertX(dx_in, "inches", "user") - grconvertX(0, "inches", "user")

  place_row_fit <- function(lbls, y, cols, cex = header_cex,
                            left_pad_in = 0.06, right_pad_in = 0.06, gap_in = 0.06,
                            max_shrink_iter = 8, shrink_factor = 0.94) {
    lbls <- as.character(lbls); cols <- rep_len(cols, length(lbls))
    usr  <- par("usr"); L <- usr[1] + to_user_dx(left_pad_in); R <- usr[2] - to_user_dx(right_pad_in)
    avail <- max(1e-6, R - L)
    cex_try <- cex; iter <- 0
    repeat {
      w_in <- strwidth(lbls, units = "inches", cex = cex_try)
      w_u  <- to_user_dx(w_in); gap_u <- to_user_dx(gap_in)
      need <- sum(w_u) + gap_u * (length(lbls) - 1)
      if (need <= avail || iter >= max_shrink_iter) break
      cex_try <- cex_try * shrink_factor; iter <- iter + 1
    }
    extra <- max(0, avail - (sum(w_u) + gap_u * (length(lbls) - 1)))
    add_per_gap <- if (length(lbls) > 1) extra / (length(lbls) - 1) else 0
    x <- numeric(length(lbls)); x[1] <- L
    for (i in seq_along(lbls)) {
      if (i > 1) x[i] <- x[i-1] + w_u[i-1] + gap_u + add_per_gap
      text(x[i], y, lbls[i], adj = 0, cex = cex_try, font = 2, col = cols[i])
    }
    invisible(x)
  }

  # optional enrichment from nodes
  if (is.data.frame(nodes) && all(c("name","value","value2","carac") %in% names(nodes))) {
    nodes$name <- as.character(nodes$name)
    k  <- if ("name2" %in% names(sil_df)) as.character(sil_df$name2) else as.character(sil_df$name)
    ix <- match(k, nodes$name)
    if (!"value"  %in% names(sil_df)) sil_df$value  <- NA_real_
    if (!"value2" %in% names(sil_df)) sil_df$value2 <- NA_real_
    if (!"carac"  %in% names(sil_df)) sil_df$carac  <- NA_integer_
    ok <- !is.na(ix)
    sil_df$value[ok]  <- nodes$value[ix[ok]]
    sil_df$value2[ok] <- nodes$value2[ix[ok]]
    sil_df$carac[ok]  <- nodes$carac[ix[ok]]
  }

  # cluster coercion + optional cols
  if ("carac" %in% names(sil_df)) {
    sil_df$carac <- suppressWarnings(as.integer(as.character(sil_df$carac)))
  } else if ("cluster" %in% names(sil_df)) {
    sil_df$carac <- suppressWarnings(as.integer(gsub("^C","", as.character(sil_df$cluster))))
  } else stop("`sil_df` needs `carac` or `cluster`.")
  opt <- c("value","value2","wsel","role","neighbor_index","neighbor_name","neighborC")
  for (cc in opt) if (!cc %in% names(sil_df)) sil_df[[cc]] <- NA

  # selection: top-N by value then SS
  TOTAL <- if (is.null(top_n)) nrow(sil_df) else as.integer(top_n)
  if (!is.finite(TOTAL) || TOTAL <= 0) TOTAL <- nrow(sil_df)
  val <- suppressWarnings(as.numeric(sil_df$value))
  ss  <- suppressWarnings(as.numeric(sil_df$sil_width))
  ord <- order(-ifelse(is.finite(val), val, -Inf),
               -ifelse(is.finite(ss),  ss,  -Inf),
               na.last = TRUE)
  sel <- utils::head(seq_len(nrow(sil_df))[ord], TOTAL)
  sil_plot <- sil_df[sel, , drop = FALSE]
  if (!nrow(sil_plot)) { plot.new(); text(0.5, 0.5, "No rows selected", cex = 1.4, font = 2, col = "red"); return(invisible()) }
  sil_plot <- sil_plot[order(sil_plot$carac,
                             -suppressWarnings(as.numeric(sil_plot$value)),
                             -suppressWarnings(as.numeric(sil_plot$sil_width)),
                             na.last = TRUE), , drop = FALSE] %>% as_tibble()


  # Safety: SSplot labels should show a non-self nearest/adjacent node.
  # If incoming sil_df still contains self-neighbors, repair them for display.
  repair_self_neighbors_for_display <- function(df, res = NULL) {
    if (!is.data.frame(df) || !all(c("name", "carac") %in% names(df))) return(df)
    df$name <- as.character(df$name)
    if (!"neighbor_name" %in% names(df)) df$neighbor_name <- NA_character_
    df$neighbor_name <- as.character(df$neighbor_name)
    bad <- is.na(df$neighbor_name) | !nzchar(df$neighbor_name) | df$neighbor_name == df$name
    if (!any(bad)) return(df)

    # Prefer a supplied weighted adjacency matrix if available.
    W <- NULL
    if (is.list(res) && !is.null(res$W_km)) W <- res$W_km
    if (is.matrix(W) && !is.null(rownames(W)) && !is.null(colnames(W))) {
      for (ii in which(bad)) {
        nm <- df$name[ii]
        if (nm %in% rownames(W)) {
          w <- suppressWarnings(as.numeric(W[nm, ]))
          names(w) <- colnames(W)
          w[names(w) == nm] <- NA_real_
          ok <- is.finite(w) & w > 0
          if (any(ok)) {
            cand <- names(w)[ok]
            ord <- order(-w[cand], cand)
            df$neighbor_name[ii] <- cand[ord[1]]
            if ("neighborC" %in% names(df)) {
              jj <- match(df$neighbor_name[ii], df$name)
              if (!is.na(jj)) df$neighborC[ii] <- df$carac[jj]
            }
          }
        }
      }
    }

    # Fallback: same cluster, non-self, highest value; then any non-self node.
    bad <- is.na(df$neighbor_name) | !nzchar(df$neighbor_name) | df$neighbor_name == df$name
    val <- if ("value" %in% names(df)) suppressWarnings(as.numeric(df$value)) else rep(1, nrow(df))
    val[!is.finite(val)] <- 1
    for (ii in which(bad)) {
      cand <- which(df$carac == df$carac[ii] & df$name != df$name[ii])
      if (!length(cand)) cand <- which(df$name != df$name[ii])
      if (length(cand)) {
        ord <- order(-val[cand], df$name[cand])
        jj <- cand[ord[1]]
        df$neighbor_name[ii] <- df$name[jj]
        if ("neighborC" %in% names(df)) df$neighborC[ii] <- df$carac[jj]
      }
    }
    df
  }
  sil_plot <- repair_self_neighbors_for_display(sil_plot, res = res)

  # ---- AAC (global + per cluster) --------------------------------------------
  base_for_aac  <- if ("value2" %in% names(sil_plot)) sil_plot$value2 else if ("value" %in% names(sil_plot)) sil_plot$value else sil_plot$sil_width
  base_for_aacv <- if ("value"  %in% names(sil_plot)) sil_plot$value  else if ("value2" %in% names(sil_plot)) sil_plot$value2 else sil_plot$sil_width

  AAC_global <- {
    v <- suppressWarnings(as.numeric(base_for_aac)); v <- v[is.finite(v)]
    if (length(v) >= 3) {
      t3 <- sort(v, TRUE)[1:3]; if (min(t3) <= 0) t3 <- t3 + abs(min(t3)) + 1e-3
      r <- (t3[1]/t3[2])/(t3[2]/t3[3]); if (is.finite(r) && r > 0) round(r/(1+r), 2) else NA_real_
    } else NA_real_
  }
  AAC_globalv <- {
    v <- suppressWarnings(as.numeric(base_for_aacv)); v <- v[is.finite(v)]
    if (length(v) >= 3) {
      t3 <- sort(v, TRUE)[1:3]; if (min(t3) <= 0) t3 <- t3 + abs(min(t3)) + 1e-3
      r <- (t3[1]/t3[2])/(t3[2]/t3[3]); if (is.finite(r) && r > 0) round(r/(1+r), 2) else NA_real_
    } else NA_real_
  }

clv <- sort(unique(na.omit(sil_df$carac))) 
aac_by_cluster <- setNames(rep(NA_real_, length(clv)), as.character(clv))

# Choose the base vector depending on which column exists
base_all <- if ("value" %in% names(sil_df)) {
  sil_df$value
} else if ("value2" %in% names(sil_df)) {
  sil_df$value2
} else {
  sil_df$sil_width
}

for (cc in clv) {
  v <- suppressWarnings(as.numeric(base_all[sil_df$carac == cc]))
  v <- v[is.finite(v)]

  if (length(v) == 1) {
    aac_by_cluster[as.character(cc)] <- 0.5

  } else if (length(v) == 2) {
    t3 <- sort(v, decreasing = TRUE)
    if (min(t3) <= 0) t3 <- t3 + abs(min(t3)) + 1e-3
    ratio <- t3[1] / t3[2]
    aac_by_cluster[as.character(cc)] <- ratio / (1 + ratio)

  } else if (length(v) >= 3) {
    t3 <- sort(v, decreasing = TRUE)[1:3]
    if (min(t3) <= 0) t3 <- t3 + abs(min(t3)) + 1e-3
    r <- (t3[1] / t3[2]) / (t3[2] / t3[3])
    if (is.finite(r) && r > 0) {
      aac_by_cluster[as.character(cc)] <- r / (1 + r)
    }
  }
}


  # ---- header / layout --------------------------------------------------------
  SS_overall <- mean(sil_df$sil_width, na.rm = TRUE)
  Qw_overall <- Qu_overall <- D_overall <- QD_overall <- Dmax_over <- QDmax_over <- NA_real_
  if (is.data.frame(results) && "Cluster" %in% names(results)) {
    pick <- function(choices){
      nm <- names(results); i <- match(tolower(choices), tolower(nm)); i <- i[!is.na(i)]; if (length(i)) nm[i[1]] else NULL
    }
    ri <- match("OVERALL", results$Cluster)
    if (is.finite(ri)) {
      cQw <- pick(c("Qw","Q_w","Qweighted","Qw_mean"))
      cQu <- pick(c("Qu","Q_u","Qunweighted","Qu_mean"))
      cSS <- pick(c("SS","Silhouette","MeanSS","AvgSS","S"))
      if (!is.null(cQw)) Qw_overall <- suppressWarnings(as.numeric(results[[cQw]][ri]))
      if (!is.null(cQu)) Qu_overall <- suppressWarnings(as.numeric(results[[cQu]][ri]))
      if (!is.null(cSS)) SS_overall <- suppressWarnings(as.numeric(results[[cSS]][ri]))
      if ("D_GiniSimpson" %in% names(results)) D_overall  <- suppressWarnings(as.numeric(results$D_GiniSimpson[ri]))
      if ("Q_over_D"      %in% names(results)) QD_overall <- suppressWarnings(as.numeric(results$Q_over_D[ri]))
      if ("OneMinus_1_over_k" %in% names(results)) Dmax_over <- suppressWarnings(as.numeric(results$OneMinus_1_over_k[ri]))
      if ("Q_over_Dmax_eff"   %in% names(results)) QDmax_over <- suppressWarnings(as.numeric(results$Q_over_Dmax_eff[ri]))
    }
  }

  build_label <- function(i){
    parts <- c(
      if ("value"  %in% names(sil_plot))  format(sil_plot$value[i],  trim = TRUE, scientific = FALSE) else NULL,
      if ("value2" %in% names(sil_plot))  sprintf("%.2f", suppressWarnings(as.numeric(sil_plot$value2[i]))) else NULL,
      f2(sil_plot$sil_width[i]),
      if ("carac"  %in% names(sil_plot)) paste0("C", sil_plot$carac[i]) else NULL
    )
    paste0(sil_plot$name[i], ifelse(is.na(sil_plot$neighborC[i]), "", paste0("#", sil_plot$neighborC[i])), " (", paste(parts, collapse = "|"), ")")
  }
  lbl <- vapply(seq_len(nrow(sil_plot)), build_label, character(1))
  dev_in <- tryCatch(grDevices::dev.size("in"), error = function(e) c(12,8))
  left_needed <- measure_text_inches(lbl, cex = labels_cex) + 0.45
  left_in <- max(0.25, min(left_needed, dev_in[1] - 3.2 - 0.8))

  arrow_center <- -0.135; arrow_half <- 0.045; arrow_shift <- 0.10
  glyph_left   <- arrow_center - arrow_half + arrow_shift
  glyph_right  <- arrow_center + arrow_half + arrow_shift
  xmin <- min(-0.55, glyph_left - 0.20); xmax <- 1.02

  has_footer <- is.character(footer_label) && nzchar(footer_label)
  par(oma = c(if (has_footer) 1.2 else 0, 0, 0, 0), family = "sans")

  # Header
  par(fig = c(0,1, 0.78,1), mai = c(0.12, left_in, 0.12, 3.2), new = FALSE, xpd = NA)
  plot.new(); plot.window(xlim = c(0,1), ylim = c(0,1))
  safe_isfin <- function(x) is.finite(x) & !is.na(x)
  if (!safe_isfin(D_overall)) {
    cc <- sil_df$carac; cc <- cc[!is.na(cc)]
    if (length(cc) > 0) { pk <- as.numeric(table(cc))/length(cc); D_overall <- 1 - sum(pk^2) }
  }
  if (!safe_isfin(Dmax_over)) {
    k <- length(unique(na.omit(sil_df$carac))); Dmax_over <- if (k >= 1) 1 - 1/k else NA_real_
  }
  if (!safe_isfin(QD_overall) && safe_isfin(Qu_overall) && safe_isfin(D_overall) && D_overall > 0) QD_overall <- Qu_overall / D_overall
  if (!safe_isfin(QDmax_over) && safe_isfin(Qu_overall) && safe_isfin(Dmax_over) && Dmax_over > 0) QDmax_over <- Qu_overall / Dmax_over

  labs1 <- c(
    paste0("D20=", f2(D_overall)),
    paste0("Q/D20=",     f2(QD_overall)),
    paste0("Qmax=1-HHI=", f2(Dmax_over)),
    paste0("Q*=Q/Qmax=",  f2(QDmax_over))
  )
  cols1 <- c("#15803d", "black", "#6b21a8", "red")
  place_row_fit(labs1, y = 0.78, cols = cols1, cex = header_cex,
                left_pad_in = 0.06, right_pad_in = 0.06, gap_in = 0.06)

  row1 <- paste0("SS=", f2(SS_overall), " | Qw=", f2(Qw_overall),
                 " | Qu=", f2(Qu_overall), " | AAC=", f2(AAC_globalv), " | AAC2=", f2(AAC_global))
  over_cex_fit <- over_cex
  suppressWarnings({
    w_in <- tryCatch(strwidth(row1, units = "inches", cex = over_cex_fit, font = 2), error = function(e) NA_real_)
    if (is.finite(w_in) && w_in > 0) {
      target_in <- max(4.0, dev_in[1] - left_in - 3.5)
      if (is.finite(target_in) && target_in > 0) {
        over_cex_fit <- min(over_cex_fit, over_cex_fit * (target_in / w_in) * 0.98)
      }
    }
  })
  text(0.5, 0.43, row1, adj = 0.5, cex = max(S(0.95), over_cex_fit), font = 2, col = "red")
  text(0.05, 0.10, "Nodes #Adj.C (Count|Edge|SS|C#) AAC  Adjecent Node #Adj.c", adj = 0.7, cex = row3_cex, font = 2)
  #text(0.30, 0.10, "AAC2",  adj = 0.5, cex = row3_cex, font = 2, col = aac_col)
  #text(0.40, 0.10, "WCD",  adj = 0.0, cex = row3_cex, font = 2)
  #text(0.55, 0.10, "adj.mC",adj = 0.0, cex = row3_cex, font = 2)
  text(0.88, 0.10, "                  (SS|Qw|Qu|n)", adj = 0, cex = row3_cex, font = 2)

  # Chart
  par(fig = c(0,1, 0,0.78), mai = c(0.90, left_in, 0.25, 3.2), new = TRUE, xpd = NA)
  plot.new()
  n_bar <- nrow(sil_plot); y_pos <- if (n_bar) seq_len(n_bar) else 1
  plot.window(xlim = c(xmin, xmax), ylim = c(max(y_pos) + 1, 0))
  usr <- par("usr"); dx <- diff(usr[1:2])

  if (aac_side == "right") x_AAC <- clampU(glyph_right + gap_AAC_to_arrow_frac * dx, usr) else x_AAC <- clampU(glyph_left - gap_AAC_to_arrow_frac * dx, usr)
  main_x <- clampU(x_AAC - gap_label_to_AAC_frac * dx, usr)

  # bars
  present_cl <- sort(unique(na.omit(sil_plot$carac)))
  pal <- grDevices::hcl.colors(max(1, length(present_cl)), "Set3")
  bar_cols <- pal[ as.integer(factor(sil_plot$carac, levels = present_cl)) ]
  if (n_bar) rect(0, y_pos - 0.35, sil_plot$sil_width, y_pos + 0.35, col = bar_cols, border = NA)

  # reference + axis
  abline(v = 0.70, lty = 2, col = "red", lwd = 3.2)
  axis(1, cex.axis = axis_cex)
  freq <- table(na.omit(nodes0$carac))
  C <- length(freq)
  p <- if (C) as.numeric(freq)/sum(freq) else NA
  GS <- if (C) 1 - sum(p^2) else NA_real_
  mtext("Silhouette width", side = 1, line = 2.1, cex = title_cex, font = 2)
 
 

   
 


# ensure C exists (falls back to # of unique clusters)
C <- if (exists("C")) C else length(unique(na.omit(nodes$carac)))

mtext(sprintf("(n20=%d, n=%d, v20=%d, v=%d, C#=%d, Dn(GSI:Gini-Simpson)=%.2f)",
              nrow(nodes), nrow(nodes0),
              as.integer(sum(nodes$value,  na.rm = TRUE)),
              as.integer(sum(nodes0$value, na.rm = TRUE)),
              C,  GS),
      side = 1, line = 3.0, cex = S(1.10), font = 2)




  mtext("0.7", side = 1, at = 0.70, col = "red", cex = S(1.00), font = 2, line = 0.9)

  # left labels (names + metrics), right-aligned at main_x
  build_label2 <- function(i){
    parts <- c(
      if ("value"  %in% names(sil_plot))  format(sil_plot$value[i],  trim = TRUE, scientific = FALSE) else NULL,
      if ("value2" %in% names(sil_plot))  sprintf("%.2f", suppressWarnings(as.numeric(sil_plot$value2[i]))) else NULL,
      f2(sil_plot$sil_width[i]),
      if ("carac"  %in% names(sil_plot)) paste0("C", sil_plot$carac[i]) else NULL,
       if ("nov"  %in% names(sil_plot))  format(sil_plot$nov[i],  trim = TRUE, scientific = FALSE) else NULL
    )
    paste0(sil_plot$name[i], ifelse(is.na(sil_plot$neighborC[i]), "", paste0("#", sil_plot$neighborC[i])), " (", paste(parts, collapse="|"), ")")
  }
  lab <- vapply(seq_len(n_bar), build_label2, character(1))
  par(xpd = NA); for (i in seq_along(y_pos)) draw_mixed_right(main_x, y_pos[i], lab[i], cex = labels_cex); par(xpd = FALSE)

  # WCD arrows
  par(xpd = NA)
  for (i in seq_len(n_bar)) {
    w <- suppressWarnings(as.numeric(sil_plot$wsel[i])); lw <- map_lwd(w)
    if (!is.na(sil_plot$role[i]) && sil_plot$role[i] == "leader") {
      arrows(glyph_left,  y_pos[i], glyph_right, y_pos[i], length = 0.08, angle = 18, lwd = lw, col = "#d62728", lty = 1, code = 2)
    } else if (is.finite(w)) {
      arrows(glyph_right, y_pos[i], glyph_left,  y_pos[i], length = 0.08, angle = 18, lwd = lw, col = "#1f77b4", lty = 1, code = 2)
    } else {
      arrows(glyph_left,  y_pos[i], glyph_right, y_pos[i], length = 0.08, angle = 18, lwd = 1.3, col = "grey60", lty = 3, code = 2)
    }
  }
  par(xpd = FALSE)

  # ---------- Neighbor labels ON the bars (or outside if you prefer) ----------
  # pick text color for contrast
  txt_contrast <- function(hex) {
    rgb <- grDevices::col2rgb(hex)/255
    # relative luminance
    L <- 0.2126*rgb[1,] + 0.7152*rgb[2,] + 0.0722*rgb[3,]
    ifelse(L < 0.53, "white", "black")
  }
  nn <- if ("neighbor_name" %in% names(sil_plot)) sil_plot$neighbor_name else sil_plot$name
  if ("neighborcluster" %in% names(sil_plot)) {
    nn <- ifelse(!is.na(sil_plot$neighborcluster) & nzchar(nn), sprintf("%s@%s", nn, sil_plot$neighborcluster), nn)
  }

 # Neighbor labels: RIGHT-ALIGN at the bar tip (slightly inside)
 # Neighbor labels: LEFT-ALIGN to the right of the bar tip
 # Neighbor labels: start at the bar tip (left-aligned)
 # ── Neighbor labels: snap RIGHT EDGE to the LEFT EDGE of each SS bar ─────────
 # ── Neighbor labels: start at the RIGHT edge of each SS bar ────────────────
 # ── Neighbor labels: start at the LEFT edge of each SS bar (flow right) ──
par(xpd = NA)

# Build labels
nn <- if ("neighbor_name" %in% names(sil_plot)) sil_plot$neighbor_name else sil_plot$name
if ("neighborcluster" %in% names(sil_plot)) {
  nn <- ifelse(!is.na(sil_plot$neighborcluster) & nzchar(nn),
               sprintf("%s@%s", nn, sil_plot$neighborcluster), nn)
}

# Left edge of the bar:
# - for positive SS, bars go 0 → SS  ⇒ left edge = 0
# - for negative SS, bars go SS → 0  ⇒ left edge = SS
left_edge <- pmin(0, suppressWarnings(as.numeric(sil_plot$sil_width)))

# colored relation arrows before neighbor labels
arrow_dir <- if ("role" %in% names(sil_plot)) {
  ifelse(sil_plot$role %in% c("leader","out","source"), "out",
         ifelse(sil_plot$role %in% c("follower","in","target"), "in", "both"))
} else {
  rep("both", length(y_pos))
}
arrow_sym <- ifelse(arrow_dir == "out", "→",
                    ifelse(arrow_dir == "in", "←", "↔"))
arrow_col <- ifelse(arrow_dir == "out", "red",
                    ifelse(arrow_dir == "in", "blue", "gray50"))

x_arrow <- left_edge - 0.050 * diff(par("usr")[1:2])
x_label <- left_edge - 0.006 * diff(par("usr")[1:2])

text(x = x_arrow, y = y_pos, labels = arrow_sym, adj = c(1, 0.5),
     cex = labels_cex * 0.92, col = arrow_col, xpd = NA)
text(x = x_label, y = y_pos, labels = nn, adj = c(0, 0.5),
     cex = labels_cex * 0.88, col = "black", xpd = NA)

par(xpd = FALSE)





  # ---------------------------------------------------------------------------

  # AAC at cluster leaders was removed to avoid duplicate AAC labels.
  # Cluster AAC is printed once only in the right-side per-cluster summary below.

  # right-side per-cluster summary (SS|Qw|Qu|n)
  present_cl_chr <- as.character(present_cl)
  ss_per <- setNames(rep(NA_real_, length(present_cl_chr)), present_cl_chr)
  qw_per <- qu_per <- ss_per
  if (is.data.frame(results) && "Cluster" %in% names(results)) {
    get_col <- function(choices, df){ nm <- names(df); idx <- match(tolower(choices), tolower(nm)); idx <- idx[!is.na(idx)]; if (length(idx)) nm[idx[1]] else NULL }
    cSS <- get_col(c("SS","Silhouette","MeanSS","AvgSS","S"), results)
    cQw <- get_col(c("Qw","Q_w","Qweighted","Qw_mean"), results)
    cQu <- get_col(c("Qu","Q_u","Qunweighted","Qu_mean"), results)
    key <- paste0("C", present_cl_chr); ri <- match(key, results$Cluster)
    if (!is.null(cSS)) ss_per[!is.na(ri)] <- suppressWarnings(as.numeric(results[[cSS]][ri[!is.na(ri)]]))
    if (!is.null(cQw)) qw_per[!is.na(ri)] <- suppressWarnings(as.numeric(results[[cQw]][ri[!is.na(ri)]]))
    if (!is.null(cQu)) qu_per[!is.na(ri)] <- suppressWarnings(as.numeric(results[[cQu]][ri[!is.na(ri)]]))
  }
  miss_ss <- !is.finite(ss_per)
  if (any(miss_ss)) for (cc in present_cl_chr[miss_ss]) ss_per[as.character(cc)] <- mean(sil_df$sil_width[sil_df$carac == as.integer(cc)], na.rm = TRUE)

  ### n_full <- setNames(vapply(present_cl_chr, function(cc) sum(sil_df$carac == as.integer(cc), na.rm = TRUE), integer(1)), present_cl_chr)
n_full <- setNames(
  vapply(
    present_cl_chr,
    function(cc) sum(sil_df$carac == as.integer(cc), na.rm = TRUE),
    integer(1)
  ),
  present_cl_chr
)

# force singleton-cluster SS to 0 in the right-side cluster summary
singleton_clusters <- present_cl_chr[is.finite(n_full) & (n_full <= 1L)]
if (length(singleton_clusters)) {
  ss_per[singleton_clusters] <- 0
}

by_rows <- split(seq_len(n_bar), factor(sil_plot$carac, levels = as.integer(present_cl_chr)))
  mid_y <- vapply(by_rows, function(ix) mean(y_pos[ix], na.rm = TRUE), numeric(1))

  cexs <- S(1.20)
  width_in <- function(txt) strwidth(txt, units = "inches", cex = cexs)
  make_str <- function(cc){
    aacv <- suppressWarnings(as.numeric(aac_by_cluster[as.character(cc)]))
    list(
      cl  = "",
      aac = if (is.finite(aacv)) sprintf("%.2f", aacv) else "0.00",
      ss  = sprintf("|SS=%s", f2(ss_per[cc])),
      qw  = if (is.finite(qw_per[cc])) sprintf("|%.2f", qw_per[cc]) else "|0.00",
      qu  = if (is.finite(qu_per[cc])) sprintf("|%.2f", qu_per[cc]) else "|0.00",
      n   = sprintf("|n=%d", n_full[cc]))
  }
  all_str <- lapply(present_cl_chr, make_str)
  max_w <- list(
    cl  = max(vapply(all_str, function(s) width_in(s$cl),  numeric(1))),
    aac = max(vapply(all_str, function(s) width_in(s$aac), numeric(1))),
    ss  = max(vapply(all_str, function(s) width_in(s$ss),  numeric(1))),
    qw  = max(vapply(all_str, function(s) width_in(s$qw),  numeric(1))),
    qu  = max(vapply(all_str, function(s) width_in(s$qu),  numeric(1))),
    n   = max(vapply(all_str, function(s) width_in(s$n),   numeric(1)))
  )
  gap_in <- 0.10
  right_edge_in <- grconvertX(par("usr")[2], "user", "inches") + par("mai")[4] - 0.06
  x_n_in  <- right_edge_in
  x_qu_in <- x_n_in  - max_w$n   - gap_in
  x_qw_in <- x_qu_in - max_w$qu  - gap_in
  x_ss_in <- x_qw_in - max_w$qw  - gap_in
  x_n  <- grconvertX(x_n_in,  "inches", "user")
  x_Qu <- grconvertX(x_qu_in, "inches", "user")
  x_Qw <- grconvertX(x_qw_in, "inches", "user")
  x_SS <- grconvertX(x_ss_in, "inches", "user")

  # place cluster number and AAC into the space between cluster-number area and SS bars
  x_bar_left <- 0
  xr <- diff(par("usr")[1:2])
  x_CL  <- x_bar_left - 0.22 * xr
  x_AAC <- x_bar_left - 0.08 * xr

  par(xpd = NA)
  for (ii in seq_along(present_cl_chr)) {
    cc <- present_cl_chr[ii]; yy <- mid_y[ii]; s <- make_str(cc)
    text(x_CL,  yy, s$cl,  adj = c(1, 0.5), cex = cexs, font = 2, col = "black")
    text(x_AAC, yy, s$aac, adj = c(1, 0.5), cex = cexs, font = 2, col = aac_col)
    text(x_SS,  yy, s$ss,  adj = c(1, 0.5), cex = cexs, font = 2, col = "red")
    text(x_Qw,  yy, s$qw,  adj = c(1, 0.5), cex = cexs, font = 2, col = "red")
    text(x_Qu,  yy, s$qu,  adj = c(1, 0.5), cex = cexs, font = 2, col = "blue")
    text(x_n,   yy, s$n,   adj = c(1, 0.5), cex = cexs, font = 2, col = "red")
  }
  par(xpd = FALSE)

  if (has_footer) mtext(footer_label, side = 1, outer = TRUE, line = 0.1, adj = footer_adj, cex = footer_cex, col = footer_col, font = 2)

  invisible(TRUE)
}



#
# Disable the example/demo code that follows.  When renderSSplot.R is sourced
# inside the Shiny application, executing this block would overwrite or
# conflict with application-provided variables (e.g. `sil_df`) and generate
# unintended plots or side effects.  To prevent that, we wrap the entire
# demonstration code in `if (FALSE)` so it never runs at runtime.
if (FALSE) {

# ── DEMO DATA (only if you don't already have `sil_df`) ───────────────────────
if (!exists("sil_df", inherits = TRUE)) {
  set.seed(1); n <- 20; cl <- rep(1:5, length.out = n)
  nm <-  sil_df$name
  sil_df <- tibble(
    name = nm,
    sil_width = round(runif(n, 0.2, 0.95), 2),
    carac = cl,
    value = round(runif(n, 0.4, 2.0), 2),
    value2 = round(runif(n, 5, 50), 1),
    wsel = runif(n, 0, 5),
    role = ifelse(!duplicated(cl), "leader", NA),
    neighbor_index = sample(seq_len(n), n, replace = TRUE),
    neighbor_name  = sample(nm, n, replace = TRUE),
    neighborC = sample(1:length(unique(sil_df$cluster)), n, replace = TRUE)
  )
  results <- tibble(
    Cluster = c("OVERALL", paste0("C", sort(unique(cl)))),
    SS = c(mean(sil_df$sil_width), tapply(sil_df$sil_width, sil_df$carac, mean)),
    Qw = runif(1 + length(unique(cl)), 0.6, 0.9),
    Qu = runif(1 + length(unique(cl)), 0.6, 0.9),
    D_GiniSimpson = c(0.76, rep(NA, length(unique(cl)))),
    Q_over_D      = c(1.00, rep(NA, length(unique(cl)))),
    OneMinus_1_over_k = c(0.80, rep(NA, length(unique(cl)))),
    Q_over_Dmax_eff   = c(NA,  rep(NA, length(unique(cl))))
  )
  W <- matrix(runif(n*n, 0, 1), n, n); W <- (W + t(W))/2; diag(W) <- 0
  rownames(W) <- colnames(W) <- sil_df$name
  res <- list(W_km = W)
}

## The following block was originally used for on-screen preview and saving a
## demonstration silhouette plot when sourcing this file directly. When this
## file is sourced within a Shiny app or other non-interactive context,
## executing this code can lead to unwanted side effects (for example, saving
## files to the working directory or attempting to open image viewers). To
## avoid these issues, the entire block is guarded behind an `if (FALSE)` so
## that it never runs automatically. If you wish to preview the panel
## manually, change `FALSE` to `TRUE` and source the file interactively.
if (FALSE) {
  # Build nodes0 if needed
  if (!exists("nodes0", inherits = TRUE)) nodes0 <- make_nodes0(sil_df, if (exists("nodes")) nodes else NULL)

  # ── On-screen preview ----------------------------------------------------------
  opened <- ensure_device()
  par(family = "sans")
  render_panel(
    sil_df   = sil_df,
    nodes0   = nodes0,
    results  = if (exists("results")) results else NULL,
    res      = if (exists("res")) res else NULL,
    nodes    = if (exists("nodes")) nodes else NULL,
    top_n    = nrow(sil_df),
    aac_col  = "#A23B3B",
    aac_side = "left",
    neighbor_side = "right",     # anchor at bar tip
    neighbor_on_bar = TRUE       # <— draw ON the bar
  )
  if (opened) dev.off()

  # ── Save PNG -------------------------------------------------------------------
  outfile <- file.path(getwd(), "silhouette_panel.png")
  H <- 3 + 0.28 * nrow(sil_df)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(outfile, width = 12, height = H, units = "in", res = 150)
  } else {
    png(outfile, width = 12, height = H, units = "in", res = 150, type = "cairo")
  }
  par(family = "sans")
  render_panel(
    sil_df   = sil_df,
    nodes0   = nodes0,
    results  = if (exists("results")) results else NULL,
    res      = if (exists("res")) res else NULL,
    nodes    = if (exists("nodes")) nodes else NULL,
    top_n    = nrow(sil_df),
    aac_col  = "#A23B3B",
    aac_side = "left",
    neighbor_side = "right",
    neighbor_on_bar = TRUE,
    neighbor_inset_frac_of_bar = 0.03,  # a little inset from the tip
    footer_adj = 0
  )
  dev.off()
  cat("Saved PNG to:", normalizePath(outfile, winslash = "/"), "\n")
  if (.Platform$OS.type == "windows") try(shell.exec(normalizePath(outfile)), silent = TRUE)
}

# Close the disabled example code
}


# ============================================================
# Embedded REAL kano(66).R
# ============================================================
# kano_Astyle_purple_aligned_axes_tangent.R
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
})

`%||%` <- function(a,b){ if (!is.null(a)) a else b }


.safe_num <- function(x) suppressWarnings(as.numeric(x))

plot_kano_real <- function(nodes, edges = NULL,
                           title_txt = "Kano-inspired performance plot",
                           visual_ratio = 1/1.5,
                           label_size = 4){

  nodes <- as.data.frame(nodes, stringsAsFactors = FALSE)
  need_cols <- c("name","value","value2","carac")
  miss <- setdiff(need_cols, names(nodes))
  if (length(miss) > 0) stop("nodes missing: ", paste(miss, collapse = ", "))

  nodes$value  <- .safe_num(nodes$value)
  nodes$value2 <- .safe_num(nodes$value2)
  nodes <- nodes[is.finite(nodes$value) & is.finite(nodes$value2), , drop = FALSE]
  if (nrow(nodes) < 2) stop("Not enough valid nodes.")

  nodes$carac <- as.factor(nodes$carac)

  # deterministic cluster colors
  lev <- levels(nodes$carac)
  pal <- grDevices::hcl.colors(max(3, length(lev)), "Dark 3")
  color_mapping <- setNames(pal[seq_along(lev)], lev)
  nodes$fill_col <- unname(color_mapping[as.character(nodes$carac)])

  # bubble size
  nodes$size_plot <- sqrt(pmax(nodes$value, 0))
  min_pos <- suppressWarnings(min(nodes$size_plot[nodes$size_plot > 0], na.rm = TRUE))
  if (!is.finite(min_pos)) min_pos <- 0.05
  nodes$size_plot[nodes$size_plot <= 0] <- min_pos

  # center (mean; keep consistent with your current Kano definition)
  mean_x <- mean(nodes$value2, na.rm = TRUE)
  mean_y <- mean(nodes$value,  na.rm = TRUE)

  # limits
  max_x <- max(nodes$value2, na.rm = TRUE)
  min_x <- min(nodes$value2, na.rm = TRUE)
  max_y <- max(nodes$value,  na.rm = TRUE)
  min_y <- min(nodes$value,  na.rm = TRUE)
  dx <- max_x - min_x; if (!is.finite(dx) || dx == 0) dx <- 1
  dy <- max_y - min_y; if (!is.finite(dy) || dy == 0) dy <- 1
  expand_x <- dx * 0.12
  expand_y <- dy * 0.12

  # ---- wings (same shape as your legacy code) ----
  t <- seq(0, 1, length.out = 400)
  spread_x <- expand_x * 8
  spread_y <- expand_y * 10

  lower_curve <- data.frame(
    x = t * spread_x - spread_x/2 + mean_x,
    y = mean_y - spread_y * (1 - t)^2
  )
  upper_curve <- data.frame(
    x = -t * spread_x + spread_x/2 + mean_x,
    y = mean_y + spread_y * (1 - t)^2
  )

  # wing bounds at a given x (valid only inside wing x-range)
  .wing_bounds_at_x <- function(x){
    t1 <- (x - mean_x + spread_x/2) / spread_x
    t2 <- (spread_x/2 + mean_x - x) / spread_x
    if (!is.finite(t1) || !is.finite(t2)) return(c(NA_real_, NA_real_, FALSE))
    if (t1 < 0 || t1 > 1 || t2 < 0 || t2 > 1) return(c(NA_real_, NA_real_, FALSE))
    ylo <- mean_y - spread_y * (1 - t1)^2
    yhi <- mean_y + spread_y * (1 - t2)^2
    c(ylo, yhi, TRUE)
  }

  # ---- outer circle (pink) ----
  # define a stable outer radius from wing boundary in DISPLAY metric
  wing_dense <- rbind(lower_curve, upper_curve)
  dxv <- wing_dense$x - mean_x
  dyv <- (wing_dense$y - mean_y) * visual_ratio
  wing_outer_radius <- suppressWarnings(max(sqrt(dxv^2 + dyv^2), na.rm = TRUE))
  if (!is.finite(wing_outer_radius) || wing_outer_radius <= 0) wing_outer_radius <- max(dx, dy)

  theta <- seq(0, 2*pi, length.out = 600)
  circle_radius <- wing_outer_radius * 0.55
  circle_data <- data.frame(
    x = mean_x + circle_radius * cos(theta),
    y = mean_y + (circle_radius * sin(theta)) / visual_ratio
  )

  # ---- small hub circle (purple) ----
  # "tangent-like" visually: make it almost touch the two wings at x=mean_x, but not cross
  b0 <- .wing_bounds_at_x(mean_x)
  if (isTRUE(as.logical(b0[3]))) {
    gap_half_y <- min(abs(as.numeric(b0[2]) - mean_y), abs(mean_y - as.numeric(b0[1])))
  } else {
    gap_half_y <- spread_y * 0.25
  }
  # convert y-gap to DISPLAY radius and shrink slightly (0.97) to avoid crossing
  hub_r <- gap_half_y * visual_ratio * 0.97
  hub_r <- max(hub_r, wing_outer_radius * 0.04)
  hub_r <- min(hub_r, wing_outer_radius * 0.35)

  theta_h <- seq(0, 2*pi, length.out = 360)
  hub_circle <- data.frame(
    x = mean_x + hub_r * cos(theta_h),
    y = mean_y + (hub_r * sin(theta_h)) / (visual_ratio*1.25)
  )

  # ---- additional circle (red) : radius = 2 * inner circle ----
  hub_r2 <- hub_r * 2
  hub_r2 <- min(hub_r2, wing_outer_radius * 0.95)
  theta_h2 <- seq(0, 2*pi, length.out = 360)
  hub_circle2 <- data.frame(
    x = mean_x + hub_r2 * cos(theta_h2),
    y = mean_y + (hub_r2 * sin(theta_h2)) / (visual_ratio*1.25)
  )

  wing_poly <- rbind(upper_curve, lower_curve[rev(seq_len(nrow(lower_curve))), ])

  # ---- plot ----
  p <- ggplot(nodes, aes(x=value2, y=value)) +

    # red dotted axes through (0,0)
    geom_vline(xintercept = 0, color = "red", linetype = "dotted", linewidth = 0.9, alpha = 0.85) +
    geom_hline(yintercept = 0, color = "red", linetype = "dotted", linewidth = 0.9, alpha = 0.85) +

    geom_polygon(data=wing_poly, aes(x=x,y=y),
                 inherit.aes=FALSE, fill="lightskyblue1", alpha=.18, color=NA) +

    # purple hub circle (white cut-out + purple ring)
    geom_polygon(data=hub_circle, aes(x=x,y=y),
                 inherit.aes=FALSE, fill="white", color=NA) +
    geom_path(data=hub_circle, aes(x=x,y=y),
              inherit.aes=FALSE, color="purple", linewidth=0.2, linetype="solid") +

    geom_path(data=hub_circle2, aes(x=x,y=y),
              inherit.aes=FALSE, color="hotpink3", linewidth=0.2, linetype="solid") +

    geom_line(data=lower_curve, aes(x=x,y=y),
              inherit.aes=FALSE, color="blue", linewidth=2.3) +
    geom_line(data=upper_curve, aes(x=x,y=y),
              inherit.aes=FALSE, color="blue", linewidth=2.3) +

    geom_path(data=circle_data, aes(x=x,y=y),
              inherit.aes=FALSE, color="hotpink3", linewidth=0.2) +

    geom_point(aes(size=size_plot, fill=fill_col),
               shape=21, color="black", alpha=.9) +
    geom_text_repel(aes(label=name), size=3.2, max.overlaps=200) +

    scale_fill_identity() +
    scale_size(range=c(3,12)) +
    coord_fixed(ratio=visual_ratio, clip="off") +
    scale_x_continuous(limits=c(min_x-3*expand_x, max_x+3*expand_x)) +
    scale_y_continuous(limits=c(min_y-3*expand_y, max_y+3*expand_y)) +
    theme_minimal(base_family = "Helvetica") +
    theme(
      plot.title = element_text(size=16, face="bold", hjust=0.5),
      legend.position = "right"
    ) +
    labs(title=title_txt, x="value2", y="value")

  attr(p, "hub_radius") <- hub_r
  attr(p, "wing_outer_radius") <- wing_outer_radius
  p
}

# ---- DEMO ----
if (interactive()) {
  set.seed(2)
  demo_nodes <- data.frame(
    name  = paste0("A", 1:22),
    value = round(runif(22, -5, 55), 1),
    value2 = round(runif(22, -5, 45), 1),
    carac = sample(1:4, 22, replace = TRUE),
    stringsAsFactors = FALSE
  )
  p <- plot_kano_real(demo_nodes, title_txt = "Kano plot (red dotted axes + near-tangent hub)")
  print(p)
}


# === PATCH: strict dual-circle Kano (SS vs a*), no AAC ===
plot_kano_ss_astar <- function(nd, title_txt = "Kano: SS vs a* [PATCH]") {
  stopifnot(is.data.frame(nd))
  if (!all(c("name","ss","a_star","carac") %in% names(nd))) {
    stop("Required columns missing: name, ss, a_star, carac")
  }
  nd_kano <- nd |>
    dplyr::transmute(
      name   = name,
      value  = a_star,
      value2 = ss,
      carac  = carac
    )
  plot_kano_real(nodes = nd_kano, title_txt = title_txt)
}


# ------------------------------------------------------------------------------
# Wrapper: use plot_kano_real with arbitrary x/y columns (for app integration)
# ------------------------------------------------------------------------------
plot_kano_real_xy <- function(nodes, edges = NULL,
                             xcol = "value2", ycol = "value", sizecol = "value",
                             title_txt = "Kano plot",
                             label_size = 4,
                             xlab = NULL, ylab = NULL,
                             visual_ratio = 1/1.5) {
  df <- as.data.frame(nodes, stringsAsFactors = FALSE)
  if (!("name" %in% names(df)) && ("id" %in% names(df))) df$name <- df$id
  if (!xcol %in% names(df) || !ycol %in% names(df)) stop("plot_kano_real_xy: missing xcol/ycol in nodes")
  df$value2 <- suppressWarnings(as.numeric(df[[xcol]]))
  df$value  <- suppressWarnings(as.numeric(df[[ycol]]))
  df$size_tmp <- suppressWarnings(as.numeric(df[[sizecol]]))
  if (!is.null(xlab)) attr(df, "xlab") <- xlab
  if (!is.null(ylab)) attr(df, "ylab") <- ylab
  # plot_kano_real uses `size` from `value`; we map by setting value accordingly if needed
  df$value_for_size <- df$size_tmp
  # keep original in case
  p <- plot_kano_real(df, edges = edges, title_txt = title_txt, visual_ratio = visual_ratio, label_size = label_size)
  # adjust label size if possible (ggrepel uses fixed in plot_kano_real; we cannot perfectly scale without rewriting)
  p
}


# ------------------------------------------------------------------------------
# Compatibility wrapper (Shiny app)
# - Keeps older app.R calls working:
#     kano_plot(nodes, edges = ..., xlab = ..., ylab = ..., label_size = ...)
# ------------------------------------------------------------------------------
kano_plot <- function(nodes, edges = NULL,
                      xlab = "value2", ylab = "value",
                      label_size = 4,
                      title_txt = "Kano: value vs value2",
                      visual_ratio = 1/1.5,
                      ...) {
  # Accept legacy arguments safely (edges unused in plotting but kept for API stability)
  p <- plot_kano_real(nodes = nodes, edges = edges,
                      title_txt = title_txt,
                      visual_ratio = visual_ratio,
                      label_size = label_size)
  # Allow custom axis labels without breaking older signatures
  p <- p + ggplot2::labs(x = xlab, y = ylab)
  p
}

# ------------------------------------------------------------------------------
# Convenience: SS vs a* Kano that also accepts legacy args (ignored)
# ------------------------------------------------------------------------------
kano_plot_ss_astar <- function(nodes, edges = NULL,
                              xlab = "SS", ylab = "a*",
                              label_size = 4,
                              title_txt = "Kano: SS vs a*",
                              visual_ratio = 1/1.5,
                              ...) {
  # expects nodes contain: name, ss (or ssi/sil_width), a_star (or a_star1), carac
  nd <- as.data.frame(nodes, stringsAsFactors = FALSE)
  if (!("ss" %in% names(nd))) {
    if ("ssi" %in% names(nd)) nd$ss <- nd$ssi
    if ("sil_width" %in% names(nd)) nd$ss <- nd$sil_width
  }
  if (!("a_star" %in% names(nd))) {
    if ("a_star1" %in% names(nd)) nd$a_star <- nd$a_star1
  }
  p <- plot_kano_ss_astar(nd, title_txt = title_txt)
  p <- p + ggplot2::labs(x = xlab, y = ylab)
  p
}



`%||%` <- function(a, b) if (!is.null(a)) a else b

default_coldata_text <- "SampleID\tCondition
GSM2109532\tCase
GSM2109533\tControl
GSM2109534\tCase
GSM2109535\tControl
GSM2109536\tCase
GSM2109537\tControl
GSM2109538\tCase
GSM2109539\tControl
GSM2109540\tCase
GSM2109541\tControl
GSM2109542\tCase
GSM2109543\tControl
GSM2109544\tCase
GSM2109545\tControl
GSM2109546\tCase
GSM2109547\tControl
GSM2109548\tCase
GSM2109549\tControl
GSM2109550\tCase
GSM2109551\tControl"

gse8401_coldata_text <- "SampleID	Condition
GSM207929	Control
GSM207930	Control
GSM207931	Control
GSM207932	Control
GSM207933	Control
GSM207934	Control
GSM207935	Control
GSM207936	Control
GSM207937	Control
GSM207938	Control
GSM207939	Control
GSM207940	Control
GSM207941	Control
GSM207942	Control
GSM207943	Control
GSM207944	Control
GSM207945	Control
GSM207946	Control
GSM207947	Control
GSM207948	Control
GSM207949	Control
GSM207950	Control
GSM207951	Control
GSM207952	Control
GSM207953	Control
GSM207954	Control
GSM207955	Control
GSM207956	Control
GSM207957	Control
GSM207958	Control
GSM207959	Control
GSM207960	Case
GSM207961	Case
GSM207962	Case
GSM207963	Case
GSM207964	Case
GSM207965	Case
GSM207966	Case
GSM207967	Case
GSM207968	Case
GSM207969	Case
GSM207970	Case
GSM207971	Case
GSM207972	Case
GSM207973	Case
GSM207974	Case
GSM207975	Case
GSM207976	Case
GSM207977	Case
GSM207978	Case
GSM207979	Case
GSM207980	Case
GSM207981	Case
GSM207982	Case
GSM207983	Case
GSM207984	Case
GSM207985	Case
GSM207986	Case
GSM207987	Case
GSM207988	Case
GSM207989	Case
GSM207990	Case
GSM207991	Case
GSM207992	Case
GSM207993	Case
GSM207994	Case
GSM207995	Case
GSM207996	Case
GSM207997	Case
GSM207998	Case
GSM207999	Case
GSM208000	Case
GSM208001	Case
GSM208002	Case
GSM208003	Case
GSM208004	Case
GSM208005	Case
GSM208006	Case
GSM208007	Case
GSM208008	Case
GSM208009	Case
GSM208010	Case
GSM208011	Case"


spine_coldata_text <- "SampleID	Condition
A2020	Control
A2021	Control
A2022	Control
A2023	Control
A2014	Case
A2015	Case
A2016	Case
A2017	Case"

# Optional pasted input example.
# If the last column is named profile/group/cluster/class, rows are treated as
# samples and the numeric middle columns are transposed into expression rows.
# If the last row begins with profile/group/cluster/class, that row is used as
# sample metadata and the pasted metadata box is ignored.
default_flexible_input_text <- "name	A1	A2	A3	A4	A5
Quan_Hongchan	90	84.8	76.8	92.4	81.6
Chen_Yuxi	82.5	78.4	89.1	89.1	81.6
Kim_Mi-rae	80	67.5	72.6	76.8	75.2
Caeli_McKay	72	63	76.8	75.9	76.8
Gabriela_Agúndez	67.5	79.2	62.4	69.3	72
Andrea_Spendolini-Sirieix	76.8	62.4	64.5	60.2	81.6
Ellie_Cole	64.5	72	67.2	67.2	62.4
Alejandra_Orozco	63	64	68.8	67.2	57.6
Matsuri_Arai	63	66	65.25	65.8	54.4
Sarah_Jodoin_Di_Maria	72	64.5	56	42.05	67.2
Melissa_Wu	58.5	64	40.6	52.8	62.4
Else_Praasterink	52.2	44.8	45	57.6	50.75
profile	control	case	case	control	control"

spine_example_csv_text <- paste(c(
  "Gene,A2014,A2015,A2016,A2017,A2018,A2019,A2020,A2021,A2022,A2023",
  "U.S,180,178,226,324,347,381,369,403,430,514",
  "China,81,89,87,184,140,150,206,175,284,320",
  "Japan,23,59,74,85,112,180,206,189,214,262",
  "South Korea,39,35,79,90,70,87,119,126,101,109",
  "France,30,38,33,51,50,33,54,49,53,62",
  "Germany,15,26,21,18,37,23,41,22,44,36",
  "Italy,20,27,18,28,29,31,23,27,27,30",
  "Turkey,12,12,28,33,22,28,28,23,27,4",
  "India,2,5,4,17,2,20,20,54,26,52",
  "Canada,15,7,15,19,17,10,11,12,24,27",
  "Univ Calif San Francisco(U.S),10,18,15,31,30,18,20,20,21,22",
  "NYU(U.S),6,8,13,11,19,9,10,9,9,7",
  "Nanjing Univ(China),23,12,14,25,20,14,12,14,21,14",
  "Columbia Univ(U.S),1,0,1,5,4,8,15,28,17,32",
  "Seoul Natl Univ(South Korea),1,3,9,20,8,12,20,21,15,20",
  "Washington Univ(U.S),13,6,8,10,9,7,9,6,14,7",
  "Johns Hopkins Univ(U.S),3,0,3,14,14,12,13,17,13,13",
  "Sichuan Univ(China),6,4+B10:C29,0,8,14,9,10,8,13,17",
  "Hamamatsu Univ Sch Med(Japan),0,2,6,14,9,16,24,9,12,13",
  "Rush Univ(U.S),4,1,6,16,14,11,5,4,6,10",
  "Orthopaed Surg,102,127,165,262,233,304,320,313,346,431",
  "Orthopaed,49,63,62,95,79,88,114,108,152,191",
  "Neurosurg,56,60,71,83,70,101,95,79,123,111",
  "Med,20,13,35,50,36,46,88,97,101,101",
  "Neurol Surg,18,29,18,42,41,29,35,37,29,39",
  "Spine Surg,26,23,14,37,39,33,38,39,39,54",
  "Orthopaed & Traumatol,12,4,10,19,11,17,17,23,19,34",
  "Hosp Special Surg,3,2,9,6,9,5,14,10,13,7",
  "Spinal Surg,2,9,11,12,9,11,14,23,20,23",
  "Radiol,3,0,3,0,8,4,4,5,14,12",
  "\"Passias, Peter G.(U.S)\",0,5,9,9,26,10,20,21,29,39",
  "\"Lafage, Virginie(U.S)\",3,4,8,5,4,5,4,2,3,9",
  "\"Yagi, Mitsuru(Japan)\",4,3,3,6,7,6,5,3,2,4",
  "\"Hyun, Seung-Jae(South Korea)\",0,0,5,8,3,5,4,4,4,4",
  "\"Cho, Samuel K.(U.S)\",2,1,3,9,6,6,3,3,1,0",
  "\"Lafage, Renaud(U.S)\",0,1,2,4,1,1,6,3,11,8",
  "\"Smith, Justin S.(U.S)\",7,6,6,4,2,2,2,1,1,9",
  "\"Watanabe, Kota(Japan)\",0,0,0,0,6,6,5,6,3,3",
  "\"Kim, Han Jo(U.S)\",4,0,3,2,4,1,6,7,6,4",
  "\"Hai, Yong(China)\",0,1,0,2,5,4,0,3,4,7",
  "Eur. Spine J.,38,57,57,52,68,44,60,45,50,55",
  "SPINE,51,42,62,64,53,50,49,56,53,32",
  "J. Neurosurg.-Spine,14,26,21,32,26,40,35,33,44,40",
  "World Neurosurg.,3,1,13,22,46,57,38,27,38,39",
  "Spine Journal,18,22,18,38,25,23,22,22,15,24",
  "Spine Deform.,0,0,0,0,0,46,33,44,34,54",
  "Glob. Spine J.,0,0,0,18,11,7,12,17,36,84",
  "Clin. Spine Surg.,0,0,19,43,19,9,19,22,21,17",
  "BMC Musculoskelet. Disord.,2,1,3,6,8,8,18,34,33,22",
  "J. Orthop. Surg. Res.,4,5,1,1,9,10,15,8,12,13",
  "OUTCOMES,31,43,39,75,91,93,103,100,125,153",
  "SURGERY,38,29,49,73,76,81,91,93,114,117",
  "BALANCE,30,40,56,60,90,85,92,74,112,112",
  "FUSION,38,45,43,76,73,72,74,90,106,122",
  "SAGITTAL ALIGNMENT,20,35,46,63,80,80,92,82,102,126",
  "COMPLICATIONS,31,36,39,79,70,68,80,71,77,93",
  "PARAMETERS,27,34,34,53,67,68,71,80,92,100",
  "SCOLIOSIS,29,42,47,60,61,72,62,67,75,83",
  "SPINE,43,35,44,73,48,64,68,47,74,77",
  "ALIGNMENT,30,28,35,47,42,48,73,76,84,95",
  "Article,242,266,312,465,449,521,589,605,687,786",
  "Review,13,18,20,31,32,55,62,61,58,74",
  "Neurosciences & Neurology; Surgery,41,52,65,95,127,128,133,113,122,147",
  "Orthopedics,14,20,17,38,44,70,91,68,89,107",
  "General & Internal Medicine,3,8,16,25,13,30,26,54,48,68",
  "Orthopedics; Surgery,17,11,13,17,21,18,30,27,27,39",
  "Surgery,2,2,1,2,1,20,34,22,51,45",
  "Neurosciences & Neurology,6,10,3,11,8,17,15,23,22,25",
  "Orthopedics; Rheumatology,2,1,3,6,9,8,18,34,33,22",
  "Science & Technology - Other Topics,1,3,4,2,11,7,10,15,15,23",
  "Genetics & Heredity,6,4,4,6,8,9,9,10,10,3"
), collapse = "\n")

trim_text <- function(x) {
  x <- as.character(x)
  gsub("^\\s+|\\s+$", "", x)
}

safe_numeric_matrix <- function(x) {
  x <- as.matrix(x)
  storage.mode(x) <- "numeric"
  x
}

standardize_expression_matrix <- function(ex) {
  ex <- safe_numeric_matrix(ex)

  qx <- as.numeric(stats::quantile(ex, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE))
  log_needed <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)

  if (isTRUE(log_needed)) {
    ex[ex <= 0] <- NA_real_
    ex <- log2(ex)
  }

  ex <- ex[stats::complete.cases(ex), , drop = FALSE]
  ex <- ex[!duplicated(ex), , drop = FALSE]

  list(expr = ex, log_transformed = log_needed)
}


# -----------------------------
# Flexible pasted/uploaded input helpers
# -----------------------------
group_label_aliases <- c("profile", "group", "cluster", "class")

is_group_label_name <- function(x) {
  x <- tolower(trim_text(x))
  x <- gsub("[^a-z0-9]+", "", x)
  x %in% group_label_aliases
}

normalize_condition_labels <- function(x) {
  y <- trim_text(x)
  yl <- tolower(y)
  y[yl %in% c("case", "cases", "1", "patient", "patients")] <- "Case"
  y[yl %in% c("control", "controls", "0", "normal", "normals")] <- "Control"
  y
}

make_clean_ids <- function(x, prefix = "S") {
  x <- trim_text(x)
  x[is.na(x) | !nzchar(x)] <- paste0(prefix, seq_len(sum(is.na(x) | !nzchar(x))))
  make.unique(x)
}

as_numeric_df <- function(df) {
  out <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  out[] <- lapply(out, function(z) suppressWarnings(as.numeric(as.character(z))))
  out
}

numericish_fraction <- function(x) {
  x <- as.character(x)
  x <- trim_text(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(0)
  mean(is.finite(suppressWarnings(as.numeric(x))))
}

read_flexible_input_text_table <- function(txt) {
  txt <- trim_text(txt)
  if (!nzchar(txt)) stop("Pasted input data is empty.")

  df <- tryCatch(
    read.table(text = txt, header = TRUE, sep = "\t", quote = "", comment.char = "",
               stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )

  if (is.null(df) || ncol(df) < 2) {
    df <- tryCatch(
      read.csv(text = txt, check.names = FALSE, stringsAsFactors = FALSE),
      error = function(e) NULL
    )
  }

  if (is.null(df) || ncol(df) < 2) {
    df <- tryCatch(
      read.table(text = txt, header = TRUE, sep = "", quote = "", comment.char = "",
                 stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL
    )
  }

  if (is.null(df) || ncol(df) < 2) stop("Could not parse pasted input data.")
  names(df) <- trim_text(names(df))
  df
}

make_taaa_free_coword_result <- function(df, source_label = "Text/coword input") {
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(df) == 0 || ncol(df) == 0) stop("No text data available for co-word FLCA/TAAA analysis.")

  tokenize_one_row <- function(z) {
    z <- paste(as.character(z), collapse = " ")
    z <- gsub("[\r\n\t,;|/]+", " ", z)
    z <- gsub("[^[:alnum:]_.'-]+", " ", z)
    tok <- unlist(strsplit(z, "\\s+"), use.names = FALSE)
    tok <- trim_text(tok)
    tok <- tok[!is.na(tok) & nzchar(tok)]
    tok <- tok[nchar(tok) >= 2]
    tok <- tok[!grepl("^[-+]?[0-9]+(\\.[0-9]+)?$", tok)]
    unique(tok)
  }

  row_ids <- if (ncol(df) >= 1) make_clean_ids(as.character(df[[1]]), prefix = "Row") else paste0("Row", seq_len(nrow(df)))
  row_tokens_all <- lapply(seq_len(nrow(df)), function(i) tokenize_one_row(df[i, , drop = TRUE]))
  keep_rows <- vapply(row_tokens_all, length, integer(1)) > 0
  row_tokens <- row_tokens_all[keep_rows]
  row_ids <- row_ids[keep_rows]
  if (!length(row_tokens)) stop("No text tokens were found for co-word FLCA/TAAA analysis.")

  term_freq <- sort(table(unlist(row_tokens, use.names = FALSE)), decreasing = TRUE)
  terms <- names(term_freq)

  edge_list <- list()
  k <- 0L
  for (tok in row_tokens) {
    tok <- sort(unique(tok))
    if (length(tok) >= 2) {
      cmb <- utils::combn(tok, 2, simplify = FALSE)
      for (cc in cmb) {
        k <- k + 1L
        edge_list[[k]] <- paste(cc, collapse = "\t")
      }
    }
  }

  if (length(edge_list)) {
    edge_tab <- sort(table(unlist(edge_list, use.names = FALSE)), decreasing = TRUE)
    edge_df <- data.frame(pair = names(edge_tab), weight = as.integer(edge_tab), stringsAsFactors = FALSE)
    pair_mat <- do.call(rbind, strsplit(edge_df$pair, "\t", fixed = TRUE))
    edges <- data.frame(
      from = pair_mat[, 1],
      to = pair_mat[, 2],
      weight = edge_df$weight,
      stringsAsFactors = FALSE
    )
    g <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = data.frame(name = terms))
  } else {
    edges <- data.frame(from = character(), to = character(), weight = integer(), stringsAsFactors = FALSE)
    g <- igraph::make_empty_graph(n = length(terms), directed = FALSE)
    igraph::V(g)$name <- terms
  }

  comp <- igraph::components(g)$membership
  strength <- if (igraph::ecount(g) > 0) igraph::strength(g, weights = igraph::E(g)$weight) else setNames(rep(0, length(terms)), terms)
  term_freq_num <- as.integer(term_freq[igraph::V(g)$name])
  term_freq_num[!is.finite(term_freq_num)] <- 0

  term_df <- data.frame(
    Term = igraph::V(g)$name,
    Frequency = term_freq_num,
    Strength = as.numeric(strength[igraph::V(g)$name]),
    Component = as.integer(comp[igraph::V(g)$name]),
    stringsAsFactors = FALSE
  )

  leader_by_component <- vapply(split(term_df, term_df$Component), function(z) {
    z <- z[order(-z$Frequency, -z$Strength, z$Term), , drop = FALSE]
    z$Term[1]
  }, character(1))
  term_df$ClusterLeader <- unname(leader_by_component[as.character(term_df$Component)])
  term_df <- term_df[order(term_df$ClusterLeader, -term_df$Frequency, term_df$Term), , drop = FALSE]

  # TAAA assignment for each row/document: each row is assigned to the FLCA-like
  # cluster leader that appears most frequently among that row's tokens.
  term_to_leader <- stats::setNames(term_df$ClusterLeader, term_df$Term)
  assignment_df <- do.call(rbind, lapply(seq_along(row_tokens), function(i) {
    tok <- row_tokens[[i]]
    leaders <- as.character(term_to_leader[tok])
    leaders <- leaders[!is.na(leaders) & nzchar(leaders)]
    if (!length(leaders)) {
      leader <- NA_character_
      leader_n <- 0L
    } else {
      tb <- table(leaders)
      leader <- names(tb)[which.max(tb)]
      leader_n <- as.integer(max(tb))
    }
    data.frame(
      RowID = row_ids[i],
      TAAA_LeaderTheme = leader,
      TokenNumber = length(tok),
      LeaderTokenNumber = leader_n,
      Tokens = paste(tok, collapse = "; "),
      stringsAsFactors = FALSE
    )
  }))

  cluster_df <- assignment_df %>%
    dplyr::filter(!is.na(TAAA_LeaderTheme), nzchar(TAAA_LeaderTheme)) %>%
    dplyr::group_by(ClusterLeader = TAAA_LeaderTheme) %>%
    dplyr::summarise(
      Number = dplyr::n(),
      Rows = paste(utils::head(RowID, 20), collapse = "; "),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(Number), ClusterLeader)

  total_n <- sum(cluster_df$Number, na.rm = TRUE)
  cluster_df$Percentage <- if (total_n > 0) round(100 * cluster_df$Number / total_n, 2) else 0

  term_sum <- term_df %>%
    dplyr::group_by(ClusterLeader) %>%
    dplyr::summarise(
      TokenFrequency = sum(Frequency, na.rm = TRUE),
      Terms = dplyr::n(),
      TopTerms = paste(utils::head(Term[order(-Frequency, Term)], 10), collapse = "; "),
      .groups = "drop"
    )

  cluster_df <- cluster_df %>%
    dplyr::left_join(term_sum, by = "ClusterLeader") %>%
    dplyr::select(ClusterLeader, Number, Percentage, TokenFrequency, Terms, TopTerms, Rows)

  list(
    text_coword = TRUE,
    source_label = source_label,
    coword_mode_label = "Text input: co-word FLCA/TAAA theme frequency",
    coword_cluster_frequency = as.data.frame(cluster_df),
    coword_term_frequency = as.data.frame(term_df),
    coword_edges = as.data.frame(edges),
    coword_preview = utils::head(df, 50),
    coword_assignment = as.data.frame(assignment_df)
  )
}

make_unlabeled_numeric_taaa_result <- function(df, source_label = "Unlabeled numeric input", top_gene_n = 20) {
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  if (ncol(df) < 3) stop("Unlabeled numeric TAAA needs one ID column and at least two numeric columns.")

  if (!"Gene" %in% colnames(df)) colnames(df)[1] <- "Gene"
  df$Gene <- make_clean_ids(as.character(df$Gene), prefix = "Element")

  sample_cols <- setdiff(colnames(df), c("Gene", "logFC", "log10P", "pvalue"))
  sample_cols <- sample_cols[vapply(df[, sample_cols, drop = FALSE], function(z) numericish_fraction(z) >= 0.8, logical(1))]
  if (length(sample_cols) < 2) return(make_taaa_free_coword_result(df, source_label = source_label))

  ex <- df[, sample_cols, drop = FALSE]
  ex[] <- lapply(ex, function(x) suppressWarnings(as.numeric(as.character(x))))
  rownames(ex) <- df$Gene
  sx <- standardize_expression_matrix(ex)
  ex <- sx$expr
  if (nrow(ex) < 2 || ncol(ex) < 2) stop("Unlabeled numeric TAAA could not form a usable numeric matrix.")

  row_mean_abs <- rowMeans(abs(ex), na.rm = TRUE)
  row_sd <- apply(ex, 1, stats::sd, na.rm = TRUE)
  row_sum <- rowSums(ex, na.rm = TRUE)
  row_mean_abs[!is.finite(row_mean_abs)] <- 0
  row_sd[!is.finite(row_sd)] <- 0
  row_sum[!is.finite(row_sum)] <- 0

  feature_stats <- data.frame(
    Gene = rownames(ex),
    MeanAbs = row_mean_abs,
    SD = row_sd,
    Total = row_sum,
    Score = row_sd * pmax(row_mean_abs, 1e-9),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::arrange(dplyr::desc(Score), dplyr::desc(SD), Gene)

  top_gene_n <- suppressWarnings(as.integer(top_gene_n))
  if (!is.finite(top_gene_n) || top_gene_n < 2) top_gene_n <- 20
  top_gene_n <- min(top_gene_n, nrow(feature_stats))
  genes <- as.character(utils::head(feature_stats$Gene, top_gene_n))
  if (length(genes) < 2) stop("Unlabeled numeric TAAA needs at least two selected rows/elements.")

  colData <- data.frame(
    SampleID = colnames(ex),
    Condition = factor(rep("Unlabeled", ncol(ex))),
    stringsAsFactors = FALSE
  )

  token_obj <- make_taaa_tokens_from_largest_values(ex, genes, colData)
  flca_obj <- flca_two_leader_from_coword(token_obj$token_long, genes, stats_df = NULL)
  assign_df <- assign_samples_by_taaa_mode(
    token_long = token_obj$token_long,
    token_wide = token_obj$token_wide,
    gene_cluster = flca_obj$gene_cluster,
    gene_leader = flca_obj$gene_leader,
    colData = colData
  )

  cluster_df <- assign_df %>%
    dplyr::filter(!is.na(TAAA_LeaderTheme), nzchar(TAAA_LeaderTheme)) %>%
    dplyr::group_by(ClusterLeader = TAAA_LeaderTheme) %>%
    dplyr::summarise(
      Number = dplyr::n(),
      Samples = paste(SampleID, collapse = "; "),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(Number), ClusterLeader)
  total_n <- sum(cluster_df$Number, na.rm = TRUE)
  cluster_df$Percentage <- if (total_n > 0) round(100 * cluster_df$Number / total_n, 2) else 0

  gene_cluster_df <- flca_obj$gene_cluster_df
  token_count <- table(as.character(token_obj$token_long$GeneToken))
  gene_cluster_df$Number <- as.numeric(token_count[as.character(gene_cluster_df$Gene)])
  gene_cluster_df$Number[!is.finite(gene_cluster_df$Number)] <- 0
  gene_cluster_df <- gene_cluster_df %>%
    dplyr::left_join(feature_stats, by = "Gene") %>%
    dplyr::arrange(FLCA_LeaderTheme, dplyr::desc(Number), dplyr::desc(CoWordStrength), Gene)

  term_sum <- gene_cluster_df %>%
    dplyr::group_by(ClusterLeader = FLCA_LeaderTheme) %>%
    dplyr::summarise(
      TokenFrequency = sum(Number, na.rm = TRUE),
      Terms = dplyr::n(),
      TopTerms = paste(utils::head(Gene[order(-Number, Gene)], 10), collapse = "; "),
      .groups = "drop"
    )

  cluster_df <- cluster_df %>%
    dplyr::left_join(term_sum, by = "ClusterLeader") %>%
    dplyr::select(ClusterLeader, Number, Percentage, TokenFrequency, Terms, TopTerms, Samples)

  edges <- flca_obj$cooc_edges
  if (is.null(edges)) edges <- data.frame(from = character(), to = character(), weight = numeric(), stringsAsFactors = FALSE)

  preview <- utils::head(df, 50)
  attr(preview, "log_transformed") <- sx$log_transformed

  list(
    text_coword = TRUE,
    source_label = source_label,
    coword_mode_label = "Unlabeled numeric input: TAAA by co-word FLCA theme frequency",
    coword_cluster_frequency = as.data.frame(cluster_df),
    coword_term_frequency = as.data.frame(gene_cluster_df),
    coword_edges = as.data.frame(edges),
    coword_preview = preview,
    coword_assignment = as.data.frame(assign_df),
    numeric_taaa = TRUE,
    log_transformed = sx$log_transformed
  )
}

read_expression_table_df <- function(df, source_label = "Uploaded/Pasted data") {
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  names(df) <- trim_text(names(df))
  if (ncol(df) < 2) stop("Input table must contain at least two columns.")

  # Rule 1: if the last row begins with profile/group/cluster/class, use that
  # row as sample group labels and ignore the metadata input box.
  first_col_values <- trim_text(df[[1]])
  if (nrow(df) >= 2 && is_group_label_name(first_col_values[nrow(df)])) {
    group_row <- df[nrow(df), , drop = FALSE]
    data_rows <- df[-nrow(df), , drop = FALSE]
    sample_ids <- make_clean_ids(names(df)[-1], prefix = "Sample")
    group_labels <- normalize_condition_labels(as.character(group_row[1, -1, drop = TRUE]))

    genes <- make_clean_ids(as.character(data_rows[[1]]), prefix = "Feature")
    num <- as_numeric_df(data_rows[, -1, drop = FALSE])
    colnames(num) <- sample_ids
    rownames(num) <- genes
    ex <- as.matrix(num)

    if (sum(is.finite(ex)) < 4 || ncol(ex) < 2 || nrow(ex) < 2) {
      stop("Last-row group labels were detected, but the remaining data are not a usable numeric matrix.")
    }

    sx <- standardize_expression_matrix(ex)
    colData <- data.frame(
      SampleID = colnames(sx$expr),
      Condition = group_labels[match(colnames(sx$expr), sample_ids)],
      stringsAsFactors = FALSE
    )
    colData$Condition[is.na(colData$Condition) | !nzchar(colData$Condition)] <- "Group"
    colData$Condition <- factor(colData$Condition)

    return(list(
      expr = sx$expr,
      pData = data.frame(SampleID = colnames(sx$expr), stringsAsFactors = FALSE),
      chosen_platform = source_label,
      annotation = "Last row used as group labels; pasted/uploaded metadata ignored",
      log_transformed = sx$log_transformed,
      colData_override = colData,
      input_orientation = "last_row_group"
    ))
  }

  # Rule 2: if the last column is named profile/group/cluster/class, treat rows
  # as samples and transpose numeric feature columns into rows.
  last_col_name <- names(df)[ncol(df)]
  if (is_group_label_name(last_col_name)) {
    if (ncol(df) < 4) stop("Last-column group input needs an ID column, at least two numeric feature columns, and a group column.")
    sample_ids <- make_clean_ids(as.character(df[[1]]), prefix = "Sample")
    group_labels <- normalize_condition_labels(as.character(df[[ncol(df)]]))
    feature_cols <- names(df)[2:(ncol(df) - 1)]
    num <- as_numeric_df(df[, feature_cols, drop = FALSE])
    numeric_ok <- vapply(num, function(z) mean(is.finite(z)) >= 0.8, logical(1))
    num <- num[, numeric_ok, drop = FALSE]
    feature_cols <- feature_cols[numeric_ok]

    if (ncol(num) < 2) {
      stop("Last-column group labels were detected, but fewer than two numeric feature columns were available for transposition.")
    }

    mat_samples_by_features <- as.matrix(num)
    mat_samples_by_features[!is.finite(mat_samples_by_features)] <- NA_real_
    rownames(mat_samples_by_features) <- sample_ids
    colnames(mat_samples_by_features) <- make_clean_ids(feature_cols, prefix = "Feature")
    ex <- t(mat_samples_by_features)

    sx <- standardize_expression_matrix(ex)
    colData <- data.frame(
      SampleID = colnames(sx$expr),
      Condition = group_labels[match(colnames(sx$expr), sample_ids)],
      stringsAsFactors = FALSE
    )
    colData$Condition[is.na(colData$Condition) | !nzchar(colData$Condition)] <- "Group"
    colData$Condition <- factor(colData$Condition)

    return(list(
      expr = sx$expr,
      pData = data.frame(SampleID = colnames(sx$expr), stringsAsFactors = FALSE),
      chosen_platform = source_label,
      annotation = paste0("Last column '", last_col_name, "' used as group labels; rows transposed to columns"),
      log_transformed = sx$log_transformed,
      colData_override = colData,
      input_orientation = "last_column_group_transposed"
    ))
  }

  # Rule 3: if there is no profile/group/cluster/class marker, still run
  # co-word FLCA/TAAA and report theme frequency. Text cells are tokenized;
  # fully numeric cells are converted into an unlabeled row-by-column TAAA matrix.
  data_cols <- names(df)[-1]
  numeric_fracs <- vapply(df[, data_cols, drop = FALSE], numericish_fraction, numeric(1))
  if (sum(numeric_fracs >= 0.8) < 2 && any(numeric_fracs < 0.8)) {
    return(make_taaa_free_coword_result(df, source_label = source_label))
  }

  # Rule 4: unlabeled numeric matrix. The first column is the gene/element ID.
  # No external group box is required; samples/columns are assigned to FLCA leader
  # themes by TAAA token frequency, and a Number/Percentage frequency table is shown.
  return(make_unlabeled_numeric_taaa_result(df, source_label = source_label, top_gene_n = 20))

}

read_expression_text <- function(txt) {
  df <- read_flexible_input_text_table(txt)
  read_expression_table_df(df, source_label = "Pasted input data")
}


# Guess the correct Bioconductor annotation package from the GEO platform.
# This prevents GPL96/GSE8401 data from being processed with the GPL570
# hgu133plus2.db default, which leaves slopegraph labels as probe IDs.
guess_annotation_package <- function(chosen_platform = "", annotation = "", user_pkg = "hgu133plus2.db") {
  user_pkg <- trim_text(user_pkg)
  txt <- paste(chosen_platform %||% "", annotation %||% "")
  txt <- tolower(txt)

  guessed <- NULL
  if (grepl("gpl96|hgu133a|human genome u133a", txt)) guessed <- "hgu133a.db"
  if (grepl("gpl97|hgu133b|human genome u133b", txt)) guessed <- "hgu133b.db"
  if (grepl("gpl570|hgu133plus2|u133 plus 2", txt)) guessed <- "hgu133plus2.db"
  if (grepl("gpl571|hgu133a_2|u133a 2", txt)) guessed <- "hgu133a2.db"

  # Respect a non-default user choice. Auto-correct only when the box is blank
  # or still has the original default but the detected platform says otherwise.
  if (is.null(guessed) || !nzchar(guessed)) return(user_pkg)
  if (!nzchar(user_pkg) || identical(user_pkg, "hgu133plus2.db") || identical(user_pkg, guessed)) {
    return(guessed)
  }
  user_pkg
}

clean_geo_symbol_value <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("///|//|;|,", "|", x)
  x <- vapply(strsplit(x, "\\|", fixed = FALSE), function(z) {
    z <- trim_text(z)
    z <- z[nzchar(z) & !z %in% c("---", "--", "NA", "na", "null", "NULL")]
    if (length(z) == 0) "" else z[1]
  }, character(1))
  x
}

infer_geo_platform_id <- function(annotation_pkg = "", chosen_platform = "", annotation = "") {
  txt <- tolower(paste(annotation_pkg %||% "", chosen_platform %||% "", annotation %||% ""))
  if (grepl("gpl96|hgu133a\\.db|human genome u133a", txt)) return("GPL96")
  if (grepl("gpl97|hgu133b\\.db|human genome u133b", txt)) return("GPL97")
  if (grepl("gpl570|hgu133plus2\\.db|u133 plus 2", txt)) return("GPL570")
  if (grepl("gpl571|hgu133a2\\.db|hgu133a_2|u133a 2", txt)) return("GPL571")
  ""
}

map_probe_ids_with_geo_platform <- function(probe_ids, platform_id = "") {
  platform_id <- trim_text(platform_id)
  if (!nzchar(platform_id)) return(NULL)
  if (!requireNamespace("GEOquery", quietly = TRUE)) return(NULL)

  gpl <- tryCatch(GEOquery::getGEO(platform_id, AnnotGPL = TRUE), error = function(e) NULL)
  if (is.null(gpl)) {
    gpl <- tryCatch(GEOquery::getGEO(platform_id), error = function(e) NULL)
  }
  if (is.null(gpl)) return(NULL)

  tab <- tryCatch(GEOquery::Table(gpl), error = function(e) NULL)
  if (!is.data.frame(tab) || !nrow(tab)) return(NULL)

  nm <- names(tab)
  id_col <- nm[tolower(nm) %in% c("id", "id_ref", "probe_id", "probeid")][1]
  if (is.na(id_col) || !nzchar(id_col)) id_col <- nm[1]

  # Prefer true gene-symbol columns. Avoid columns that are only accession IDs.
  low_nm <- tolower(nm)
  sym_candidates <- nm[grepl("gene[._ ]*symbol|genesymbol|symbol", low_nm)]
  sym_candidates <- sym_candidates[!grepl("accession|gb_acc|refseq|unigene|entrez", tolower(sym_candidates))]
  if (!length(sym_candidates)) return(NULL)
  sym_col <- sym_candidates[1]

  ids <- as.character(tab[[id_col]])
  syms <- clean_geo_symbol_value(tab[[sym_col]])
  ok <- nzchar(ids) & nzchar(syms)
  if (!any(ok)) return(NULL)

  m <- stats::setNames(syms[ok], ids[ok])
  as.character(m[probe_ids])
}

return_original_mapping <- function(ex, probe_ids, warning_msg = "Probe-to-gene conversion could not be applied; original IDs were kept.") {
  mapping_table <- data.frame(
    InputID = probe_ids,
    ProbeID = probe_ids,
    GeneSymbol = probe_ids,
    UsedGeneID = probe_ids,
    Kept = TRUE,
    stringsAsFactors = FALSE
  )
  list(
    expr = ex,
    mapping_table = mapping_table,
    n_probe_original = length(probe_ids),
    n_probe_kept = length(probe_ids),
    n_gene_after_mapping = nrow(ex),
    mapping_source = "Original input IDs retained",
    mapping_warning = warning_msg
  )
}

map_probe_ids_to_gene_symbols <- function(ex,
                                          annotation_pkg = "hgu133plus2.db",
                                          keytype = "PROBEID",
                                          column = "SYMBOL",
                                          keep_unmapped = FALSE,
                                          chosen_platform = "",
                                          annotation = "") {
  annotation_pkg <- trim_text(annotation_pkg)
  probe_ids <- rownames(ex)
  gene_symbols <- rep(NA_character_, length(probe_ids))
  mapping_source <- annotation_pkg
  mapping_warning <- ""

  if (requireNamespace(annotation_pkg, quietly = TRUE)) {
    db_obj <- get(annotation_pkg, envir = asNamespace(annotation_pkg))

    mapped <- tryCatch(
      AnnotationDbi::mapIds(
        x = db_obj,
        keys = probe_ids,
        column = column,
        keytype = keytype,
        multiVals = "first"
      ),
      error = function(e) NULL
    )

    if (!is.null(mapped)) gene_symbols <- as.character(mapped)

    # Extra safety: if input IDs are already gene symbols, aliases, or Entrez IDs,
    # convert/search them too. This lets checked conversion work with either
    # Affymetrix probe IDs such as 33322_i_at or gene-like input IDs.
    bad <- is.na(gene_symbols) | !nzchar(gene_symbols)
    fallback_keytypes <- tryCatch(
      intersect(c("SYMBOL", "ALIAS", "ENTREZID"), AnnotationDbi::keytypes(db_obj)),
      error = function(e) character(0)
    )
    fallback_keytypes <- setdiff(fallback_keytypes, keytype)
    if (any(bad) && length(fallback_keytypes) > 0) {
      for (kt in fallback_keytypes) {
        if (!any(bad)) break
        fb <- tryCatch(
          AnnotationDbi::mapIds(
            x = db_obj,
            keys = probe_ids[bad],
            column = column,
            keytype = kt,
            multiVals = "first"
          ),
          error = function(e) NULL
        )
        if (!is.null(fb)) {
          fb <- as.character(fb)
          ok_fb <- !is.na(fb) & nzchar(fb)
          bad_idx <- which(bad)
          gene_symbols[bad_idx[ok_fb]] <- fb[ok_fb]
          bad <- is.na(gene_symbols) | !nzchar(gene_symbols)
        }
      }
    }
  } else {
    # Do not stop the Shiny app if hgu133a.db/hgu133plus2.db is not installed.
    # For GEO examples such as GSE8401/GPL96, try the GEO platform table instead.
    platform_id <- infer_geo_platform_id(annotation_pkg, chosen_platform, annotation)
    geo_symbols <- map_probe_ids_with_geo_platform(probe_ids, platform_id)
    if (!is.null(geo_symbols) && any(!is.na(geo_symbols) & nzchar(geo_symbols))) {
      gene_symbols <- geo_symbols
      mapping_source <- paste0("GEO platform table ", platform_id)
      mapping_warning <- paste0(
        "Annotation package '", annotation_pkg, "' was not installed; mapping used ",
        platform_id, " platform table instead."
      )
    } else {
      install_msg <- paste0(
        "Annotation package '", annotation_pkg, "' is not installed and GEO platform fallback was unavailable. ",
        "Original IDs were kept. To enable local mapping, run: BiocManager::install('", annotation_pkg, "')."
      )
      return(return_original_mapping(ex, probe_ids, install_msg))
    }
  }

  gene_symbols <- clean_geo_symbol_value(gene_symbols)
  bad <- is.na(gene_symbols) | !nzchar(gene_symbols)

  if (isTRUE(keep_unmapped)) {
    gene_symbols[bad] <- probe_ids[bad]
    keep <- rep(TRUE, length(probe_ids))
  } else {
    keep <- !bad
  }

  if (sum(keep) < 2) {
    return(return_original_mapping(
      ex, probe_ids,
      "Too few IDs were mapped to gene symbols; original IDs were kept. Check annotation package, keytype, and input probe IDs."
    ))
  }

  ex_keep <- ex[keep, , drop = FALSE]
  gene_keep <- gene_symbols[keep]

  agg_df <- data.frame(GeneSymbol = gene_keep, ex_keep, check.names = FALSE)
  agg_df <- stats::aggregate(
    . ~ GeneSymbol,
    data = agg_df,
    FUN = function(z) mean(as.numeric(z), na.rm = TRUE)
  )

  ex_gene <- agg_df[, -1, drop = FALSE]
  rownames(ex_gene) <- agg_df$GeneSymbol
  ex_gene <- as.matrix(ex_gene)

  mapping_table <- data.frame(
    InputID = probe_ids,
    ProbeID = probe_ids,
    GeneSymbol = gene_symbols,
    UsedGeneID = ifelse(keep, gene_symbols, NA_character_),
    Kept = keep,
    stringsAsFactors = FALSE
  )

  list(
    expr = ex_gene,
    mapping_table = mapping_table,
    n_probe_original = length(probe_ids),
    n_probe_kept = sum(keep),
    n_gene_after_mapping = nrow(ex_gene),
    mapping_source = mapping_source,
    mapping_warning = mapping_warning
  )
}

load_geo_series <- function(gse_id = "GSE79973", platform_pattern = "GPL570") {
  gse_id <- trim_text(gse_id)
  platform_pattern <- trim_text(platform_pattern)

  if (!grepl("^GSE[0-9]+$", gse_id, ignore.case = TRUE)) {
    stop("Please enter a valid GEO Series ID, such as GSE79973.")
  }

  gset_list <- GEOquery::getGEO(gse_id, GSEMatrix = TRUE, getGPL = FALSE)

  if (length(gset_list) > 1) {
    all_names <- attr(gset_list, "names")
    idx <- grep(platform_pattern, all_names)
    if (length(idx) == 0) idx <- 1 else idx <- idx[1]
  } else {
    all_names <- attr(gset_list, "names")
    idx <- 1
  }

  gset <- gset_list[[idx]]
  sx <- standardize_expression_matrix(Biobase::exprs(gset))

  annotation_text <- tryCatch(Biobase::annotation(gset), error = function(e) "")

  pdata <- tryCatch({
    pd <- Biobase::pData(gset)
    pd$SampleID <- rownames(pd)
    pd
  }, error = function(e) {
    data.frame(SampleID = colnames(sx$expr), stringsAsFactors = FALSE)
  })

  list(
    expr = sx$expr,
    pData = pdata,
    chosen_platform = all_names[idx] %||% "",
    annotation = annotation_text,
    log_transformed = sx$log_transformed
  )
}

read_expression_csv <- function(path) {
  df <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  read_expression_table_df(df, source_label = "Uploaded CSV")
}

load_spine_example <- function() {
  df <- read.csv(
    textConnection(spine_example_csv_text),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (!"Gene" %in% names(df)) colnames(df)[1] <- "Gene"
  df$Gene <- make.unique(as.character(df$Gene))

  # Requested design: post 4 years = Control; prior 4 years = Case.
  # A2018 and A2019 are intentionally left out as middle/transition years.
  post_cols <- c("A2020", "A2021", "A2022", "A2023")
  prior_cols <- c("A2014", "A2015", "A2016", "A2017")
  keep_cols <- c(post_cols, prior_cols)
  keep_cols <- keep_cols[keep_cols %in% colnames(df)]

  if (length(keep_cols) < 2) {
    stop("Spine example does not contain enough matched year columns.")
  }

  ex <- df[, keep_cols, drop = FALSE]
  ex[] <- lapply(ex, function(x) suppressWarnings(as.numeric(as.character(x))))
  rownames(ex) <- df$Gene

  # For yearly article counts, use log2(count + 1) and keep zero-count rows.
  # This avoids dropping terms only because one year has zero articles.
  ex <- as.matrix(ex)
  ex[is.na(ex)] <- 0
  ex[!is.finite(ex)] <- 0
  ex <- log2(ex + 1)

  keep <- apply(ex, 1, function(z) stats::sd(z, na.rm = TRUE) > 0)
  ex <- ex[keep, , drop = FALSE]

  list(
    expr = ex,
    pData = data.frame(SampleID = colnames(ex), stringsAsFactors = FALSE),
    chosen_platform = "Embedded spine articles example",
    annotation = "Spine articles: post 4-year columns as Control and prior 4-year columns as Case",
    log_transformed = TRUE
  )
}

make_auto_coldata <- function(sample_ids) {
  data.frame(
    SampleID = sample_ids,
    Condition = rep(c("Control", "Case"), length.out = length(sample_ids)),
    stringsAsFactors = FALSE
  ) |>
    mutate(Condition = factor(Condition, levels = c("Control", "Case")))
}

read_metadata_csv <- function(path) {
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}

parse_coldata <- function(txt = "", metadata_file = NULL, expression_sample_ids, use_auto_if_blank = TRUE) {
  if (!is.null(metadata_file) && !is.na(metadata_file) && file.exists(metadata_file)) {
    colData <- read_metadata_csv(metadata_file)
  } else {
    txt <- trim_text(txt)

    if (!nzchar(txt)) {
      if (isTRUE(use_auto_if_blank)) return(make_auto_coldata(expression_sample_ids))
      stop("Sample metadata is empty.")
    }

    colData <- tryCatch(
      read.table(text = txt, header = TRUE, sep = "\t", quote = "", comment.char = "",
                 stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL
    )

    if (is.null(colData) || ncol(colData) < 2) {
      colData <- tryCatch(
        read.table(text = txt, header = TRUE, sep = "", quote = "", comment.char = "",
                   stringsAsFactors = FALSE, check.names = FALSE),
        error = function(e) NULL
      )
    }

    if (is.null(colData)) stop("Could not read metadata. Use columns: SampleID and Condition.")
  }

  names(colData) <- trim_text(names(colData))

  if (!all(c("SampleID", "Condition") %in% names(colData))) {
    stop("Metadata must contain columns named exactly: SampleID and Condition.")
  }

  colData <- colData[, c("SampleID", "Condition"), drop = FALSE]
  colData$SampleID <- gsub("\\s+", "", trim_text(colData$SampleID))
  colData$Condition <- normalize_condition_labels(colData$Condition)
  colData <- colData[!is.na(colData$SampleID) & nzchar(colData$SampleID), , drop = FALSE]
  colData <- colData[!duplicated(colData$SampleID), , drop = FALSE]

  matching_samples <- intersect(expression_sample_ids, colData$SampleID)

  if (length(matching_samples) == 0) {
    stop("No matching SampleID values were found. Check sample column names and metadata SampleID values.")
  }

  colData <- colData[match(matching_samples, colData$SampleID), , drop = FALSE]
  colData$Condition <- factor(colData$Condition)
  if (all(c("Control", "Case") %in% levels(colData$Condition))) {
    colData$Condition <- factor(colData$Condition, levels = c("Control", "Case"))
  }

  colData
}

compute_logfc_log10p <- function(ex, colData) {
  matching_samples <- intersect(colnames(ex), colData$SampleID)
  ex2 <- ex[, matching_samples, drop = FALSE]
  cd <- colData[match(matching_samples, colData$SampleID), , drop = FALSE]
  cd$Condition <- factor(cd$Condition)
  groups <- levels(cd$Condition)

  out <- data.frame(
    Gene = rownames(ex2),
    logFC = NA_real_,
    pvalue = NA_real_,
    log10P = NA_real_,
    contrast = NA_character_,
    stringsAsFactors = FALSE
  )

  if (length(groups) < 2) {
    out$contrast <- "Only one condition; statistics not computed"
    return(out)
  }

  if (all(c("Control", "Case") %in% groups)) {
    g1 <- "Control"
    g2 <- "Case"
    out$contrast <- "Case - Control"
  } else {
    g1 <- groups[1]
    g2 <- groups[2]
    out$contrast <- paste(g2, "-", g1)
  }

  idx1 <- cd$Condition == g1
  idx2 <- cd$Condition == g2

  mean1 <- rowMeans(ex2[, idx1, drop = FALSE], na.rm = TRUE)
  mean2 <- rowMeans(ex2[, idx2, drop = FALSE], na.rm = TRUE)
  out$logFC <- mean2 - mean1

  pvals <- apply(ex2, 1, function(x) {
    x1 <- as.numeric(x[idx1])
    x2 <- as.numeric(x[idx2])
    if (all(!is.finite(x1)) || all(!is.finite(x2))) return(NA_real_)
    if (length(unique(x1[is.finite(x1)])) < 2 && length(unique(x2[is.finite(x2)])) < 2) return(NA_real_)
    tryCatch(stats::t.test(x2, x1)$p.value, error = function(e) NA_real_)
  })

  pvals <- pmax(pvals, .Machine$double.xmin, na.rm = FALSE)
  out$pvalue <- pvals
  out$log10P <- -log10(pvals)
  out
}


prepare_umap_df <- function(ex, colData, n_neighbors = 9) {
  matching_samples <- intersect(colnames(ex), colData$SampleID)

  if (length(matching_samples) == 0) {
    stop("No matching samples were found between expression data and metadata.")
  }

  ex2 <- ex[, matching_samples, drop = FALSE]
  colData2 <- colData[match(matching_samples, colData$SampleID), , drop = FALSE]

  set.seed(123)
  n_neighbors <- min(n_neighbors, max(2, ncol(ex2) - 1))

  ump <- umap::umap(t(ex2), n_neighbors = n_neighbors, random_state = 123)

  umap_df <- data.frame(
    SampleID = rownames(ump$layout),
    X1 = ump$layout[, 1],
    X2 = ump$layout[, 2],
    stringsAsFactors = FALSE
  )

  rownames(umap_df) <- NULL
  umap_df <- merge(umap_df, colData2, by = "SampleID", all.x = TRUE)

  list(
    umap_df = umap_df,
    ex2 = ex2,
    colData2 = colData2,
    n_neighbors = n_neighbors
  )
}

select_top_by_direction <- function(stats_df, n_up = 10, n_down = 10) {
  stats_df2 <- stats_df %>%
    dplyr::filter(is.finite(logFC), is.finite(log10P), is.finite(pvalue))

  up <- stats_df2 %>%
    dplyr::filter(logFC > 0) %>%
    dplyr::arrange(pvalue, dplyr::desc(log10P), dplyr::desc(logFC)) %>%
    dplyr::slice_head(n = n_up)

  down <- stats_df2 %>%
    dplyr::filter(logFC < 0) %>%
    dplyr::arrange(pvalue, dplyr::desc(log10P), logFC) %>%
    dplyr::slice_head(n = n_down)

  list(up = up, down = down, both = dplyr::bind_rows(up, down))
}

make_volcano_df <- function(stats_df, top_n = 100) {
  top_lists <- select_top_by_direction(stats_df, n_up = top_n, n_down = top_n)
  top_up <- top_lists$up$Gene
  top_down <- top_lists$down$Gene

  out <- stats_df %>%
    mutate(
      volcano_group = dplyr::case_when(
        Gene %in% top_up ~ "Top up-regulated",
        Gene %in% top_down ~ "Top down-regulated",
        TRUE ~ "Other"
      )
    )

  out$volcano_group <- factor(
    out$volcano_group,
    levels = c("Top down-regulated", "Other", "Top up-regulated")
  )

  out
}

make_heatmap_data <- function(ex, stats_df, colData, top_n = 10) {
  top_lists <- select_top_by_direction(stats_df, n_up = top_n, n_down = top_n)

  # IMPORTANT:
  # Do not re-sort the combined up/down list only by p-value.
  # Keep two vertical blocks in this exact order:
  #   1) top n down-regulated rows, sorted by p-value inside the block
  #   2) top n up-regulated rows, sorted by p-value inside the block
  down_rows <- top_lists$down %>%
    dplyr::arrange(pvalue, dplyr::desc(log10P), logFC) %>%
    dplyr::mutate(Regulation = "Down-regulated", HeatmapBlock = "1. Top n down-regulated")

  up_rows <- top_lists$up %>%
    dplyr::arrange(pvalue, dplyr::desc(log10P), dplyr::desc(logFC)) %>%
    dplyr::mutate(Regulation = "Up-regulated", HeatmapBlock = "2. Top n up-regulated")

  rows_df <- dplyr::bind_rows(down_rows, up_rows) %>%
    dplyr::filter(Gene %in% rownames(ex)) %>%
    dplyr::distinct(Gene, .keep_all = TRUE)

  selected_genes <- rows_df$Gene
  if (length(selected_genes) < 2) return(NULL)

  # Columns are ordered by Condition, then SampleID.
  # When Control/Case are present, keep Control first and Case second;
  # otherwise keep the condition order supplied by the uploaded metadata.
  condition_levels <- unique(as.character(colData$Condition))
  condition_levels <- condition_levels[!is.na(condition_levels) & nzchar(condition_levels)]
  if (all(c("Control", "Case") %in% condition_levels)) {
    condition_levels <- c("Control", "Case", setdiff(condition_levels, c("Control", "Case")))
  }
  ordered_samples_df <- colData %>%
    dplyr::mutate(Condition = factor(as.character(Condition), levels = condition_levels)) %>%
    dplyr::arrange(Condition, SampleID)

  ordered_samples_df <- ordered_samples_df[ordered_samples_df$SampleID %in% colnames(ex), , drop = FALSE]
  ordered_samples <- ordered_samples_df$SampleID
  if (length(ordered_samples) < 2) return(NULL)

  mat <- ex[selected_genes, ordered_samples, drop = FALSE]
  mat <- t(scale(t(mat)))
  mat[!is.finite(mat)] <- 0

  annotation_col <- data.frame(Condition = ordered_samples_df$Condition)
  rownames(annotation_col) <- ordered_samples_df$SampleID
  annotation_col <- annotation_col[ordered_samples, , drop = FALSE]

  annotation_row <- data.frame(
    Regulation = rows_df$Regulation[match(rownames(mat), rows_df$Gene)],
    row.names = rownames(mat)
  )

  n_down_present <- sum(rows_df$Regulation == "Down-regulated", na.rm = TRUE)
  gap_row <- n_down_present
  if (gap_row <= 0 || gap_row >= nrow(mat)) {
    gap_row <- NULL
  }

  list(
    mat = mat,
    annotation_col = annotation_col,
    annotation_row = annotation_row,
    rows_df = rows_df,
    gap_row = gap_row,
    n_down_present = n_down_present,
    n_up_present = sum(rows_df$Regulation == "Up-regulated", na.rm = TRUE)
  )
}

build_signature_score <- function(ex, stats_df, genes, colData) {
  genes <- intersect(genes, rownames(ex))
  if (length(genes) == 0) return(NULL)

  matching_samples <- intersect(colnames(ex), colData$SampleID)
  mat <- ex[genes, matching_samples, drop = FALSE]
  zmat <- t(scale(t(mat)))
  zmat[!is.finite(zmat)] <- 0

  gene_info <- stats_df[match(genes, stats_df$Gene), , drop = FALSE]
  up_genes <- gene_info$Gene[gene_info$logFC > 0]
  down_genes <- gene_info$Gene[gene_info$logFC < 0]

  if (length(up_genes) > 0 && length(down_genes) > 0) {
    score <- colMeans(zmat[up_genes, , drop = FALSE], na.rm = TRUE) -
      colMeans(zmat[down_genes, , drop = FALSE], na.rm = TRUE)
  } else if (length(up_genes) > 0) {
    score <- colMeans(zmat[up_genes, , drop = FALSE], na.rm = TRUE)
  } else if (length(down_genes) > 0) {
    score <- -colMeans(zmat[down_genes, , drop = FALSE], na.rm = TRUE)
  } else {
    score <- colMeans(zmat, na.rm = TRUE)
  }

  data.frame(
    SampleID = matching_samples,
    score = as.numeric(score),
    stringsAsFactors = FALSE
  )
}

compute_auc_object <- function(ex, stats_df, genes, colData) {
  score_df <- build_signature_score(ex, stats_df, genes, colData)
  if (is.null(score_df) || nrow(score_df) < 2) return(NULL)

  cd <- colData[match(score_df$SampleID, colData$SampleID), , drop = FALSE]
  response <- ifelse(cd$Condition == "Case", 1, 0)

  roc_obj <- tryCatch(
    pROC::roc(response = response, predictor = score_df$score, quiet = TRUE, direction = "auto"),
    error = function(e) NULL
  )
  if (is.null(roc_obj)) return(NULL)

  ci_obj <- tryCatch(pROC::ci.auc(roc_obj), error = function(e) c(NA, NA, NA))

  list(
    genes = genes,
    score_df = score_df,
    response = response,
    roc = roc_obj,
    auc = as.numeric(pROC::auc(roc_obj)),
    ci = ci_obj
  )
}

make_prediction_table <- function(final_fit, colData) {
  if (is.null(final_fit) || is.null(final_fit$roc) || is.null(final_fit$score_df)) {
    return(NULL)
  }

  score_df <- final_fit$score_df
  cd <- colData[match(score_df$SampleID, colData$SampleID), , drop = FALSE]

  threshold <- tryCatch(
    as.numeric(pROC::coords(final_fit$roc, "best", ret = "threshold", best.method = "youden", transpose = FALSE)[1]),
    error = function(e) NA_real_
  )

  direction <- final_fit$roc$direction

  if (!is.finite(threshold)) {
    pred <- rep(NA_character_, nrow(score_df))
  } else if (identical(direction, "<")) {
    pred <- ifelse(score_df$score >= threshold, "Case", "Control")
  } else {
    pred <- ifelse(score_df$score <= threshold, "Case", "Control")
  }

  out <- data.frame(
    SampleID = score_df$SampleID,
    MetadataCondition = as.character(cd$Condition),
    SignatureScore = score_df$score,
    ROC_BestThreshold = threshold,
    PredictedCondition = pred,
    SuspectMismatch = ifelse(is.na(pred), NA, pred != as.character(cd$Condition)),
    stringsAsFactors = FALSE
  )

  out <- out[order(out$MetadataCondition, out$SignatureScore), , drop = FALSE]
  rownames(out) <- NULL
  out
}


prepare_umap_for_final_genes <- function(ex, genes, colData, n_neighbors = 9) {
  genes <- intersect(genes, rownames(ex))
  if (length(genes) < 2) return(NULL)

  matching_samples <- intersect(colnames(ex), colData$SampleID)
  mat <- ex[genes, matching_samples, drop = FALSE]
  mat <- t(scale(t(mat)))
  mat[!is.finite(mat)] <- 0

  cd <- colData[match(matching_samples, colData$SampleID), , drop = FALSE]

  set.seed(123)
  n_neighbors <- min(n_neighbors, max(2, ncol(mat) - 1))

  ump <- umap::umap(t(mat), n_neighbors = n_neighbors, random_state = 123)

  umap_df <- data.frame(
    SampleID = rownames(ump$layout),
    X1 = ump$layout[, 1],
    X2 = ump$layout[, 2],
    stringsAsFactors = FALSE
  )

  umap_df <- merge(umap_df, cd, by = "SampleID", all.x = TRUE)
  umap_df$Condition <- factor(umap_df$Condition, levels = c("Control", "Case"))

  umap_df
}

make_umap_outlier_table <- function(umap_df) {
  if (is.null(umap_df) || nrow(umap_df) < 4) return(NULL)

  out <- umap_df
  out$CentroidDistance <- NA_real_
  out$GroupOutlier <- FALSE

  for (g in unique(out$Condition)) {
    idx <- which(out$Condition == g)
    if (length(idx) < 3) next

    cx <- median(out$X1[idx], na.rm = TRUE)
    cy <- median(out$X2[idx], na.rm = TRUE)
    d <- sqrt((out$X1[idx] - cx)^2 + (out$X2[idx] - cy)^2)

    q1 <- quantile(d, 0.25, na.rm = TRUE)
    q3 <- quantile(d, 0.75, na.rm = TRUE)
    iqr <- q3 - q1
    cutoff <- q3 + 1.5 * iqr

    out$CentroidDistance[idx] <- d
    out$GroupOutlier[idx] <- d > cutoff
  }

  out <- out[order(out$Condition, -out$CentroidDistance), , drop = FALSE]
  rownames(out) <- NULL
  out
}



# -----------------------------
# TAAA mapping-power helpers
# -----------------------------

get_taaa_mode <- function(x) {
  x <- x[!is.na(x) & nzchar(as.character(x))]
  if (length(x) == 0) return(NA_character_)
  freq <- table(as.character(x))
  max_freq <- max(freq)
  cand <- names(freq)[freq == max_freq]

  # Deterministic tie-breaking: smallest numeric cluster if possible;
  # otherwise alphabetical order.
  cand_num <- suppressWarnings(as.numeric(cand))
  if (all(is.finite(cand_num))) {
    return(as.character(cand[which.min(cand_num)]))
  }

  sort(cand)[1]
}

select_final_top_genes_for_taaa <- function(stats_df, top_gene_n = 20) {
  top_gene_n <- suppressWarnings(as.integer(top_gene_n))
  if (is.na(top_gene_n) || top_gene_n < 4) top_gene_n <- 20

  # For default 20: top 10 down-regulated + top 10 up-regulated by p-value/log10P.
  n_down <- floor(top_gene_n / 2)
  n_up <- top_gene_n - n_down

  tops <- select_top_by_direction(stats_df, n_up = n_up, n_down = n_down)
  genes <- unique(c(tops$down$Gene, tops$up$Gene))

  # If one direction has too few rows, fill by the most significant remaining genes.
  if (length(genes) < top_gene_n) {
    extra <- stats_df %>%
      dplyr::filter(is.finite(pvalue), is.finite(log10P), !Gene %in% genes) %>%
      dplyr::arrange(pvalue, dplyr::desc(log10P)) %>%
      dplyr::slice_head(n = top_gene_n - length(genes)) %>%
      dplyr::pull(Gene)
    genes <- unique(c(genes, extra))
  }

  head(genes, top_gene_n)
}

# -----------------------------
# Slopegraph helpers: final Top-20 after TAAA/FLCA
# -----------------------------
make_final_flca_slopegraph_data <- function(ex, taaa_result, n_cols = 12, top_n = 20) {
  if (is.null(ex) || is.null(taaa_result)) return(NULL)

  # Use the post-FLCA gene table first, because it is already arranged by
  # FLCA cluster and co-word strength. Fall back to selected_genes if needed.
  genes <- character(0)
  if (!is.null(taaa_result$gene_cluster_df) && "Gene" %in% names(taaa_result$gene_cluster_df)) {
    genes <- as.character(taaa_result$gene_cluster_df$Gene)
  }
  if (length(genes) == 0 && !is.null(taaa_result$selected_genes)) {
    genes <- as.character(taaa_result$selected_genes)
  }
  genes <- unique(genes)
  genes <- genes[genes %in% rownames(ex)]
  if (length(genes) < 2) return(NULL)

  top_n <- suppressWarnings(as.integer(top_n))
  if (!is.finite(top_n) || top_n < 2) top_n <- 20
  genes <- utils::head(genes, top_n)

  n_cols <- suppressWarnings(as.integer(n_cols))
  if (!is.finite(n_cols) || n_cols < 2) n_cols <- 12
  use_cols <- utils::head(colnames(ex), min(n_cols, ncol(ex)))
  if (length(use_cols) < 2) return(NULL)

  mat <- ex[genes, use_cols, drop = FALSE]
  storage.mode(mat) <- "numeric"

  long_df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  names(long_df) <- c("Gene", "Column", "Value")
  long_df$Gene <- as.character(long_df$Gene)
  long_df$Column <- as.character(long_df$Column)
  long_df$Value <- suppressWarnings(as.numeric(long_df$Value))
  long_df <- long_df[is.finite(long_df$Value), , drop = FALSE]
  if (nrow(long_df) < 2) return(NULL)

  list(long_df = long_df, genes = genes, columns = use_cols)
}

slopegraph_tufte_sort <- function(long_df, x = "Column", y = "Value", group = "Gene", min.space = 0.05) {
  df <- data.frame(
    x = as.character(long_df[[x]]),
    y = suppressWarnings(as.numeric(long_df[[y]])),
    group = as.character(long_df[[group]]),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$y) & nzchar(df$x) & nzchar(df$group), , drop = FALSE]
  if (nrow(df) == 0) return(NULL)

  x_levels <- unique(df$x)
  group_levels <- unique(df$group)

  grid_df <- expand.grid(x = x_levels, group = group_levels, stringsAsFactors = FALSE)
  df <- merge(df, grid_df, by = c("x", "group"), all.y = TRUE, sort = FALSE)
  df$y[!is.finite(df$y)] <- 0

  ymat <- matrix(0, nrow = length(group_levels), ncol = length(x_levels),
                 dimnames = list(group_levels, x_levels))
  for (ii in seq_len(nrow(df))) {
    ymat[df$group[ii], df$x[ii]] <- df$y[ii]
  }

  ord <- order(ymat[, x_levels[1]], decreasing = FALSE, na.last = TRUE)
  ymat <- ymat[ord, , drop = FALSE]
  group_levels <- rownames(ymat)

  yr <- range(ymat, na.rm = TRUE)
  min_space <- min.space * diff(yr)
  if (!is.finite(min_space) || min_space <= 0) min_space <- 0.05

  yshift <- numeric(nrow(ymat))
  if (nrow(ymat) >= 2) {
    for (i in 2:nrow(ymat)) {
      dmin <- suppressWarnings(min(ymat[i, ] - ymat[i - 1, ], na.rm = TRUE))
      if (!is.finite(dmin)) dmin <- min_space
      yshift[i] <- ifelse(dmin < min_space, min_space - dmin, 0)
    }
  }
  yshift <- cumsum(yshift)

  out <- do.call(rbind, lapply(seq_along(x_levels), function(j) {
    data.frame(
      group = group_levels,
      x = x_levels[j],
      y = as.numeric(ymat[, j]),
      yshift = yshift,
      ypos = as.numeric(ymat[, j]) + yshift,
      stringsAsFactors = FALSE
    )
  }))
  out$x <- factor(out$x, levels = x_levels)
  out$x_idx <- match(as.character(out$x), x_levels)
  out$group <- factor(out$group, levels = group_levels)
  out
}

plot_final_flca_slopegraph <- function(slope_obj, source_label = NULL) {
  sg <- slopegraph_tufte_sort(slope_obj$long_df, x = "Column", y = "Value", group = "Gene", min.space = 0.05)
  if (is.null(sg) || nrow(sg) == 0) return(NULL)

  x_levels <- levels(sg$x)
  left_df <- sg[as.character(sg$x) == x_levels[1], , drop = FALSE]
  right_df <- sg[as.character(sg$x) == x_levels[length(x_levels)], , drop = FALSE]

  ggplot2::ggplot(sg, ggplot2::aes(x = x_idx, y = ypos, group = group)) +
    ggplot2::geom_line(color = "red", linewidth = 0.75, alpha = 0.82) +
    ggplot2::geom_point(shape = 21, fill = "white", color = "black", size = 4.8, stroke = 0.35) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f", y)), size = 3.0, fontface = "bold") +
    ggplot2::geom_text(data = left_df, ggplot2::aes(x = 0.72, y = ypos, label = as.character(group)),
                       inherit.aes = FALSE, hjust = 1, size = 3.2, fontface = "bold") +
    ggplot2::geom_text(data = right_df, ggplot2::aes(x = length(x_levels) + 0.28, y = ypos, label = as.character(group)),
                       inherit.aes = FALSE, hjust = 0, size = 3.2, fontface = "bold") +
    ggplot2::scale_x_continuous(breaks = seq_along(x_levels), labels = x_levels,
                                expand = ggplot2::expansion(add = c(1.25, 1.25))) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(
      title = "3. Slopegraph: final Top-20 after TAAA/FLCA",
      subtitle = paste0("Rows = final FLCA genes/elements; columns = first ", length(x_levels),
                        " sample/numeric columns", if (!is.null(source_label)) paste0(" | ", source_label) else ""),
      x = NULL,
      y = NULL
    ) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      text = ggplot2::element_text(face = "bold"),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, face = "bold"),
      axis.title = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 17),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, face = "bold", size = 11),
      plot.margin = ggplot2::margin(10, 160, 10, 160)
    )
}


make_complete_case_control_confusion <- function(true_label, pred_label) {
  true_label <- as.character(true_label)
  pred_label <- as.character(pred_label)

  keep <- !is.na(true_label) & nzchar(true_label) &
    !is.na(pred_label) & nzchar(pred_label)

  true_label <- true_label[keep]
  pred_label <- pred_label[keep]

  lev <- c("Case", "Control")

  # If labels are not exactly Case/Control, fall back to sorted observed labels.
  observed_levels <- unique(c(true_label, pred_label))
  if (!all(observed_levels %in% lev)) {
    lev <- sort(observed_levels)
  }

  tab <- table(
    Predefined_Label = factor(true_label, levels = lev),
    PostTAAA_Assignment = factor(pred_label, levels = lev)
  )

  # User requested row order:
  # Case/Case, Control/Case, Case/Control, Control/Control.
  out <- expand.grid(
    Predefined_Label = lev,
    PostTAAA_Assignment = lev,
    stringsAsFactors = FALSE
  )
  out$Count <- as.integer(tab[cbind(out$Predefined_Label, out$PostTAAA_Assignment)])

  # For Case/Control, make the order exactly as requested.
  if (identical(lev, c("Case", "Control"))) {
    out <- out[c(1, 2, 3, 4), , drop = FALSE]
  }

  rownames(out) <- NULL
  out
}

compute_case_control_kappa_from_confusion <- function(confusion_df) {
  if (is.null(confusion_df) || nrow(confusion_df) == 0) {
    return(list(kappa = NA_real_, observed = NA_real_, expected = NA_real_))
  }

  true <- rep(confusion_df$Predefined_Label, confusion_df$Count)
  pred <- rep(confusion_df$PostTAAA_Assignment, confusion_df$Count)

  if (length(true) == 0) {
    return(list(kappa = NA_real_, observed = NA_real_, expected = NA_real_))
  }

  kap <- compute_cohen_kappa(true, pred)
  list(kappa = kap$kappa, observed = kap$observed, expected = kap$expected)
}

make_taaa_kappa_metric_table <- function(taaa_result) {
  if (is.null(taaa_result)) {
    return(data.frame(Metric = "Cohen kappa coefficient", Value = "NA"))
  }

  data.frame(
    Metric = c(
      "Cohen kappa coefficient (κ)",
      "Observed agreement",
      "Expected agreement",
      "0/1 orientation"
    ),
    Value = c(
      ifelse(is.finite(taaa_result$kappa), sprintf("%.4f", taaa_result$kappa), "NA"),
      ifelse(is.finite(taaa_result$observed), sprintf("%.2f%%", 100 * taaa_result$observed), "NA"),
      ifelse(is.finite(taaa_result$expected), sprintf("%.2f%%", 100 * taaa_result$expected), "NA"),
      taaa_result$orientation
    ),
    stringsAsFactors = FALSE
  )
}


make_flca_single_link_edges <- function(taaa_result) {
  if (is.null(taaa_result) || is.null(taaa_result$gene_cluster_df)) {
    return(data.frame(from = character(), to = character(), weight = numeric(), cluster = character(), stringsAsFactors = FALSE))
  }

  node_df <- taaa_result$gene_cluster_df
  leaders <- unique(as.character(taaa_result$leaders))
  leader_map <- setNames(as.character(node_df$FLCA_LeaderTheme), as.character(node_df$Gene))
  cluster_map <- setNames(as.character(node_df$TAAA_GeneCluster), as.character(node_df$Gene))
  strength_map <- setNames(as.numeric(node_df$CoWordStrength), as.character(node_df$Gene))
  logfc_map <- setNames(as.numeric(node_df$logFC), as.character(node_df$Gene))

  edges <- lapply(as.character(node_df$Gene), function(g) {
    leader <- leader_map[g]
    if (is.na(leader) || !nzchar(leader) || g == leader) return(NULL)

    w <- 1
    if (!is.null(taaa_result$cooc_edges) && nrow(taaa_result$cooc_edges) > 0) {
      hit <- taaa_result$cooc_edges[
        taaa_result$cooc_edges$from == g & taaa_result$cooc_edges$to == leader, ,
        drop = FALSE
      ]
      if (nrow(hit) == 0) {
        hit <- taaa_result$cooc_edges[
          taaa_result$cooc_edges$from == leader & taaa_result$cooc_edges$to == g, ,
          drop = FALSE
        ]
      }
      if (nrow(hit) > 0 && is.finite(hit$weight[1])) w <- hit$weight[1]
    }

    data.frame(
      from = g,
      to = leader,
      weight = w,
      cluster = cluster_map[g],
      from_strength = strength_map[g],
      to_strength = strength_map[leader],
      from_logFC = logfc_map[g],
      to_logFC = logfc_map[leader],
      stringsAsFactors = FALSE
    )
  })

  edge_df <- do.call(rbind, Filter(Negate(is.null), edges))
  if (is.null(edge_df)) {
    edge_df <- data.frame(from = character(), to = character(), weight = numeric(), cluster = character(), stringsAsFactors = FALSE)
  }

  edge_df <- edge_df %>% dplyr::arrange(cluster, dplyr::desc(weight), from, to)
  rownames(edge_df) <- NULL
  edge_df
}

make_flca_single_link_nodes <- function(taaa_result) {
  if (is.null(taaa_result) || is.null(taaa_result$gene_cluster_df)) {
    return(data.frame())
  }

  node_df <- taaa_result$gene_cluster_df
  leaders <- unique(as.character(taaa_result$leaders))
  node_df <- node_df %>%
    dplyr::mutate(
      is_leader = Gene %in% leaders,
      node_color = dplyr::case_when(
        TAAA_GeneCluster == "0" ~ "tomato",
        TAAA_GeneCluster == "1" ~ "steelblue",
        TRUE ~ "grey70"
      ),
      node_size = ifelse(
        is.finite(CoWordStrength),
        ifelse(is_leader, 14, 8 + 3 * CoWordStrength / max(CoWordStrength, na.rm = TRUE)),
        ifelse(is_leader, 14, 8)
      )
    )
  node_df
}


# ---- 12B FLCA Process visuals based on final top genes ------------------------
make_flca_process_nodes <- function(taaa_result) {
  nd <- make_flca_single_link_nodes(taaa_result)
  if (is.null(nd) || nrow(nd) == 0) return(data.frame())

  # User-requested display variables:
  #   count = value
  #   edge/WCD = value2
  if (!"Count" %in% names(nd)) nd$Count <- nd$CoWordStrength
  if (!"EdgeWCD" %in% names(nd)) nd$EdgeWCD <- 0

  nd$value <- suppressWarnings(as.numeric(nd$Count))
  nd$value2 <- round(suppressWarnings(as.numeric(nd$EdgeWCD)), 2)

  nd$value[!is.finite(nd$value)] <- 0
  nd$value2[!is.finite(nd$value2)] <- 0

  nd$name <- as.character(nd$Gene)
  nd$carac <- as.character(nd$TAAA_GeneCluster)
  nd
}

make_flca_process_full_edges <- function(taaa_result) {
  if (is.null(taaa_result) || is.null(taaa_result$cooc_edges)) {
    return(data.frame(from = character(), to = character(), weight = numeric()))
  }

  genes <- as.character(taaa_result$selected_genes)
  ed <- as.data.frame(taaa_result$cooc_edges, stringsAsFactors = FALSE)
  if (!all(c("from", "to", "weight") %in% names(ed))) {
    return(data.frame(from = character(), to = character(), weight = numeric()))
  }

  ed <- ed %>%
    dplyr::filter(from %in% genes, to %in% genes, from != to) %>%
    dplyr::mutate(
      a = pmin(as.character(from), as.character(to)),
      b = pmax(as.character(from), as.character(to))
    ) %>%
    dplyr::group_by(a, b) %>%
    dplyr::summarise(weight = max(as.numeric(weight), na.rm = TRUE), .groups = "drop") %>%
    dplyr::transmute(from = a, to = b, weight = weight) %>%
    dplyr::filter(is.finite(weight), weight > 0) %>%
    dplyr::arrange(dplyr::desc(weight), from, to)

  as.data.frame(ed, stringsAsFactors = FALSE)
}

make_flca_cluster_summary <- function(taaa_result) {
  nd <- make_flca_process_nodes(taaa_result)
  ed <- make_flca_single_link_edges(taaa_result)
  if (nrow(nd) == 0) return(data.frame())

  out <- nd %>%
    dplyr::group_by(TAAA_GeneCluster, FLCA_LeaderTheme) %>%
    dplyr::summarise(
      n_genes = dplyr::n(),
      mean_log10P = mean(value, na.rm = TRUE),
      mean_abs_logFC = mean(value2, na.rm = TRUE),
      total_coword_strength = sum(CoWordStrength, na.rm = TRUE),
      genes = paste(Gene, collapse = "; "),
      .groups = "drop"
    ) %>%
    dplyr::arrange(TAAA_GeneCluster, dplyr::desc(total_coword_strength))

  if (nrow(ed) > 0) {
    ec <- ed %>%
      dplyr::group_by(cluster) %>%
      dplyr::summarise(n_single_links = dplyr::n(), total_WCD = sum(weight, na.rm = TRUE), .groups = "drop")
    out <- out %>% dplyr::left_join(ec, by = c("TAAA_GeneCluster" = "cluster"))
  } else {
    out$n_single_links <- 0
    out$total_WCD <- 0
  }

  as.data.frame(out, stringsAsFactors = FALSE)
}

make_flca_silhouette_data <- function(taaa_result) {
  nd <- make_flca_process_nodes(taaa_result)
  full_ed <- make_flca_process_full_edges(taaa_result)
  if (nrow(nd) == 0) return(data.frame())

  genes <- as.character(nd$Gene)
  cl <- setNames(as.character(nd$TAAA_GeneCluster), genes)

  W <- matrix(0, nrow = length(genes), ncol = length(genes), dimnames = list(genes, genes))
  if (nrow(full_ed) > 0) {
    for (i in seq_len(nrow(full_ed))) {
      a <- as.character(full_ed$from[i])
      b <- as.character(full_ed$to[i])
      w <- suppressWarnings(as.numeric(full_ed$weight[i]))
      if (a %in% genes && b %in% genes && is.finite(w)) {
        W[a, b] <- w
        W[b, a] <- w
      }
    }
  }

  maxw <- max(W, na.rm = TRUE)
  if (!is.finite(maxw) || maxw <= 0) maxw <- 1

  D <- 1 - W / maxw
  diag(D) <- 0

  sil <- lapply(genes, function(g) {
    same <- genes[cl[genes] == cl[g] & genes != g]
    other_clusters <- setdiff(unique(cl), cl[g])

    a <- if (length(same) > 0) mean(D[g, same], na.rm = TRUE) else 0

    b_vals <- vapply(other_clusters, function(cc) {
      oth <- genes[cl[genes] == cc]
      if (length(oth) == 0) return(NA_real_)
      mean(D[g, oth], na.rm = TRUE)
    }, numeric(1))

    b <- suppressWarnings(min(b_vals, na.rm = TRUE))
    if (!is.finite(b)) b <- 0

    sw <- if (max(a, b) > 0) (b - a) / max(a, b) else 0

    w <- W[g, ]
    w[g] <- NA_real_
    if (all(!is.finite(w)) || max(w, na.rm = TRUE) <= 0) {
      nn <- same[1]
      if (length(nn) == 0 || is.na(nn)) nn <- setdiff(genes, g)[1]
      wsel <- NA_real_
    } else {
      nn <- names(which.max(w))
      wsel <- max(w, na.rm = TRUE)
    }

    data.frame(
      name = g,
      carac = cl[g],
      cluster = paste0("C", cl[g]),
      sil_width = sw,
      value = nd$value[match(g, nd$Gene)],
      value2 = round(nd$value2[match(g, nd$Gene)], 2),
      wsel = wsel,
      role = ifelse(g %in% as.character(taaa_result$leaders), "leader", "follower"),
      neighbor_name = nn,
      neighborC = cl[nn],
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, sil)
  out <- out %>%
    dplyr::arrange(carac, dplyr::desc(value), dplyr::desc(sil_width))
  rownames(out) <- NULL
  as.data.frame(out, stringsAsFactors = FALSE)
}

make_flca_quality_results <- function(taaa_result) {
  sil <- make_flca_silhouette_data(taaa_result)
  nd <- make_flca_process_nodes(taaa_result)
  ed <- make_flca_process_full_edges(taaa_result)

  if (nrow(sil) == 0) return(data.frame())

  g <- if (nrow(ed) > 0) {
    igraph::graph_from_data_frame(ed, directed = FALSE, vertices = nd)
  } else {
    igraph::make_empty_graph(n = nrow(nd), directed = FALSE) %>%
      igraph::set_vertex_attr("name", value = nd$Gene)
  }

  mem <- as.integer(factor(nd$TAAA_GeneCluster[match(igraph::V(g)$name, nd$Gene)]))
  Q <- tryCatch(igraph::modularity(g, mem, weights = igraph::E(g)$weight), error = function(e) NA_real_)
  if (!is.finite(Q)) Q <- 0

  overall <- data.frame(
    Cluster = "OVERALL",
    n = nrow(sil),
    SS = mean(sil$sil_width, na.rm = TRUE),
    Qw = Q,
    Qu = Q,
    Leader = paste(unique(as.character(taaa_result$leaders)), collapse = "; "),
    stringsAsFactors = FALSE
  )

  bycl <- sil %>%
    dplyr::group_by(carac) %>%
    dplyr::summarise(
      Cluster = paste0("C", dplyr::first(carac)),
      n = dplyr::n(),
      SS = mean(sil_width, na.rm = TRUE),
      Qw = Q,
      Qu = Q,
      Leader = paste(unique(nd$FLCA_LeaderTheme[match(name, nd$Gene)]), collapse = "; "),
      .groups = "drop"
    ) %>%
    dplyr::select(Cluster, n, SS, Qw, Qu, Leader)

  as.data.frame(rbind(overall, bycl), stringsAsFactors = FALSE)
}

plot_flca_static_network <- function(taaa_result, edge_type = c("full", "single"), title = "FLCA network") {
  edge_type <- match.arg(edge_type)
  nd <- make_flca_process_nodes(taaa_result)
  ed <- if (edge_type == "full") make_flca_process_full_edges(taaa_result) else make_flca_single_link_edges(taaa_result)

  if (nrow(nd) == 0) {
    plot.new(); text(0.5, 0.5, "No nodes available", cex = 1.3)
    return(invisible(NULL))
  }

  if (edge_type == "single" && nrow(ed) > 0) {
    ed2 <- ed[, c("from", "to", "weight"), drop = FALSE]
    directed <- TRUE
  } else if (nrow(ed) > 0) {
    ed2 <- ed[, c("from", "to", "weight"), drop = FALSE]
    directed <- FALSE
  } else {
    ed2 <- data.frame(from = character(), to = character(), weight = numeric())
    directed <- edge_type == "single"
  }

  g <- if (nrow(ed2) > 0) {
    igraph::graph_from_data_frame(ed2, directed = directed, vertices = nd)
  } else {
    igraph::make_empty_graph(n = nrow(nd), directed = directed) %>%
      igraph::set_vertex_attr("name", value = nd$Gene)
  }

  vmatch <- match(igraph::V(g)$name, nd$Gene)
  igraph::V(g)$color <- nd$node_color[vmatch]
  igraph::V(g)$size <- nd$node_size[vmatch]
  igraph::V(g)$frame.color <- ifelse(nd$is_leader[vmatch], "black", "grey35")
  igraph::V(g)$label.cex <- ifelse(nd$is_leader[vmatch], 0.95, 0.78)
  igraph::V(g)$label.color <- "black"

  if (igraph::ecount(g) > 0) {
    ew <- suppressWarnings(as.numeric(igraph::E(g)$weight))
    ew[!is.finite(ew)] <- 1
    igraph::E(g)$width <- 1 + 4 * ew / max(ew, na.rm = TRUE)
    igraph::E(g)$color <- if (directed) "grey40" else "grey70"
    igraph::E(g)$arrow.size <- if (directed) 0.35 else 0
    igraph::E(g)$curved <- if (directed) 0.05 else 0
  }

  set.seed(123)
  lay <- if (igraph::ecount(g) > 0) igraph::layout_with_fr(g) else igraph::layout_in_circle(g)

  plot(g, layout = lay, main = title, vertex.label.family = "sans", margin = 0.12)
  legend(
    "topleft",
    legend = c("Cluster 0", "Cluster 1", "Leader gene"),
    col = c("tomato", "steelblue", "black"),
    pch = c(16, 16, 21),
    pt.bg = c("tomato", "steelblue", "white"),
    pt.cex = c(1.3, 1.3, 1.6),
    bty = "n"
  )
}


# Plot a co-word FLCA network after cluster leaders are known.
# Works for text-input mode (Term/ClusterLeader) and numeric-unlabeled mode
# (Gene/FLCA_LeaderTheme) so the TAAA co-word FLCA tab always has a graph.
plot_coword_flca_network <- function(edges, term_df, title = "TAAA co-word FLCA network after clustering", max_nodes = 50) {
  edges <- as.data.frame(edges %||% data.frame(), stringsAsFactors = FALSE)
  term_df <- as.data.frame(term_df %||% data.frame(), stringsAsFactors = FALSE)

  if (nrow(term_df) == 0) {
    plot.new(); text(0.5, 0.5, "No FLCA cluster table is available", cex = 1.3, font = 2)
    return(invisible(NULL))
  }

  name_col <- intersect(c("Term", "Gene", "name", "Name", "Element"), names(term_df))[1]
  leader_col <- intersect(c("ClusterLeader", "FLCA_LeaderTheme", "TAAA_LeaderTheme", "Leader"), names(term_df))[1]
  freq_col <- intersect(c("Frequency", "Number", "Count", "CoWordStrength", "Strength", "TokenFrequency"), names(term_df))[1]

  if (is.na(name_col) || !nzchar(name_col)) {
    plot.new(); text(0.5, 0.5, "No term/gene column is available for the network", cex = 1.3, font = 2)
    return(invisible(NULL))
  }
  if (is.na(leader_col) || !nzchar(leader_col)) leader_col <- name_col

  nd <- data.frame(
    name = as.character(term_df[[name_col]]),
    leader = as.character(term_df[[leader_col]]),
    stringsAsFactors = FALSE
  )
  nd$name <- trim_text(nd$name)
  nd$leader <- trim_text(nd$leader)
  nd$leader[is.na(nd$leader) | !nzchar(nd$leader)] <- nd$name[is.na(nd$leader) | !nzchar(nd$leader)]

  if (!is.na(freq_col) && nzchar(freq_col)) {
    nd$freq <- suppressWarnings(as.numeric(term_df[[freq_col]]))
  } else {
    nd$freq <- 1
  }
  nd$freq[!is.finite(nd$freq)] <- 1
  nd <- nd[!is.na(nd$name) & nzchar(nd$name), , drop = FALSE]
  nd <- nd[!duplicated(nd$name), , drop = FALSE]
  nd <- nd[order(-nd$freq, nd$leader, nd$name), , drop = FALSE]
  if (nrow(nd) > max_nodes) nd <- nd[seq_len(max_nodes), , drop = FALSE]

  if (!all(c("from", "to") %in% names(edges))) {
    edges <- data.frame(from = character(), to = character(), weight = numeric(), stringsAsFactors = FALSE)
  }
  if (!"weight" %in% names(edges)) edges$weight <- 1
  edges$from <- as.character(edges$from)
  edges$to <- as.character(edges$to)
  edges$weight <- suppressWarnings(as.numeric(edges$weight))
  edges$weight[!is.finite(edges$weight)] <- 1
  edges <- edges[edges$from %in% nd$name & edges$to %in% nd$name & edges$from != edges$to, , drop = FALSE]

  g <- if (nrow(edges) > 0) {
    igraph::graph_from_data_frame(edges[, c("from", "to", "weight"), drop = FALSE], directed = FALSE, vertices = nd)
  } else {
    igraph::make_empty_graph(n = nrow(nd), directed = FALSE) %>% igraph::set_vertex_attr("name", value = nd$name)
  }

  vmatch <- match(igraph::V(g)$name, nd$name)
  leaders <- unique(nd$leader)
  pal <- grDevices::hcl.colors(max(3, length(leaders)), "Dark 3")
  leader_cols <- stats::setNames(pal[seq_along(leaders)], leaders)
  igraph::V(g)$color <- leader_cols[nd$leader[vmatch]]
  igraph::V(g)$frame.color <- ifelse(igraph::V(g)$name %in% nd$leader, "black", "grey35")
  igraph::V(g)$size <- 8 + 14 * sqrt(pmax(nd$freq[vmatch], 1)) / sqrt(max(nd$freq, na.rm = TRUE))
  igraph::V(g)$label.cex <- ifelse(igraph::V(g)$name %in% nd$leader, 0.95, 0.78)
  igraph::V(g)$label.color <- "black"

  if (igraph::ecount(g) > 0) {
    ew <- suppressWarnings(as.numeric(igraph::E(g)$weight))
    ew[!is.finite(ew)] <- 1
    igraph::E(g)$width <- 1 + 4 * ew / max(ew, na.rm = TRUE)
    igraph::E(g)$color <- "grey65"
    igraph::E(g)$curved <- 0.05
  }

  set.seed(123)
  lay <- if (igraph::ecount(g) > 0) igraph::layout_with_fr(g) else igraph::layout_in_circle(g)
  plot(
    g,
    layout = lay,
    main = title,
    vertex.label.family = "sans",
    vertex.label.font = 2,
    margin = 0.12
  )
  legend(
    "topleft",
    legend = utils::head(leaders, 12),
    col = utils::head(leader_cols, 12),
    pch = 16,
    pt.cex = 1.2,
    cex = 0.85,
    bty = "n",
    text.font = 2
  )
  invisible(g)
}

make_taaa_leader_frequency_table <- function(taaa_result) {
  if (is.null(taaa_result) || is.null(taaa_result$assignment_df)) return(data.frame())
  df <- as.data.frame(taaa_result$assignment_df, stringsAsFactors = FALSE)
  if (!"TAAA_LeaderTheme" %in% names(df)) return(data.frame())
  out <- df %>%
    dplyr::filter(!is.na(TAAA_LeaderTheme), nzchar(TAAA_LeaderTheme)) %>%
    dplyr::group_by(ClusterLeader = TAAA_LeaderTheme) %>%
    dplyr::summarise(
      Number = dplyr::n(),
      SampleIDs = paste(SampleID, collapse = "; "),
      PredefinedLabels = paste(unique(Predefined_Label), collapse = "; "),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(Number), ClusterLeader)
  total_n <- sum(out$Number, na.rm = TRUE)
  out$Percentage <- if (total_n > 0) round(100 * out$Number / total_n, 2) else 0
  out %>% dplyr::select(ClusterLeader, Number, Percentage, SampleIDs, PredefinedLabels)
}

make_taaa_term_frequency_table <- function(taaa_result) {
  if (is.null(taaa_result) || is.null(taaa_result$gene_cluster_df)) return(data.frame())
  df <- as.data.frame(taaa_result$gene_cluster_df, stringsAsFactors = FALSE)
  gene_col <- if ("Gene" %in% names(df)) "Gene" else names(df)[1]
  leader_col <- if ("FLCA_LeaderTheme" %in% names(df)) "FLCA_LeaderTheme" else if ("ClusterLeader" %in% names(df)) "ClusterLeader" else gene_col
  count_col <- intersect(c("Count", "Number", "CoWordStrength"), names(df))[1]
  out <- data.frame(
    Gene = as.character(df[[gene_col]]),
    ClusterLeader = as.character(df[[leader_col]]),
    stringsAsFactors = FALSE
  )
  out$Number <- if (!is.na(count_col) && nzchar(count_col)) suppressWarnings(as.numeric(df[[count_col]])) else 1
  out$Number[!is.finite(out$Number)] <- 0
  copy_cols <- intersect(c("TAAA_GeneCluster", "CoWordStrength", "EdgeWCD", "logFC", "pvalue", "log10P"), names(df))
  if (length(copy_cols)) out <- cbind(out, df[, copy_cols, drop = FALSE])
  out[order(out$ClusterLeader, -out$Number, out$Gene), , drop = FALSE]
}

plot_flca_sankey_static <- function(taaa_result) {
  plot_flca_sankeymatic_static(taaa_result)
}

plot_flca_ssplot_static <- function(taaa_result) {
  inp <- make_flca_real_ss_inputs(taaa_result)

  if (nrow(inp$sil_df) == 0) {
    plot.new()
    text(0.5, 0.5, "No silhouette data available", cex = 1.3, font = 2)
    return(invisible(NULL))
  }

  # Real renderSSplot-style panel from uploaded renderSSplot(85).R.
  render_panel(
    sil_df = inp$sil_df,
    nodes0 = inp$nodes0,
    results = inp$results,
    res = list(W_km = inp$W_km),
    nodes = inp$nodes0,
    top_n = nrow(inp$sil_df),
    font_scale = 0.86,
    aac_side = "left",
    neighbor_side = "right",
    neighbor_on_bar = TRUE,
    footer_label = sprintf("Made in GEO/TAAA-FLCA using renderSSplot(85).R on %s", Sys.Date()),
    footer_adj = 0
  )
}

plot_flca_kano_static <- function(taaa_result) {
  nd <- make_flca_process_nodes(taaa_result)

  if (nrow(nd) < 2) {
    plot.new()
    text(0.5, 0.5, "No Kano data available", cex = 1.3, font = 2)
    return(invisible(NULL))
  }

  df <- nd %>%
    dplyr::transmute(
      name = as.character(Gene),
      value = suppressWarnings(as.numeric(Count)),
      value2 = round(suppressWarnings(as.numeric(EdgeWCD)), 2),
      carac = as.factor(TAAA_GeneCluster),
      size_plot = sqrt(pmax(suppressWarnings(as.numeric(Count)), 1))
    )
  df$value[!is.finite(df$value)] <- 0
  df$value2[!is.finite(df$value2)] <- 0
  df$size_plot[!is.finite(df$size_plot)] <- 1

  mean_x <- mean(df$value2, na.rm = TRUE)
  mean_y <- mean(df$value, na.rm = TRUE)

  x_rng <- range(df$value2, na.rm = TRUE)
  y_rng <- range(df$value,  na.rm = TRUE)
  dx <- diff(x_rng); if (!is.finite(dx) || dx <= 0) dx <- max(1, abs(mean_x) * 0.15)
  dy <- diff(y_rng); if (!is.finite(dy) || dy <= 0) dy <- max(1, abs(mean_y) * 0.15)

  # Wider, but not extreme, x-axis. Keeps WCD consistent with SSplot.
  xlim <- c(x_rng[1] - 1.20 * dx, x_rng[2] + 1.20 * dx)
  ylim <- c(y_rng[1] - 0.70 * dy, y_rng[2] + 0.70 * dy)

  # Kano wings/circles following kano.R geometry, but drawn without coord_fixed
  # so the Shiny panel is filled rather than compressed into a small strip.
  t <- seq(0, 1, length.out = 500)
  spread_x <- max(diff(xlim) * 0.58, dx * 2.2)
  spread_y <- max(diff(ylim) * 0.64, dy * 2.4)

  lower_curve <- data.frame(
    x = t * spread_x - spread_x / 2 + mean_x,
    y = mean_y - spread_y * (1 - t)^2
  )
  upper_curve <- data.frame(
    x = -t * spread_x + spread_x / 2 + mean_x,
    y = mean_y + spread_y * (1 - t)^2
  )
  wing_poly <- rbind(upper_curve, lower_curve[rev(seq_len(nrow(lower_curve))), ])

  theta <- seq(0, 2 * pi, length.out = 600)
  rx_outer <- spread_x * 0.30
  ry_outer <- spread_y * 0.22
  outer_circle <- data.frame(
    x = mean_x + rx_outer * cos(theta),
    y = mean_y + ry_outer * sin(theta)
  )

  rx_inner <- rx_outer * 0.36
  ry_inner <- ry_outer * 0.36
  inner_circle <- data.frame(
    x = mean_x + rx_inner * cos(theta),
    y = mean_y + ry_inner * sin(theta)
  )

  rx_mid <- rx_inner * 2
  ry_mid <- ry_inner * 2
  mid_circle <- data.frame(
    x = mean_x + rx_mid * cos(theta),
    y = mean_y + ry_mid * sin(theta)
  )

  lev <- levels(df$carac)
  pal <- grDevices::hcl.colors(max(3, length(lev)), "Dark 3")
  colmap <- stats::setNames(pal[seq_along(lev)], lev)
  df$fill_col <- unname(colmap[as.character(df$carac)])

  ggplot2::ggplot(df, ggplot2::aes(x = value2, y = value)) +
    ggplot2::geom_vline(xintercept = mean_x, color = "red", linetype = "dotted", linewidth = 0.9, alpha = 0.85) +
    ggplot2::geom_hline(yintercept = mean_y, color = "red", linetype = "dotted", linewidth = 0.9, alpha = 0.85) +
    ggplot2::geom_polygon(data = wing_poly, ggplot2::aes(x = x, y = y), inherit.aes = FALSE,
                          fill = "lightskyblue1", alpha = 0.18, color = NA) +
    ggplot2::geom_polygon(data = inner_circle, ggplot2::aes(x = x, y = y), inherit.aes = FALSE,
                          fill = "white", color = NA) +
    ggplot2::geom_path(data = inner_circle, ggplot2::aes(x = x, y = y), inherit.aes = FALSE,
                       color = "purple", linewidth = 0.55) +
    ggplot2::geom_path(data = mid_circle, ggplot2::aes(x = x, y = y), inherit.aes = FALSE,
                       color = "hotpink3", linewidth = 0.45) +
    ggplot2::geom_path(data = outer_circle, ggplot2::aes(x = x, y = y), inherit.aes = FALSE,
                       color = "hotpink3", linewidth = 0.45) +
    ggplot2::geom_line(data = lower_curve, ggplot2::aes(x = x, y = y), inherit.aes = FALSE,
                       color = "blue", linewidth = 2.2) +
    ggplot2::geom_line(data = upper_curve, ggplot2::aes(x = x, y = y), inherit.aes = FALSE,
                       color = "blue", linewidth = 2.2) +
    ggplot2::geom_point(ggplot2::aes(size = size_plot, fill = fill_col),
                        shape = 21, color = "black", alpha = 0.92) +
    ggrepel::geom_text_repel(ggplot2::aes(label = name), size = 4.0, max.overlaps = 200) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_size(range = c(5, 16)) +
    ggplot2::scale_x_continuous(limits = xlim, breaks = pretty(xlim, n = 6),
                                labels = function(x) sprintf("%.2f", x)) +
    ggplot2::scale_y_continuous(limits = ylim, breaks = pretty(ylim, n = 6)) +
    ggplot2::coord_cartesian(xlim = xlim, ylim = ylim, clip = "off") +
    ggplot2::theme_minimal(base_size = 15) +
    ggplot2::theme(
      aspect.ratio = 1,
      plot.title = ggplot2::element_text(size = 20, face = "bold", hjust = 0.5),
      axis.title = ggplot2::element_text(size = 15, face = "bold"),
      axis.text = ggplot2::element_text(size = 12),
      legend.position = "bottom",
      plot.margin = ggplot2::margin(22, 45, 35, 45)
    ) +
    ggplot2::labs(
      title = "12B Step 6b. Real Kano plot: Count vs edge WCD",
      x = "value2: edge WCD",
      y = "value: count",
      size = "size_plot"
    )
}

plot_flca_chord_like_static <- function(taaa_result) {
  # Real circlize-based chord diagram, replacing the previous simple igraph circle.
  chd <- make_taaa_chord_data_real(taaa_result, use_edges = "single")
  plot_taaa_chord_real_static(chd)
}

make_flca_process_edge_table <- function(taaa_result) {
  make_flca_single_link_edges(taaa_result) %>%
    dplyr::rename(Follower = from, Leader = to, WCD = weight)
}


make_taaa_sankeymatic_objects <- function(taaa_result) {
  nd <- make_flca_process_nodes(taaa_result)
  ed <- make_flca_single_link_edges(taaa_result)

  if (is.null(nd) || nrow(nd) == 0) {
    return(list(nodes = data.frame(), edges = data.frame(), code = character(0), group_colors = character(0)))
  }

  nd <- nd %>%
    dplyr::transmute(
      name = as.character(Gene),
      value = round(suppressWarnings(as.numeric(Count)), 0),
      group = as.character(TAAA_GeneCluster),
      carac = as.character(TAAA_GeneCluster),
      value2 = round(suppressWarnings(as.numeric(EdgeWCD)), 2)
    )
  nd$value[!is.finite(nd$value)] <- 0
  nd$value2[!is.finite(nd$value2)] <- 0

  if (is.null(ed) || nrow(ed) == 0) {
    ed <- data.frame(from = character(), to = character(), weight = numeric(), cluster = character(), stringsAsFactors = FALSE)
  }

  ed2 <- ed %>%
    dplyr::transmute(
      source = as.character(from),
      target = as.character(to),
      value = round(suppressWarnings(as.numeric(weight)), 2),
      group = as.character(cluster)
    ) %>%
    dplyr::filter(
      source %in% nd$name,
      target %in% nd$name,
      source != target,
      is.finite(value),
      value > 0
    )

  specified_colors <- c(
    "#FF0000", "#0000FF", "#998000", "#008000", "#800080", "#FFC0CB",
    "#000000", "#ADD8E6", "#FF4500", "#A52A2A", "#8B4513", "#FF8C00",
    "#32CD32", "#4682B4", "#9400D3", "#FFD700", "#C0C0C0", "#DC143C",
    "#1E90FF", "#8B4513", "#FF8C00", "#32CD32", "#4682B4", "#9400D3"
  )
  groups <- unique(nd$group)
  group_colors <- stats::setNames(specified_colors[seq_along(groups)], groups)

  nd$color <- group_colors[as.character(nd$group)]
  nd$label <- paste0(nd$name, ": ", nd$value)

  lookup_label <- stats::setNames(nd$label, nd$name)
  if (nrow(ed2) > 0) {
    ed2$source_label <- lookup_label[ed2$source]
    ed2$target_label <- lookup_label[ed2$target]
  } else {
    ed2$source_label <- character(0)
    ed2$target_label <- character(0)
  }

  # Sort SankeyMATIC links and color definitions by cluster instead of edge order.
  nd_order <- nd %>%
    dplyr::mutate(
      group_num = suppressWarnings(as.numeric(as.character(group))),
      group_key = ifelse(is.finite(group_num), sprintf("%04.0f", group_num), as.character(group))
    ) %>%
    dplyr::arrange(group_key, dplyr::desc(value), name)

  rank_map <- stats::setNames(seq_len(nrow(nd_order)), nd_order$name)

  if (nrow(ed2) > 0) {
    ed2$source_rank <- rank_map[ed2$source]
    ed2$target_rank <- rank_map[ed2$target]
    ed2 <- ed2 %>%
      dplyr::arrange(source_rank, target_rank, dplyr::desc(value), source, target)
  }

  link_text <- if (nrow(ed2) > 0) {
    paste0(ed2$source_label, " [", sprintf("%.2f", ed2$value), "] ", ed2$target_label, " #000000")
  } else character(0)

  color_text <- paste0(": ", nd_order$label, " ", nd_order$color)

  list(
    nodes = nd,
    edges = ed2,
    code = c(link_text, color_text),
    group_colors = group_colors
  )
}

make_taaa_sankeymatic_code <- function(taaa_result) {
  obj <- make_taaa_sankeymatic_objects(taaa_result)
  paste(obj$code, collapse = "\n")
}

plot_flca_sankeymatic_static <- function(taaa_result) {
  obj <- make_taaa_sankeymatic_objects(taaa_result)
  nd <- obj$nodes
  ed <- obj$edges

  if (nrow(nd) == 0) {
    graphics::plot.new()
    graphics::text(0.5, 0.5, "No Sankey nodes available", cex = 1.5, font = 2)
    return(invisible(NULL))
  }

  graphics::par(mar = c(2.8, 2.4, 4.2, 2.4), xpd = NA)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1))
  graphics::title("12B Step 5. SankeyMATIC-style FLCA flow", cex.main = 1.75, font.main = 2)

  if (nrow(ed) == 0) {
    graphics::text(0.5, 0.5, "No single-link edges available", cex = 1.35, font = 2)
    return(invisible(NULL))
  }

  # HARD top-to-bottom sorting:
  # 1) FLCA cluster/color block
  # 2) Count/value descending
  # 3) gene name
  node_group_map <- stats::setNames(as.character(nd$group), nd$name)
  node_value_map <- stats::setNames(suppressWarnings(as.numeric(nd$value)), nd$name)
  node_label_map <- stats::setNames(as.character(nd$label), nd$name)
  node_color_map <- stats::setNames(as.character(nd$color), nd$name)

  source_order_df <- data.frame(source = unique(ed$source), stringsAsFactors = FALSE) %>%
    dplyr::mutate(
      source_cluster = node_group_map[source],
      source_color = node_color_map[source],
      source_cluster_num = suppressWarnings(as.numeric(as.character(source_cluster))),
      source_cluster_key = ifelse(
        is.finite(source_cluster_num),
        sprintf("%04.0f", source_cluster_num),
        paste0("Z_", as.character(source_cluster))
      ),
      source_count = suppressWarnings(as.numeric(node_value_map[source])),
      source_count = ifelse(is.finite(source_count), source_count, 0)
    ) %>%
    dplyr::arrange(source_cluster_key, source_color, dplyr::desc(source_count), source)

  target_order_df <- data.frame(target = unique(ed$target), stringsAsFactors = FALSE) %>%
    dplyr::mutate(
      target_cluster = node_group_map[target],
      target_color = node_color_map[target],
      target_cluster_num = suppressWarnings(as.numeric(as.character(target_cluster))),
      target_cluster_key = ifelse(
        is.finite(target_cluster_num),
        sprintf("%04.0f", target_cluster_num),
        paste0("Z_", as.character(target_cluster))
      ),
      target_count = suppressWarnings(as.numeric(node_value_map[target])),
      target_count = ifelse(is.finite(target_count), target_count, 0)
    ) %>%
    dplyr::arrange(target_cluster_key, target_color, dplyr::desc(target_count), target)

  left_names <- source_order_df$source
  right_names <- target_order_df$target

  # Add visible vertical gap between clusters.
  make_clustered_y <- function(names_vec, cluster_vec, top = 0.91, bottom = 0.09, gap = 0.070) {
    n <- length(names_vec)
    if (n == 0) return(stats::setNames(numeric(0), character(0)))
    if (n == 1) return(stats::setNames(mean(c(top, bottom)), names_vec))

    cluster_vec <- as.character(cluster_vec)
    block_list <- split(names_vec, cluster_vec)
    # Keep split order from the already-sorted data frame
    block_keys <- unique(cluster_vec)
    n_gaps <- max(0, length(block_keys) - 1)
    total_gap <- min(0.25, gap * n_gaps)
    usable <- (top - bottom) - total_gap
    if (!is.finite(usable) || usable <= 0) usable <- top - bottom

    yout <- numeric(0)
    nout <- character(0)
    y_cursor <- top
    for (kk in block_keys) {
      b <- block_list[[kk]]
      block_h <- usable * length(b) / n
      if (length(b) == 1) {
        ys <- y_cursor - block_h / 2
      } else {
        ys <- seq(y_cursor, y_cursor - block_h, length.out = length(b))
      }
      yout <- c(yout, ys)
      nout <- c(nout, b)
      y_cursor <- y_cursor - block_h - gap
    }
    stats::setNames(yout, nout)
  }

  y_left <- make_clustered_y(
    left_names,
    source_order_df$source_cluster[match(left_names, source_order_df$source)],
    top = 0.91, bottom = 0.09, gap = 0.075
  )
  y_right <- make_clustered_y(
    right_names,
    target_order_df$target_cluster[match(right_names, target_order_df$target)],
    top = 0.82, bottom = 0.18, gap = 0.090
  )

  xL0 <- 0.145; xL1 <- 0.178
  xR0 <- 0.805; xR1 <- 0.840
  block_h <- 0.022

  max_w <- max(ed$value, na.rm = TRUE)
  if (!is.finite(max_w) || max_w <= 0) max_w <- 1

  # Draw grey ribbons behind nodes.
  for (i in seq_len(nrow(ed))) {
    s <- ed$source[i]
    t <- ed$target[i]
    w <- ed$value[i]
    y1 <- y_left[s]
    y2 <- y_right[t]
    if (!is.finite(y1) || !is.finite(y2)) next

    x <- seq(xL1, xR0, length.out = 160)
    tt <- seq(0, 1, length.out = 160)
    ease <- 3 * tt^2 - 2 * tt^3
    ymid <- (1 - ease) * y1 + ease * y2
    half_w <- 0.004 + 0.026 * (w / max_w)

    graphics::polygon(
      c(x, rev(x)),
      c(ymid - half_w, rev(ymid + half_w)),
      col = grDevices::adjustcolor("grey62", alpha.f = 0.42),
      border = NA
    )
  }

  # Horizontal separators between cluster blocks.
  if (length(left_names) > 1) {
    left_clusters <- as.character(source_order_df$source_cluster[match(left_names, source_order_df$source)])
    split_idx <- which(left_clusters[-1] != left_clusters[-length(left_clusters)])
    for (ii in split_idx) {
      yy <- mean(c(y_left[left_names[ii]], y_left[left_names[ii + 1]]))
      graphics::segments(0.03, yy, 0.94, yy, col = grDevices::adjustcolor("grey30", alpha.f = 0.28), lty = 3, lwd = 1.2)
    }
  }

  # Draw nodes and labels in the already-sorted order.
  for (nm in left_names) {
    y <- y_left[nm]
    graphics::rect(xL0, y - block_h, xL1, y + block_h, col = node_color_map[nm], border = NA)
    graphics::text(xL0 - 0.016, y, node_label_map[nm], adj = c(1, 0.5), cex = 1.18, font = 2)
  }

  for (nm in right_names) {
    y <- y_right[nm]
    graphics::rect(xR0, y - block_h, xR1, y + block_h, col = node_color_map[nm], border = NA)
    graphics::text(xR1 + 0.016, y, node_label_map[nm], adj = c(0, 0.5), cex = 1.28, font = 2)
  }

  # Cluster labels on the far-left side.
  left_clusters <- unique(as.character(source_order_df$source_cluster))
  for (gg in left_clusters) {
    members <- left_names[as.character(source_order_df$source_cluster[match(left_names, source_order_df$source)]) == gg]
    yy <- mean(y_left[members], na.rm = TRUE)
    graphics::text(0.025, yy, paste0("C", gg), adj = c(0, 0.5), cex = 1.12, font = 2, col = node_color_map[members[1]])
  }

  graphics::text(mean(c(xL0, xL1)), 0.035, "Follower/source genes sorted by cluster", cex = 1.12, font = 2)
  graphics::text(mean(c(xR0, xR1)), 0.035, "FLCA leader themes", cex = 1.12, font = 2)
  graphics::mtext("SankeyMATIC code is printed below this plot: source [WCD] target #000000 and : node #HEXCOLOR.", side = 1, line = 0.8, cex = 0.92, font = 2)
  invisible(NULL)
}


make_flca_real_ss_inputs <- function(taaa_result) {
  sil <- make_flca_silhouette_data(taaa_result)
  nd <- make_flca_process_nodes(taaa_result)

  if (nrow(sil) == 0 || nrow(nd) == 0) {
    return(list(sil_df = sil, nodes0 = nd, results = data.frame(), W_km = matrix(0, 0, 0)))
  }

  # render_panel expects integer-like carac, name, value, value2.
  sil$carac <- suppressWarnings(as.integer(as.character(sil$carac)))
  if (any(!is.finite(sil$carac))) sil$carac[!is.finite(sil$carac)] <- 1L
  nd$carac <- suppressWarnings(as.integer(as.character(nd$carac)))
  if (any(!is.finite(nd$carac))) nd$carac[!is.finite(nd$carac)] <- 1L

  nodes0 <- nd %>%
    dplyr::transmute(
      name = as.character(Gene),
      carac = as.integer(carac),
      value = suppressWarnings(as.numeric(value)),
      value2 = suppressWarnings(as.numeric(value2))
    )
  nodes0$value[!is.finite(nodes0$value)] <- 1
  nodes0$value2[!is.finite(nodes0$value2)] <- 0

  genes <- as.character(nodes0$name)
  full_ed <- make_flca_process_full_edges(taaa_result)

  W <- matrix(0, nrow = length(genes), ncol = length(genes), dimnames = list(genes, genes))
  if (nrow(full_ed) > 0) {
    for (i in seq_len(nrow(full_ed))) {
      a <- as.character(full_ed$from[i])
      b <- as.character(full_ed$to[i])
      w <- suppressWarnings(as.numeric(full_ed$weight[i]))
      if (a %in% genes && b %in% genes && is.finite(w)) {
        W[a, b] <- W[a, b] + w
        W[b, a] <- W[b, a] + w
      }
    }
  }

  results <- make_flca_quality_results(taaa_result)
  list(sil_df = sil, nodes0 = nodes0, results = results, W_km = W)
}

make_taaa_chord_data_real <- function(taaa_result, use_edges = c("single", "full")) {
  use_edges <- match.arg(use_edges)
  nd <- make_flca_process_nodes(taaa_result)

  if (nrow(nd) == 0) {
    return(list(
      nodes = data.frame(),
      edges = data.frame(from = character(), to = character(), WCD = numeric()),
      group_colors = character(0),
      note = "No selected nodes are available."
    ))
  }

  nd <- nd %>%
    dplyr::transmute(
      name = as.character(Gene),
      carac = as.character(TAAA_GeneCluster),
      value = suppressWarnings(as.numeric(value)),
      value2 = suppressWarnings(as.numeric(value2)),
      CoWordStrength = suppressWarnings(as.numeric(CoWordStrength)),
      is_leader = Gene %in% as.character(taaa_result$leaders)
    )
  nd$value[!is.finite(nd$value)] <- 1
  nd$value2[!is.finite(nd$value2)] <- 0
  nd$CoWordStrength[!is.finite(nd$CoWordStrength)] <- 1

  if (use_edges == "single") {
    ed0 <- make_flca_single_link_edges(taaa_result)
    ed <- if (nrow(ed0) > 0) {
      data.frame(
        from = as.character(ed0$from),
        to = as.character(ed0$to),
        WCD = suppressWarnings(as.numeric(ed0$weight)),
        cluster = as.character(ed0$cluster),
        stringsAsFactors = FALSE
      )
    } else {
      data.frame(from = character(), to = character(), WCD = numeric(), cluster = character(), stringsAsFactors = FALSE)
    }
  } else {
    ed0 <- make_flca_process_full_edges(taaa_result)
    ed <- if (nrow(ed0) > 0) {
      data.frame(
        from = as.character(ed0$from),
        to = as.character(ed0$to),
        WCD = suppressWarnings(as.numeric(ed0$weight)),
        cluster = NA_character_,
        stringsAsFactors = FALSE
      )
    } else {
      data.frame(from = character(), to = character(), WCD = numeric(), cluster = character(), stringsAsFactors = FALSE)
    }
  }

  ed <- ed[is.finite(ed$WCD) & ed$WCD > 0 & ed$from %in% nd$name & ed$to %in% nd$name & ed$from != ed$to, , drop = FALSE]

  incident <- setNames(rep(0, nrow(nd)), nd$name)
  if (nrow(ed) > 0) {
    for (i in seq_len(nrow(ed))) {
      incident[ed$from[i]] <- incident[ed$from[i]] + ed$WCD[i]
      incident[ed$to[i]] <- incident[ed$to[i]] + ed$WCD[i]
    }
  }

  nd$incident_wcd <- as.numeric(incident[nd$name])
  nd$sector_size <- pmax(nd$value, nd$incident_wcd, 1)

  lev <- sort(unique(as.character(nd$carac)))
  pal <- grDevices::hcl.colors(max(3, length(lev)), "Dark 3")
  cluster_cols <- setNames(pal[seq_along(lev)], lev)
  group_cols <- setNames(unname(cluster_cols[as.character(nd$carac)]), nd$name)

  list(
    nodes = nd,
    edges = ed,
    group_colors = group_cols,
    cluster_colors = cluster_cols,
    note = paste0("Chord diagram uses ", use_edges, " top-gene edges; sector size=max(value, incident WCD, 1).")
  )
}

plot_taaa_chord_real_static <- function(chd) {
  nd <- as.data.frame(chd$nodes, stringsAsFactors = FALSE)
  ed <- as.data.frame(chd$edges, stringsAsFactors = FALSE)

  if (!requireNamespace("circlize", quietly = TRUE)) {
    graphics::plot.new()
    graphics::text(0.5, 0.62, "Install circlize for the real chord diagram:", cex = 1.15, font = 2)
    graphics::text(0.5, 0.52, "install.packages('circlize')", cex = 1.05)
    graphics::text(0.5, 0.40, chd$note, cex = 0.85)
    return(invisible(NULL))
  }

  if (nrow(nd) == 0) {
    graphics::plot.new()
    graphics::text(0.5, 0.5, "No selected Top-20 genes are available.", cex = 1.2, font = 2)
    return(invisible(NULL))
  }

  nd$name <- as.character(nd$name)
  nd$sector_size <- suppressWarnings(as.numeric(nd$sector_size))
  nd$sector_size[!is.finite(nd$sector_size) | nd$sector_size <= 0] <- 1

  ed$from <- as.character(ed$from)
  ed$to <- as.character(ed$to)
  ed$WCD <- suppressWarnings(as.numeric(ed$WCD))
  ed <- ed[is.finite(ed$WCD) & ed$WCD > 0 & ed$from %in% nd$name & ed$to %in% nd$name, , drop = FALSE]

  circlize::circos.clear()
  on.exit(circlize::circos.clear(), add = TRUE)

  nsec <- nrow(nd)
  gap_after <- rep(ifelse(nsec <= 20, 3.5, 2), nsec)
  if (nsec > 1) gap_after[nsec] <- 10

  circlize::circos.par(
    start.degree = 90,
    gap.after = gap_after,
    track.margin = c(0.01, 0.01),
    points.overflow.warning = FALSE
  )

  xlim <- cbind(rep(0, nsec), nd$sector_size)
  rownames(xlim) <- nd$name

  circlize::circos.initialize(factors = nd$name, xlim = xlim)
  grid_col <- chd$group_colors

  short_label <- function(z) {
    z <- as.character(z)
    ifelse(nchar(z) > 28, paste0(substr(z, 1, 26), "…"), z)
  }

  circlize::circos.trackPlotRegion(
    ylim = c(0, 1),
    track.height = 0.24,
    bg.border = NA,
    panel.fun = function(x, y) {
      nm <- circlize::get.cell.meta.data("sector.index")
      xl <- circlize::get.cell.meta.data("xlim")
      circlize::circos.rect(xl[1], 0, xl[2], 1, col = grid_col[nm] %||% "grey80", border = "white")
      circlize::circos.text(
        mean(xl), 1.60, short_label(nm),
        facing = "clockwise",
        niceFacing = TRUE,
        adj = c(0, 0.5),
        cex = ifelse(nsec <= 20, 1.25, 0.95),
        font = 2
      )
    }
  )

  if (nrow(ed) > 0) {
    out_pos <- setNames(rep(0, nrow(nd)), nd$name)
    in_pos <- setNames(rep(0, nrow(nd)), nd$name)

    for (i in seq_len(nrow(ed))) {
      a <- ed$from[i]
      b <- ed$to[i]
      w <- max(0.05, ed$WCD[i])

      a_end <- min(nd$sector_size[match(a, nd$name)], out_pos[a] + w)
      b_end <- min(nd$sector_size[match(b, nd$name)], in_pos[b] + w)

      if (a_end > out_pos[a] && b_end > in_pos[b]) {
        circlize::circos.link(
          sector.index1 = a,
          point1 = c(out_pos[a], a_end),
          sector.index2 = b,
          point2 = c(in_pos[b], b_end),
          col = grDevices::adjustcolor(grid_col[a] %||% "steelblue", alpha.f = 0.45),
          border = NA
        )
      }

      out_pos[a] <- a_end
      in_pos[b] <- b_end
    }
  } else {
    graphics::mtext("No links among selected genes; sectors are still shown.", side = 3, line = -1, cex = 0.9)
  }

  graphics::title("12B Step 6c. Real chord diagram: final Top-20 FLCA genes", cex.main = 1.65, font.main = 2)
  graphics::mtext(chd$note, side = 1, line = 1.2, cex = 1.05, font = 2)
  invisible(NULL)
}


compute_cohen_kappa <- function(true_label, pred_label) {
  keep <- !is.na(true_label) & !is.na(pred_label)
  true_label <- as.character(true_label[keep])
  pred_label <- as.character(pred_label[keep])

  if (length(true_label) == 0) {
    return(list(kappa = NA_real_, observed = NA_real_, expected = NA_real_, table = matrix(0, 0, 0)))
  }

  lev <- sort(unique(c(true_label, pred_label)))
  tab <- table(
    factor(true_label, levels = lev),
    factor(pred_label, levels = lev)
  )

  n <- sum(tab)
  po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / (n^2)
  kappa <- if (abs(1 - pe) < .Machine$double.eps) NA_real_ else (po - pe) / (1 - pe)

  list(kappa = as.numeric(kappa), observed = as.numeric(po), expected = as.numeric(pe), table = tab)
}

make_taaa_tokens_from_largest_values <- function(ex, genes, colData) {
  genes <- intersect(genes, rownames(ex))
  samples <- intersect(colnames(ex), colData$SampleID)

  mat <- ex[genes, samples, drop = FALSE]

  # Row z-score. Values > 0 are larger than the gene-specific mean.
  zmat <- t(scale(t(mat)))
  zmat[!is.finite(zmat)] <- 0

  token_rows <- lapply(samples, function(sid) {
    z <- zmat[, sid]
    active_genes <- names(z)[z > 0]

    # If no gene is above its own mean, assign the single largest gene.
    if (length(active_genes) == 0) {
      active_genes <- names(z)[which.max(z)]
    }

    active_genes <- active_genes[order(z[active_genes], decreasing = TRUE)]

    data.frame(
      SampleID = sid,
      GeneToken = active_genes,
      Zscore = as.numeric(z[active_genes]),
      stringsAsFactors = FALSE
    )
  })

  token_long <- do.call(rbind, token_rows)

  token_wide <- token_long %>%
    dplyr::group_by(SampleID) %>%
    dplyr::arrange(dplyr::desc(Zscore), .by_group = TRUE) %>%
    dplyr::summarise(
      GeneTokens = paste(GeneToken, collapse = "; "),
      TopGene = dplyr::first(GeneToken),
      TopGeneZ = dplyr::first(Zscore),
      .groups = "drop"
    )

  cd <- colData[match(token_wide$SampleID, colData$SampleID), , drop = FALSE]
  token_wide$Predefined_Label <- as.character(cd$Condition)

  list(mat = mat, zmat = zmat, token_long = token_long, token_wide = token_wide)
}

flca_two_leader_from_coword <- function(token_long, genes, stats_df = NULL) {
  genes <- unique(as.character(genes))
  cooc <- matrix(0, nrow = length(genes), ncol = length(genes), dimnames = list(genes, genes))

  by_sample <- split(token_long$GeneToken, token_long$SampleID)

  for (tok in by_sample) {
    tok <- intersect(unique(tok), genes)
    if (length(tok) >= 2) {
      cmb <- utils::combn(tok, 2)
      for (j in seq_len(ncol(cmb))) {
        a <- cmb[1, j]
        b <- cmb[2, j]
        cooc[a, b] <- cooc[a, b] + 1
        cooc[b, a] <- cooc[b, a] + 1
      }
    } else if (length(tok) == 1) {
      cooc[tok, tok] <- cooc[tok, tok] + 1
    }
  }

  strength <- rowSums(cooc)
  if (all(strength == 0)) strength <- rep(1, length(genes))
  names(strength) <- genes

  gene_logfc <- rep(NA_real_, length(genes))
  names(gene_logfc) <- genes
  if (!is.null(stats_df) && all(c("Gene", "logFC") %in% names(stats_df))) {
    gene_logfc <- stats_df$logFC[match(genes, stats_df$Gene)]
    names(gene_logfc) <- genes
  }

  down_genes <- genes[is.finite(gene_logfc) & gene_logfc < 0]
  up_genes <- genes[is.finite(gene_logfc) & gene_logfc > 0]

  # Choose one co-word leader from DOWN and one from UP whenever possible.
  # This prevents all genes from being assigned to a single dominant hub.
  if (length(down_genes) > 0 && length(up_genes) > 0) {
    leader0 <- names(sort(strength[down_genes], decreasing = TRUE))[1]
    leader1 <- names(sort(strength[up_genes], decreasing = TRUE))[1]
  } else {
    leaders_tmp <- names(sort(strength, decreasing = TRUE))[seq_len(min(2, length(genes)))]
    if (length(leaders_tmp) < 2) leaders_tmp <- c(leaders_tmp, setdiff(genes, leaders_tmp)[1])
    leader0 <- leaders_tmp[1]
    leader1 <- leaders_tmp[2]
  }

  leaders <- c(leader0, leader1)

  gene_cluster <- setNames(rep(NA_character_, length(genes)), genes)
  gene_leader <- setNames(rep(NA_character_, length(genes)), genes)

  for (g in genes) {
    if (is.finite(gene_logfc[g]) && gene_logfc[g] < 0) {
      gene_cluster[g] <- "0"
      gene_leader[g] <- leader0
    } else if (is.finite(gene_logfc[g]) && gene_logfc[g] > 0) {
      gene_cluster[g] <- "1"
      gene_leader[g] <- leader1
    } else {
      s0 <- cooc[g, leader0]
      s1 <- cooc[g, leader1]
      if (!is.finite(s0)) s0 <- 0
      if (!is.finite(s1)) s1 <- 0

      if (s1 > s0) {
        gene_cluster[g] <- "1"
        gene_leader[g] <- leader1
      } else {
        gene_cluster[g] <- "0"
        gene_leader[g] <- leader0
      }
    }
  }

  gene_cluster_df <- data.frame(
    Gene = genes,
    TAAA_GeneCluster = gene_cluster[genes],
    FLCA_LeaderTheme = gene_leader[genes],
    CoWordStrength = as.numeric(strength[genes]),
    logFC_for_direction = as.numeric(gene_logfc[genes]),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::arrange(TAAA_GeneCluster, dplyr::desc(CoWordStrength), Gene)

  cooc_long <- as.data.frame(as.table(cooc), stringsAsFactors = FALSE)
  colnames(cooc_long) <- c("from", "to", "weight")
  cooc_long <- cooc_long %>%
    dplyr::filter(from != to, weight > 0) %>%
    dplyr::arrange(dplyr::desc(weight), from, to)

  list(
    gene_cluster = gene_cluster,
    gene_leader = gene_leader,
    leaders = leaders,
    gene_cluster_df = gene_cluster_df,
    cooc_matrix = cooc,
    cooc_edges = cooc_long
  )
}

assign_samples_by_taaa_mode <- function(token_long, token_wide, gene_cluster, gene_leader, colData) {
  token_long$TAAA_GeneCluster <- as.character(gene_cluster[token_long$GeneToken])
  token_long$FLCA_LeaderTheme <- as.character(gene_leader[token_long$GeneToken])

  token_long <- token_long %>%
    dplyr::filter(!is.na(FLCA_LeaderTheme), nzchar(FLCA_LeaderTheme))

  by_sample <- split(token_long, token_long$SampleID)

  assign_rows <- lapply(names(by_sample), function(sid) {
    df <- by_sample[[sid]]

    leader_counts <- table(df$FLCA_LeaderTheme)
    max_count <- max(leader_counts)
    cand <- names(leader_counts)[leader_counts == max_count]

    if (length(cand) > 1) {
      # Tie-breaker: choose the leader theme with the highest total expression z-score.
      zsum <- tapply(df$Zscore, df$FLCA_LeaderTheme, sum, na.rm = TRUE)
      cand <- cand[which.max(zsum[cand])]
    }

    leader_theme <- cand[1]

    # Keep the 0/1 theme connected to the selected leader.
    cls_here <- df$TAAA_GeneCluster[df$FLCA_LeaderTheme == leader_theme]
    binary_theme <- get_taaa_mode(cls_here)

    data.frame(
      SampleID = sid,
      TAAA_BinaryTheme = as.character(binary_theme),
      TAAA_LeaderTheme = as.character(leader_theme),
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, assign_rows)

  # Replace original gene-token display with the leader-theme token display requested by user.
  token_leader_wide <- token_long %>%
    dplyr::group_by(SampleID) %>%
    dplyr::arrange(dplyr::desc(Zscore), .by_group = TRUE) %>%
    dplyr::summarise(
      FLCA_LeaderThemeTokens = paste(FLCA_LeaderTheme, collapse = "; "),
      FLCA_LeaderThemeCounts = paste(names(table(FLCA_LeaderTheme)), as.integer(table(FLCA_LeaderTheme)), sep = "=", collapse = "; "),
      TopGene = dplyr::first(GeneToken),
      TopGene_FLCA_LeaderTheme = dplyr::first(FLCA_LeaderTheme),
      TopGeneZ = dplyr::first(Zscore),
      .groups = "drop"
    )

  out <- merge(out, token_leader_wide, by = "SampleID", all.x = TRUE)
  out$Predefined_Label <- as.character(colData$Condition[match(out$SampleID, colData$SampleID)])

  out
}

orient_taaa_theme_to_case_control <- function(assign_df) {
  true <- as.character(assign_df$Predefined_Label)

  # Use FLCA_LeaderTheme as the post-TAAA theme, not raw gene names.
  theme <- as.character(assign_df$TAAA_LeaderTheme)

  valid <- !is.na(true) & nzchar(true) & !is.na(theme) & nzchar(theme)

  if (sum(valid) == 0) {
    assign_df$PostTAAA_Assignment <- NA_character_
    assign_df$TAAA_Match <- NA
    return(list(
      assignment_df = assign_df,
      confusion_df = data.frame(
        Predefined_Label = character(),
        PostTAAA_Assignment = character(),
        Count = integer()
      ),
      kappa = NA_real_,
      observed = NA_real_,
      expected = NA_real_,
      orientation = "No valid TAAA theme"
    ))
  }

  true_valid <- true[valid]
  theme_valid <- theme[valid]

  label_levels <- unique(true_valid)
  if (all(c("Control", "Case") %in% label_levels)) {
    label_levels <- c("Control", "Case")
  } else {
    label_levels <- sort(label_levels)
  }

  theme_levels <- sort(unique(theme_valid))

  # If there is only one leader theme, still compute the best single-class mapping.
  if (length(theme_levels) == 0 || length(label_levels) == 0) {
    assign_df$PostTAAA_Assignment <- NA_character_
    assign_df$TAAA_Match <- NA
    kap <- compute_cohen_kappa(true, assign_df$PostTAAA_Assignment)
    return(list(
      assignment_df = assign_df,
      confusion_df = data.frame(
        Predefined_Label = character(),
        PostTAAA_Assignment = character(),
        Count = integer()
      ),
      kappa = kap$kappa,
      observed = kap$observed,
      expected = kap$expected,
      orientation = "No valid mapping"
    ))
  }

  make_perms <- function(x) {
    if (length(x) <= 1) return(list(x))
    out <- list()
    for (i in seq_along(x)) {
      rest <- x[-i]
      sub <- make_perms(rest)
      out <- c(out, lapply(sub, function(z) c(x[i], z)))
    }
    out
  }

  # Hungarian-style orientation by exhaustive permutation.
  # For two themes and two classes, this tests 0/1 and 1/0.
  k <- min(length(theme_levels), length(label_levels))
  theme_use <- theme_levels[seq_len(k)]
  label_use <- label_levels[seq_len(k)]

  perms <- make_perms(label_use)

  best <- NULL
  for (perm in perms) {
    map <- setNames(perm, theme_use)
    pred <- as.character(map[theme])

    # If a theme is not mapped because there are more themes than labels,
    # assign the majority true label to avoid NA in comparison.
    if (any(is.na(pred))) {
      majority_label <- names(sort(table(true_valid), decreasing = TRUE))[1]
      if (length(majority_label) == 0 || is.na(majority_label)) {
        majority_label <- label_use[1]
      }
      pred[is.na(pred)] <- majority_label
    }

    kap <- compute_cohen_kappa(true, pred)

    # NA-safe selection:
    # prefer higher kappa; if kappa is NA, use observed agreement;
    # if both are NA, treat as -Inf.
    score <- kap$kappa
    if (!is.finite(score)) score <- kap$observed
    if (!is.finite(score)) score <- -Inf

    best_score <- if (is.null(best)) {
      -Inf
    } else {
      tmp <- best$score
      if (!is.finite(tmp)) -Inf else tmp
    }

    if (score > best_score) {
      best <- list(pred = pred, kap = kap, map = map, score = score)
    }
  }

  if (is.null(best)) {
    assign_df$PostTAAA_Assignment <- NA_character_
    assign_df$TAAA_Match <- NA
    return(list(
      assignment_df = assign_df,
      confusion_df = data.frame(
        Predefined_Label = character(),
        PostTAAA_Assignment = character(),
        Count = integer()
      ),
      kappa = NA_real_,
      observed = NA_real_,
      expected = NA_real_,
      orientation = "No valid orientation"
    ))
  }

  assign_df$PostTAAA_Assignment <- best$pred
  assign_df$TAAA_Match <- assign_df$Predefined_Label == assign_df$PostTAAA_Assignment

  confusion_df <- make_complete_case_control_confusion(
    true_label = assign_df$Predefined_Label,
    pred_label = assign_df$PostTAAA_Assignment
  )

  kap_final <- compute_case_control_kappa_from_confusion(confusion_df)

  orientation <- paste(
    paste0(names(best$map), " = ", unname(best$map)),
    collapse = "; "
  )

  list(
    assignment_df = assign_df,
    confusion_df = confusion_df,
    kappa = kap_final$kappa,
    observed = kap_final$observed,
    expected = kap_final$expected,
    orientation = orientation
  )
}

compute_taaa_kappa_final_top_genes <- function(ex, stats_df, colData, top_gene_n = 20) {
  genes <- select_final_top_genes_for_taaa(stats_df, top_gene_n = top_gene_n)
  genes <- intersect(genes, rownames(ex))

  if (length(genes) < 2) {
    stop("TAAA kappa requires at least two selected genes.")
  }

  token_obj <- make_taaa_tokens_from_largest_values(ex, genes, colData)
  flca_obj <- flca_two_leader_from_coword(token_obj$token_long, genes, stats_df = stats_df)
  assign_df <- assign_samples_by_taaa_mode(
    token_long = token_obj$token_long,
    token_wide = token_obj$token_wide,
    gene_cluster = flca_obj$gene_cluster,
    gene_leader = flca_obj$gene_leader,
    colData = colData
  )

  oriented <- orient_taaa_theme_to_case_control(assign_df)

  # User-facing token table:
  # Replace raw TopGene/GeneToken display with FLCA_LeaderTheme tokens and post-TAAA theme.
  taaa_token_table <- oriented$assignment_df %>%
    dplyr::transmute(
      SampleID = SampleID,
      GeneTokens = FLCA_LeaderThemeTokens,
      postTAAAtheme = TAAA_LeaderTheme
    )

  gene_cluster_df <- flca_obj$gene_cluster_df
  gene_cluster_df$logFC <- stats_df$logFC[match(gene_cluster_df$Gene, stats_df$Gene)]
  gene_cluster_df$pvalue <- stats_df$pvalue[match(gene_cluster_df$Gene, stats_df$Gene)]
  gene_cluster_df$log10P <- stats_df$log10P[match(gene_cluster_df$Gene, stats_df$Gene)]

  # Count=value: number of active gene tokens across all samples.
  token_count <- table(as.character(token_obj$token_long$GeneToken))
  gene_cluster_df$Count <- as.numeric(token_count[as.character(gene_cluster_df$Gene)])
  gene_cluster_df$Count[!is.finite(gene_cluster_df$Count)] <- 0

  # Edge=value2: WCD of the FLCA single follower-to-leader link.
  # Followers receive their follower->leader WCD; leaders receive the total incoming follower WCD.
  tmp_result_for_edges <- list(
    gene_cluster_df = gene_cluster_df,
    leaders = flca_obj$leaders,
    cooc_edges = flca_obj$cooc_edges
  )
  edge_tmp <- make_flca_single_link_edges(tmp_result_for_edges)
  gene_cluster_df$EdgeWCD <- 0
  if (!is.null(edge_tmp) && nrow(edge_tmp) > 0) {
    follower_wcd <- stats::setNames(suppressWarnings(as.numeric(edge_tmp$weight)), as.character(edge_tmp$from))
    leader_wcd <- tapply(suppressWarnings(as.numeric(edge_tmp$weight)), as.character(edge_tmp$to), sum, na.rm = TRUE)
    gene_cluster_df$EdgeWCD <- as.numeric(follower_wcd[as.character(gene_cluster_df$Gene)])
    gene_cluster_df$EdgeWCD[!is.finite(gene_cluster_df$EdgeWCD)] <- 0
    lead_hit <- as.character(gene_cluster_df$Gene) %in% names(leader_wcd)
    gene_cluster_df$EdgeWCD[lead_hit] <- as.numeric(leader_wcd[as.character(gene_cluster_df$Gene[lead_hit])])
    gene_cluster_df$EdgeWCD[!is.finite(gene_cluster_df$EdgeWCD)] <- 0
  }
  gene_cluster_df$EdgeWCD <- round(gene_cluster_df$EdgeWCD, 2)

  list(
    top_gene_n = length(genes),
    selected_genes = genes,
    gene_cluster_df = gene_cluster_df,
    cooc_edges = flca_obj$cooc_edges,
    token_long = token_obj$token_long,
    token_wide = taaa_token_table,
    assignment_df = oriented$assignment_df,
    confusion_df = oriented$confusion_df,
    kappa = oriented$kappa,
    observed = oriented$observed,
    expected = oriented$expected,
    orientation = oriented$orientation,
    leaders = flca_obj$leaders
  )
}


purify_genes_by_auc <- function(ex, stats_df, initial_genes, colData, target_n = 10, tol = 1e-8) {
  current_genes <- unique(intersect(initial_genes, rownames(ex)))

  empty_history <- data.frame(
    step = integer(),
    action = character(),
    gene_deleted = character(),
    n_genes_before = integer(),
    n_genes_after = integer(),
    auc_before = numeric(),
    auc_after_deletion = numeric(),
    delta_auc = numeric(),
    stringsAsFactors = FALSE
  )

  if (length(current_genes) == 0) {
    return(list(final_fit = NULL, final_genes = character(0), history = empty_history))
  }

  target_n <- suppressWarnings(as.integer(target_n))
  if (is.na(target_n) || target_n < 1) target_n <- 10
  target_n <- min(target_n, length(current_genes))

  current_fit <- compute_auc_object(ex, stats_df, current_genes, colData)
  if (is.null(current_fit)) {
    return(list(final_fit = NULL, final_genes = character(0), history = empty_history))
  }

  history <- data.frame(
    step = 0,
    action = paste0("initial candidate set; target final n=", target_n),
    gene_deleted = "",
    n_genes_before = length(current_genes),
    n_genes_after = length(current_genes),
    auc_before = NA_real_,
    auc_after_deletion = current_fit$auc,
    delta_auc = NA_real_,
    stringsAsFactors = FALSE
  )

  step <- 0

  # Backward greedy maximum-AUC selection:
  # At each step, remove ONE gene. The deleted gene is the one whose removal
  # gives the highest AUC among all possible one-gene deletions.
  # This directly creates the final target_n-gene combination.
  while (length(current_genes) > target_n) {
    auc_before <- current_fit$auc
    n_before <- length(current_genes)

    trial_results <- lapply(current_genes, function(g) {
      trial_genes <- setdiff(current_genes, g)
      trial_fit <- compute_auc_object(ex, stats_df, trial_genes, colData)
      if (is.null(trial_fit)) return(NULL)
      list(
        gene_deleted = g,
        trial_genes = trial_genes,
        trial_fit = trial_fit,
        auc_after = trial_fit$auc,
        delta_auc = trial_fit$auc - auc_before
      )
    })

    trial_results <- Filter(Negate(is.null), trial_results)
    if (length(trial_results) == 0) break

    auc_values <- vapply(trial_results, function(z) z$auc_after, numeric(1))
    delta_values <- vapply(trial_results, function(z) z$delta_auc, numeric(1))

    # Prefer highest AUC after deletion; break ties by largest delta.
    best_idx <- order(auc_values, delta_values, decreasing = TRUE)[1]
    best <- trial_results[[best_idx]]

    current_genes <- best$trial_genes
    current_fit <- best$trial_fit
    step <- step + 1

    action <- if (best$delta_auc > tol) {
      "deleted because removal increased AUC"
    } else if (abs(best$delta_auc) <= tol) {
      "deleted because removal kept AUC unchanged"
    } else {
      "deleted to reach target n; least harmful deletion"
    }

    history <- rbind(
      history,
      data.frame(
        step = step,
        action = action,
        gene_deleted = best$gene_deleted,
        n_genes_before = n_before,
        n_genes_after = length(current_genes),
        auc_before = auc_before,
        auc_after_deletion = best$auc_after,
        delta_auc = best$delta_auc,
        stringsAsFactors = FALSE
      )
    )
  }

  list(final_fit = current_fit, final_genes = current_genes, history = history)
}

make_expression_download_df <- function(ex, stats_df = NULL) {
  expr_df <- data.frame(Gene = rownames(ex), ex, check.names = FALSE, row.names = NULL)
  if (!is.null(stats_df)) {
    stats_keep <- stats_df[, c("Gene", "logFC", "log10P"), drop = FALSE]
    expr_df <- merge(stats_keep, expr_df, by = "Gene", all.y = TRUE, sort = FALSE)
  }
  expr_df
}

ui <- fluidPage(
  tags$head(
    tags$style(HTML("
      body { background-color:#fafafa; }
      .title-box { background:#fff; border-radius:12px; padding:16px 20px; margin-bottom:15px;
        box-shadow:0 1px 8px rgba(0,0,0,0.08); }
      .plot-card { background:#fff; border-radius:12px; padding:12px; margin-bottom:18px;
        box-shadow:0 1px 8px rgba(0,0,0,0.08); }
      .wide-plot-card { overflow-x:auto; }
      .wide-plot-inner { min-width:1320px; }
      .heatmap-fit-card { overflow-x:hidden; }
      .heatmap-fit-inner { width:100%; min-width:0; }
      .small-note { color:#555; font-size:13px; }
      textarea { font-family:Consolas, Menlo, monospace; font-size:12px; }
      pre { white-space:pre-wrap; }
    "))
  ),

  div(
    class = "title-box",
    h2("Flexible GEO / CSV Visual Dashboard with Final 10-Gene AUC Panel"),
    p("Heatmap columns are ordered by Condition, and rows are grouped into down-regulated and up-regulated blocks; inside each block, rows are sorted by p-value. AUC purification starts from the top n up-regulated and top n down-regulated rows, then keeps the final user-defined number of genes with the best greedy AUC combination."),
    p(class = "small-note",
      "The app performs backward greedy AUC selection: at each step, it removes the gene whose deletion gives the best AUC, continuing until the target final gene number is reached.")
  ),

  sidebarLayout(
    sidebarPanel(
      width = 3,
      radioButtons(
        "input_mode", "Input mode",
        choices = c("GEO online" = "geo", "Upload expression CSV" = "csv"),
        selected = "geo"
      ),

      conditionalPanel(
        "input.input_mode == 'geo'",
        textInput("gse_id", "GEO Series ID", value = "GSE79973"),
        textInput("platform_pattern", "Platform pattern if multiple platforms exist", value = "GPL570")
      ),

      conditionalPanel(
        "input.input_mode == 'csv'",
        fileInput("expr_csv", "Upload expression CSV", accept = c(".csv")),
        p(class = "small-note",
          "The first column may contain probe IDs or gene symbols. logFC/log10P are optional.")
      ),

      tags$hr(),
      checkboxInput(
        "use_pasted_input_data",
        "Use pasted input data below instead of GEO/upload CSV",
        value = FALSE
      ),
      textAreaInput(
        "pasted_input_data",
        "Optional pasted input data",
        value = default_flexible_input_text,
        rows = 14,
        width = "100%",
        placeholder = "name	A1	A2	profile
Sample1	1	2	case
Sample2	3	4	control"
      ),
      p(class = "small-note",
        "Rules: last column named profile/group/cluster/class = transpose rows to columns and use that column as group labels; last row beginning with profile/group/cluster/class = use that row as groups and ignore the metadata box; text cells or fully numeric cells without profile/group/cluster/class labels = co-word FLCA/TAAA frequency table with Number and Percentage for each leader theme."),

      tags$hr(),
      checkboxInput(
        "map_probes",
        label = tags$span(style = "color:red; font-weight:bold;", "Convert probe IDs to gene symbols before analysis"),
        value = FALSE
      ),
      conditionalPanel(
        "input.map_probes == true",
        textInput("annotation_pkg", "Annotation package", value = "hgu133plus2.db"),
        textInput("annotation_keytype", "Key type", value = "PROBEID"),
        textInput("annotation_column", "Annotation column", value = "SYMBOL"),
        checkboxInput("keep_unmapped", "Keep unmapped probes using original probe IDs", value = FALSE),
        p(class = "small-note",
          "Mapped expression is newly constructed at gene level by taking the mean across probes mapped to the same gene. For GSE8401/GPL96, use hgu133a.db; the GSE8401 example button now selects this automatically so final FLCA and slopegraph labels use gene symbols instead of probe IDs.")
      ),

      tags$hr(),
      numericInput("n_neighbors", "UMAP neighbors", value = 9, min = 2, max = 30, step = 1),
      numericInput("top_n_auc", "Initial top n up and top n down for heatmap / AUC purification", value = 10, min = 2, max = 100, step = 1),
      numericInput("final_gene_n", "Final purified gene number for maximum AUC combination", value = 10, min = 1, max = 100, step = 1),
      numericInput("taaa_top_gene_n", "Final top genes for TAAA kappa / mapping power", value = 20, min = 4, max = 100, step = 1),
      numericInput("top_n_dendro", "Top rows for general dendrogram", value = 3000, min = 100, max = 20000, step = 100),

      tags$hr(),
      fileInput("metadata_csv", "Optional metadata CSV", accept = c(".csv")),
      checkboxInput("auto_if_blank", "If metadata is blank, auto-generate alternating Case/Control labels", value = TRUE),
      textAreaInput(
        "coldata_text",
        "Or paste metadata: SampleID and Condition",
        value = default_coldata_text,
        rows = 12,
        width = "100%",
        placeholder = "SampleID\tCondition\nA2014\tCase\nA2015\tCase\nA2019\tControl"
      ),

      actionButton("run_btn", "Run analysis", class = "btn-primary"),
      br(), br(),
      actionButton(
        "run_gse8401_btn",
        "Run ex. GSE8401",
        class = "btn-success"
      ),
      p(
        class = "small-note",
        "Example preset: GSE8401 / GPL96; Control = primary melanoma (31), Case = melanoma metastasis (52)."
      ),
      br(),
      actionButton(
        "run_spine_btn",
        "Run ex. spine articles",
        class = "btn-warning"
      ),
      p(
        class = "small-note",
        "Example preset: spine articles; Control = post 4 years (A2020-A2023), Case = prior 4 years (A2014-A2017). A2018-A2019 are excluded."
      ),
      br(),
      downloadButton("download_current_expression", "Download expression with computed logFC/log10P"),
      br(), br(),
      downloadButton("download_gene_expression", "Download gene-level expression"),
      br(), br(),
      downloadButton("download_mapping", "Download probe-to-gene mapping"),
      br(), br(),
      downloadButton("download_metadata_template", "Download metadata template"),
      br(), br(),
      downloadButton("download_stats", "Download computed statistics"),
      br(), br(),
      downloadButton("download_purified_genes", "Download purified genes"),
      br(), br(),
      downloadButton("download_umap", "Download UMAP CSV"),
      br(), br(),
      downloadButton("download_taaa_assignment", "Download TAAA assignment CSV")
    ),

    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel(
          "8. Heatmap",
          br(),
          uiOutput("status_box"),
          div(
            class = "plot-card heatmap-fit-card",
            h4("8. Heatmap: top n down block + top n up block"),
            p(class = "small-note", "Rows are not globally re-sorted. The first block is down-regulated genes ordered by p-value; the second block is up-regulated genes ordered by p-value. Top color band = sample group label. Left color band = decline/down versus increase/up. Bottom sample labels no longer repeat Case/Control."),
            downloadButton("download_heatmap_png", "Download heatmap PNG"),
            br(), br(),
            div(class = "heatmap-fit-inner", plotOutput("top_heatmap_tab", height = "720px", width = "100%"))
          ),
          div(
            class = "plot-card",
            h4("Heatmap row order check"),
            DTOutput("heatmap_gene_table")
          )
        ),
        tabPanel(
          "All visuals",
          br(),
          uiOutput("status_box_all"),
          div(class = "plot-card", h4("1. Rule-based group boxplot: Control mean(value > mean) vs Case mean(value < mean)"), plotOutput("boxplot", height = "560px")),
          div(class = "plot-card", h4("2. Expression value distribution"), plotOutput("densityplot", height = "520px")),
          div(
            class = "plot-card wide-plot-card",
            h4("3. Slopegraph for prior 12 columns using final Top-20 FLCA genes/elements"),
            p(class = "small-note", "Uses the final Top-20 genes/elements after the TAAA/FLCA step. Rows are genes/elements; columns are the first up-to-12 numeric/sample columns in the current expression matrix."),
            div(class = "wide-plot-inner", plotOutput("slopegraph_prior12", height = "880px", width = "1320px"))
          ),
          div(class = "plot-card", h4("4. UMAP plot"), plotOutput("umapplot", height = "520px")),
          div(class = "plot-card", h4("5. UMAP plot with labels"), plotOutput("umaplabelplot", height = "620px")),
          div(class = "plot-card", h4("6. General cluster dendrogram"), plotOutput("dendrogram", height = "620px")),
          div(class = "plot-card", h4("7. Volcano plot (top 100 up and top 100 down by log10P)"), plotOutput("volcano_plot", height = "620px")),
          div(class = "plot-card heatmap-fit-card", h4("8. Heatmap: top n down block + top n up block"), p(class = "small-note", "Top band shows group labels; left band shows decline/down and increase/up; bottom labels show SampleID only."), div(class = "heatmap-fit-inner", plotOutput("top_heatmap_all", height = "680px", width = "100%"))),
          div(class = "plot-card", h4("9. Final ROC curve after AUC purification"), plotOutput("final_roc_plot", height = "560px")),
          div(class = "plot-card", h4("10. Final 10-gene AUC summary"), verbatimTextOutput("final10_auc_text")),
          div(class = "plot-card", h4("10A. Sample cluster dendrogram using final 10 genes with maximum greedy AUC"), plotOutput("purified_dendrogram", height = "640px")),
          div(class = "plot-card", h4("10B. Gene cluster dendrogram for final 10 genes"), plotOutput("purified_gene_dendrogram", height = "640px")),
          div(class = "plot-card", h4("11A. Final 10-gene signature score boxplot with ROC threshold line"), plotOutput("signature_boxplot", height = "560px")),
          div(class = "plot-card", h4("11B. Possible sample label mismatch by ROC threshold"), DTOutput("prediction_table")),
          div(class = "plot-card", h4("11C. UMAP using final purified genes only"), plotOutput("final_gene_umap_plot", height = "620px")),
          div(class = "plot-card", h4("11D. UMAP distance outlier table using final purified genes"), DTOutput("final_gene_umap_outlier_table")),
          div(
            class = "plot-card",
            h4("12A. TAAA mapping power: Case/Control vs post-TAAA assignment using final top genes"),
            plotOutput("taaa_kappa_plot", height = "520px"),
            tags$hr(),
            h4("12A summary: Cohen kappa, 0/1 orientation, and confusion table"),
            uiOutput("taaa_kappa_value_box"),
            tableOutput("taaa_kappa_metric_table_plain"),
            verbatimTextOutput("taaa_kappa_text"),
            tags$hr(),
            h4("12A confusion table for predefined Case/Control vs post-TAAA assignment"),
            tableOutput("taaa_confusion_table_plain"),
            tags$hr(),
            h4("12A sample-level TAAA assignment"),
            tableOutput("taaa_assignment_table_plain")
          ),
          div(
            class = "plot-card",
            h4("12B. FLCA Process visuals using final top 20 genes and all samples"),
            tags$p(class = "small-note", "This block follows the FLCA Process idea from app(789).R: Step 1 input nodes/edges, Step 2 full graph, Step 3 single-link reduced graph, Step 4 leader/follower summary, Step 5 Sankey, Step 6 SSplot, Step 6b Kano, and Step 6c chord-like circular graph."),
            h4("Step 1. Final top-gene nodes and co-word edges"),
            fluidRow(
              column(6, DTOutput("taaa_flca_step1_nodes")),
              column(6, DTOutput("taaa_flca_step1_edges"))
            ),
            h4("Step 2. Full weighted co-word graph"),
            plotOutput("taaa_flca_step2_full_graph", height = "620px"),
            h4("Step 3. FLCA reduced one-link follower-to-leader graph"),
            plotOutput("taaa_network_plot", height = "720px"),
            h4("Step 4. Leader/follower cluster summary"),
            DTOutput("taaa_flca_step4_cluster_summary"),
            h4("Step 5. SankeyMATIC-style plot: follower genes to FLCA leader themes"),
            plotOutput("taaa_flca_step5_sankey", height = "1050px", width = "100%"),
            h4("Step 5 SankeyMATIC code"),
            verbatimTextOutput("taaa_sankeymatic_code"),
            downloadButton("download_taaa_sankeymatic_code", "Download SankeyMATIC code TXT"),
            br(), br(),
            h4("Step 6. Real SSplot panel: count=value and edge WCD=value2"),
            plotOutput("taaa_flca_step6_ssplot", height = "820px"),
            h4("Step 6b. Enlarged square real Kano plot with two wings/circles: count=value and edge WCD=value2"),
            plotOutput("taaa_flca_step6b_kano", height = "1100px", width = "100%"),
            h4("Step 6c. Real chord diagram: follower-to-leader graph"),
            plotOutput("taaa_flca_step6c_chord", height = "1100px", width = "100%"),
            h4("Step 6c edge list: follower to leader"),
            DTOutput("taaa_network_edge_table_tab")
          )
        ),
        tabPanel(
          "12A TAAA Results",
          br(),
          div(
            class = "plot-card",
            h4("12A. TAAA mapping power: Case/Control vs post-TAAA assignment using final top genes"),
            plotOutput("taaa_kappa_plot_tab", height = "520px"),
            tags$hr(),
            h4("12A summary: Cohen kappa, 0/1 orientation, and confusion table"),
            uiOutput("taaa_kappa_value_box_tab"),
            tableOutput("taaa_kappa_metric_table_plain_tab"),
            verbatimTextOutput("taaa_kappa_text_tab"),
            tags$hr(),
            h4("12A confusion table for predefined Case/Control vs post-TAAA assignment"),
            tableOutput("taaa_confusion_table_plain_tab"),
            tags$hr(),
            h4("12A sample-level TAAA assignment"),
            tableOutput("taaa_assignment_table_plain_tab")
          ),
          div(class = "plot-card", h4("12A sample tokens: SampleID, GeneTokens, postTAAAtheme"), DTOutput("taaa_token_table_tab")),
          div(class = "plot-card", h4("12A selected gene clusters and FLCA leaders"), DTOutput("taaa_gene_cluster_table_tab")),
          div(
            class = "plot-card",
            h4("12B. FLCA Process visuals using final top 20 genes and all samples"),
            h4("Step 1. Final top-gene nodes and co-word edges"),
            fluidRow(
              column(6, DTOutput("taaa_flca_step1_nodes_tab")),
              column(6, DTOutput("taaa_flca_step1_edges_tab"))
            ),
            h4("Step 2. Full weighted co-word graph"),
            plotOutput("taaa_flca_step2_full_graph_tab", height = "620px"),
            h4("Step 3. FLCA reduced one-link follower-to-leader graph"),
            plotOutput("taaa_network_plot_tab", height = "720px"),
            h4("Step 4. Leader/follower cluster summary"),
            DTOutput("taaa_flca_step4_cluster_summary_tab"),
            h4("Step 5. SankeyMATIC-style plot: follower genes to FLCA leader themes"),
            plotOutput("taaa_flca_step5_sankey_tab", height = "1050px", width = "100%"),
            h4("Step 5 SankeyMATIC code"),
            verbatimTextOutput("taaa_sankeymatic_code_tab"),
            downloadButton("download_taaa_sankeymatic_code_tab", "Download SankeyMATIC code TXT"),
            br(), br(),
            h4("Step 6. Real SSplot panel: count=value and edge WCD=value2"),
            plotOutput("taaa_flca_step6_ssplot_tab", height = "820px"),
            h4("Step 6b. Enlarged square real Kano plot with two wings/circles: count=value and edge WCD=value2"),
            plotOutput("taaa_flca_step6b_kano_tab", height = "1100px", width = "100%"),
            h4("Step 6c. Real chord diagram: follower-to-leader graph"),
            plotOutput("taaa_flca_step6c_chord_tab", height = "1100px", width = "100%"),
            h4("Step 6c edge list: follower to leader"),
            DTOutput("taaa_network_edge_table_tab")
          )
        ),
        tabPanel("TAAA co-word FLCA", br(),
                 div(class = "plot-card", h4("TAAA co-word FLCA network plot after FLCA clusters are known"),
                     p(class = "small-note", "For text/unlabeled numeric input, this shows the co-word FLCA leader-theme network. For grouped numeric input, this reuses the final top genes/elements after FLCA."),
                     plotOutput("coword_network_plot", height = "760px", width = "100%")),
                 div(class = "plot-card", h4("TAAA co-word FLCA theme frequency"),
                     p(class = "small-note", "Shows Number and Percentage for each theme/cluster leader. Sample IDs are kept in the assignment table and Sample IDs tab."),
                     DTOutput("coword_cluster_frequency_table")),
                 div(class = "plot-card", h4("Row/sample TAAA assignment by leader theme"), DTOutput("coword_assignment_table")),
                 div(class = "plot-card", h4("Term/element frequency with cluster leader"), DTOutput("coword_term_frequency_table")),
                 div(class = "plot-card", h4("Co-word edge list"), DTOutput("coword_edge_table")),
                 div(class = "plot-card", h4("Input preview / Sample IDs"), DTOutput("coword_preview_table"))),
        tabPanel("Sample IDs", br(), DTOutput("sample_table")),
        tabPanel("Sample metadata used", br(), DTOutput("coldata_table")),
        tabPanel("Probe-to-gene mapping", br(), DTOutput("mapping_table")),
        tabPanel("Computed logFC/log10P", br(), DTOutput("stats_table")),
        tabPanel("Purified genes / AUC history", br(), DTOutput("purified_table"), br(), DTOutput("auc_history_table")),
        tabPanel("Sample QC prediction", br(), DTOutput("prediction_table_tab")),
        tabPanel("Final-gene UMAP QC", br(), DTOutput("final_gene_umap_outlier_table")),
        tabPanel("TAAA kappa / MP", br(), verbatimTextOutput("taaa_kappa_text"), br(), DTOutput("taaa_assignment_table"), br(), h4("Selected gene clusters and leaders"), DTOutput("taaa_gene_cluster_table"), br(), h4("Sample TAAA tokens: SampleID, GeneTokens, postTAAAtheme"), DTOutput("taaa_token_table"), br(), h4("Confusion matrix"), DTOutput("taaa_confusion_table")),
        tabPanel("GEO pData / CSV preview", br(), DTOutput("pdata_table")),
        tabPanel("UMAP data", br(), DTOutput("umap_table")),
        tabPanel("Debug summary", br(), verbatimTextOutput("debug_text"))
      )
    )
  )
)

server <- function(input, output, session) {
  rv <- reactiveValues(
    loaded = FALSE,
    error = NULL,
    source_label = NULL,
    chosen_platform = NULL,
    annotation = NULL,
    log_transformed = NULL,
    expr = NULL,
    pData = NULL,
    sample_ids = NULL,
    colData = NULL,
    stats_df = NULL,
    mapping_table = NULL,
    mapping_summary = NULL,
    umap_df = NULL,
    n_neighbors_used = NULL,
    heatmap_rows_df = NULL,
    purified_final_fit = NULL,
    purified_genes = NULL,
    auc_history = NULL,
    taaa_result = NULL,
    text_coword_mode = FALSE,
    coword_cluster_frequency = NULL,
    coword_term_frequency = NULL,
    coword_edges = NULL,
    coword_preview = NULL,
    coword_assignment = NULL
  )

  run_dashboard_analysis <- function(example_gse8401 = FALSE, example_spine = FALSE) {
    rv$loaded <- FALSE
    rv$error <- NULL

    tryCatch({
      withProgress(message = "Preparing data and plots...", value = 0, {
        incProgress(0.15, detail = "Loading expression data")

        if (isTRUE(example_gse8401)) {
          data_obj <- load_geo_series("GSE8401", "GPL96")
          source_label <- "GSE8401: Primary melanoma (Control) vs melanoma metastasis (Case)"
        } else if (isTRUE(example_spine)) {
          data_obj <- load_spine_example()
          source_label <- "Spine articles: post 4 years (Control) vs prior 4 years (Case)"
        } else if (isTRUE(input$use_pasted_input_data)) {
          data_obj <- read_expression_text(input$pasted_input_data)
          source_label <- data_obj$source_label %||% "Pasted input data"
        } else if (identical(input$input_mode, "geo")) {
          data_obj <- load_geo_series(input$gse_id, input$platform_pattern)
          source_label <- trim_text(input$gse_id)
        } else {
          if (is.null(input$expr_csv)) stop("Please upload an expression CSV, or check 'Use pasted input data below'.")
          data_obj <- read_expression_csv(input$expr_csv$datapath)
          source_label <- input$expr_csv$name
        }

        if (isTRUE(data_obj$text_coword)) {
          rv$source_label <- source_label
          rv$chosen_platform <- data_obj$coword_mode_label %||% "TAAA co-word FLCA mode"
          rv$annotation <- "No profile/group/cluster/class marker was found; co-word FLCA/TAAA theme-frequency analysis was used."
          rv$log_transformed <- FALSE
          rv$expr <- NULL
          rv$pData <- data_obj$coword_preview
          rv$sample_ids <- data.frame(Message = "TAAA co-word FLCA/TAAA frequency input; sample IDs are shown in the assignment/frequency tables when available.", stringsAsFactors = FALSE)
          rv$colData <- NULL
          rv$stats_df <- NULL
          rv$mapping_table <- NULL
          rv$mapping_summary <- "Co-word FLCA/TAAA frequency mode; probe mapping not applicable."
          rv$umap_df <- NULL
          rv$n_neighbors_used <- NA_integer_
          rv$heatmap_rows_df <- NULL
          rv$purified_final_fit <- NULL
          rv$purified_genes <- character(0)
          rv$auc_history <- NULL
          rv$taaa_result <- NULL
          rv$text_coword_mode <- TRUE
          rv$coword_cluster_frequency <- data_obj$coword_cluster_frequency
          rv$coword_term_frequency <- data_obj$coword_term_frequency
          rv$coword_edges <- data_obj$coword_edges
          rv$coword_preview <- data_obj$coword_preview
          rv$coword_assignment <- data_obj$coword_assignment %||% NULL
          rv$loaded <- TRUE
          return(invisible(TRUE))
        }

        rv$text_coword_mode <- FALSE
        rv$coword_cluster_frequency <- NULL
        rv$coword_term_frequency <- NULL
        rv$coword_edges <- NULL
        rv$coword_preview <- NULL
        rv$coword_assignment <- NULL

        ex_for_analysis <- data_obj$expr
        mapping_table <- NULL
        mapping_summary <- "Probe-to-gene conversion was not selected."

        incProgress(0.10, detail = "Optional probe-to-gene conversion")

        # Probe-to-gene conversion must also work for preset GEO examples.
        # GSE8401 uses GPL96, so hgu133a.db is guessed automatically when needed.
        map_probes_now <- if (isTRUE(example_spine)) FALSE else if (isTRUE(example_gse8401)) TRUE else isTRUE(input$map_probes)
        annotation_pkg_now <- guess_annotation_package(
          chosen_platform = data_obj$chosen_platform,
          annotation = data_obj$annotation,
          user_pkg = input$annotation_pkg
        )

        if (isTRUE(map_probes_now)) {
          mapped <- map_probe_ids_to_gene_symbols(
            ex = ex_for_analysis,
            annotation_pkg = annotation_pkg_now,
            keytype = input$annotation_keytype,
            column = input$annotation_column,
            keep_unmapped = input$keep_unmapped,
            chosen_platform = data_obj$chosen_platform,
            annotation = data_obj$annotation
          )
          ex_for_analysis <- mapped$expr
          mapping_table <- mapped$mapping_table
          mapping_summary <- paste0(
            "Probe-to-gene conversion applied with ", mapped$mapping_source %||% annotation_pkg_now, ": ",
            mapped$n_probe_original, " input IDs/probes; ",
            mapped$n_probe_kept, " IDs kept; ",
            mapped$n_gene_after_mapping, " gene-symbol rows after averaging duplicate probes.",
            if (!is.null(mapped$mapping_warning) && nzchar(mapped$mapping_warning)) paste0(" ", mapped$mapping_warning) else ""
          )
        }

        incProgress(0.15, detail = "Reading metadata")
        metadata_path <- if (isTRUE(example_gse8401) || isTRUE(example_spine)) NULL else if (!is.null(input$metadata_csv)) input$metadata_csv$datapath else NULL
        coldata_text_now <- if (isTRUE(example_gse8401)) gse8401_coldata_text else if (isTRUE(example_spine)) spine_coldata_text else input$coldata_text
        auto_if_blank_now <- if (isTRUE(example_gse8401) || isTRUE(example_spine)) FALSE else input$auto_if_blank

        if (!is.null(data_obj$colData_override)) {
          colData <- data_obj$colData_override
          colData <- colData[colData$SampleID %in% colnames(ex_for_analysis), , drop = FALSE]
          colData <- colData[match(intersect(colnames(ex_for_analysis), colData$SampleID), colData$SampleID), , drop = FALSE]
          if (nrow(colData) == 0) stop("Detected group labels did not match the transposed/numeric sample IDs.")
        } else {
          colData <- parse_coldata(
            txt = coldata_text_now,
            metadata_file = metadata_path,
            expression_sample_ids = colnames(ex_for_analysis),
            use_auto_if_blank = auto_if_blank_now
          )
        }

        incProgress(0.15, detail = "Computing logFC and log10P")
        stats_df <- compute_logfc_log10p(ex_for_analysis, colData)

        incProgress(0.15, detail = "Running UMAP")
        u <- prepare_umap_df(ex_for_analysis, colData, input$n_neighbors)

        # Recompute stats on matched samples only.
        stats_df <- compute_logfc_log10p(u$ex2, u$colData2)

        incProgress(0.15, detail = "Preparing heatmap / AUC purification")
        heatmap_data <- make_heatmap_data(u$ex2, stats_df, u$colData2, top_n = input$top_n_auc)
        if (is.null(heatmap_data)) stop("Not enough rows are available after filtering to make the heatmap / AUC purification input set.")

        initial_genes <- unique(heatmap_data$rows_df$Gene)
        purified <- purify_genes_by_auc(u$ex2, stats_df, initial_genes, u$colData2, target_n = input$final_gene_n)

        incProgress(0.05, detail = "Running TAAA mapping power")
        taaa_result <- compute_taaa_kappa_final_top_genes(
          ex = u$ex2,
          stats_df = stats_df,
          colData = u$colData2,
          top_gene_n = input$taaa_top_gene_n
        )

        incProgress(0.10, detail = "Saving results")
        rv$source_label <- source_label
        rv$chosen_platform <- data_obj$chosen_platform
        rv$annotation <- data_obj$annotation
        rv$log_transformed <- data_obj$log_transformed
        rv$expr <- u$ex2
        rv$pData <- data_obj$pData
        rv$sample_ids <- data.frame(SampleID = colnames(ex_for_analysis), stringsAsFactors = FALSE)
        rv$colData <- u$colData2
        rv$stats_df <- stats_df
        rv$mapping_table <- mapping_table
        rv$mapping_summary <- mapping_summary
        rv$umap_df <- u$umap_df
        rv$n_neighbors_used <- u$n_neighbors
        rv$heatmap_rows_df <- heatmap_data$rows_df
        rv$purified_final_fit <- purified$final_fit
        rv$purified_genes <- purified$final_genes
        rv$auc_history <- purified$history
        rv$taaa_result <- taaa_result
        rv$loaded <- TRUE
      })
    }, error = function(e) {
      rv$error <- conditionMessage(e)
      rv$loaded <- FALSE
    })
  }

  observeEvent(input$run_btn, {
    run_dashboard_analysis(example_gse8401 = FALSE, example_spine = FALSE)
  }, ignoreInit = FALSE)

  observeEvent(input$run_gse8401_btn, {
    updateRadioButtons(session, "input_mode", selected = "geo")
    updateTextInput(session, "gse_id", value = "GSE8401")
    updateTextInput(session, "platform_pattern", value = "GPL96")
    updateCheckboxInput(session, "auto_if_blank", value = FALSE)
    updateCheckboxInput(session, "map_probes", value = TRUE)
    updateTextInput(session, "annotation_pkg", value = "hgu133a.db")
    updateTextInput(session, "annotation_keytype", value = "PROBEID")
    updateTextInput(session, "annotation_column", value = "SYMBOL")
    updateTextAreaInput(session, "coldata_text", value = gse8401_coldata_text)
    run_dashboard_analysis(example_gse8401 = TRUE, example_spine = FALSE)
  }, ignoreInit = TRUE)

  observeEvent(input$run_spine_btn, {
    updateRadioButtons(session, "input_mode", selected = "csv")
    updateCheckboxInput(session, "auto_if_blank", value = FALSE)
    updateCheckboxInput(session, "map_probes", value = FALSE)
    updateTextAreaInput(session, "coldata_text", value = spine_coldata_text)
    run_dashboard_analysis(example_gse8401 = FALSE, example_spine = TRUE)
  }, ignoreInit = TRUE)

  make_status_box_ui <- function() {
    if (!is.null(rv$error)) {
      div(class = "alert alert-danger", strong("Error: "), rv$error)
    } else if (isTRUE(rv$loaded)) {
      if (isTRUE(rv$text_coword_mode)) {
        n_cluster <- if (!is.null(rv$coword_cluster_frequency)) nrow(rv$coword_cluster_frequency) else 0
        n_terms <- if (!is.null(rv$coword_term_frequency)) nrow(rv$coword_term_frequency) else 0
        div(
          class = "alert alert-success",
          strong("Loaded: "), rv$source_label,
          br(), paste0("Mode: TAAA co-word FLCA theme-frequency analysis"),
          br(), paste0("Cluster leaders: ", n_cluster, "; unique terms: ", n_terms),
          br(), "Open the 'TAAA co-word FLCA' tab for Number and Percentage by cluster leader theme."
        )
      } else {
        auc_txt <- if (!is.null(rv$purified_final_fit)) sprintf("%.3f", rv$purified_final_fit$auc) else "NA"
        div(
          class = "alert alert-success",
          strong("Loaded: "), rv$source_label,
          br(), paste0("Annotation/platform: ", rv$annotation, " / ", rv$chosen_platform),
          br(), paste0("Rows used for analysis: ", nrow(rv$expr),
                       "; matched samples: ", ncol(rv$expr),
                       "; log2 transformed: ", rv$log_transformed,
                       "; UMAP neighbors: ", rv$n_neighbors_used),
          br(), rv$mapping_summary,
          br(), paste0("Heatmap / candidate set: top ", input$top_n_auc, " down + top ", input$top_n_auc, " up by p-value/log10P."),
          br(), paste0("Final target gene number: ", input$final_gene_n,
                       "; retained final genes: ", length(rv$purified_genes %||% character(0)),
                       "; maximum greedy-combination AUC: ", auc_txt)
        )
      }
    } else {
      div(class = "alert alert-info", "Click Run analysis to generate the visuals.")
    }
  }

  output$status_box <- renderUI({ make_status_box_ui() })
  output$status_box_all <- renderUI({ make_status_box_ui() })

  output$coword_network_plot <- renderPlot({
    req(rv$loaded)
    if (isTRUE(rv$text_coword_mode)) {
      plot_coword_flca_network(
        edges = rv$coword_edges,
        term_df = rv$coword_term_frequency,
        title = "TAAA co-word FLCA network: nodes colored by cluster leader"
      )
    } else if (!is.null(rv$taaa_result)) {
      plot_flca_static_network(
        rv$taaa_result,
        edge_type = "full",
        title = paste0("TAAA co-word FLCA network after FLCA: final top ", rv$taaa_result$top_gene_n, " genes/elements")
      )
    } else {
      plot.new(); text(0.5, 0.5, "Run analysis to generate the FLCA network plot", cex = 1.3, font = 2)
    }
  })

  output$coword_cluster_frequency_table <- renderDT({
    if (isTRUE(rv$text_coword_mode) && !is.null(rv$coword_cluster_frequency)) {
      DT::datatable(rv$coword_cluster_frequency, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    } else if (!is.null(rv$taaa_result)) {
      DT::datatable(make_taaa_leader_frequency_table(rv$taaa_result), rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    } else {
      DT::datatable(data.frame(Message = "No TAAA co-word FLCA frequency analysis is active."), rownames = FALSE)
    }
  })

  output$coword_assignment_table <- renderDT({
    if (isTRUE(rv$text_coword_mode) && !is.null(rv$coword_assignment)) {
      DT::datatable(rv$coword_assignment, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    } else if (!is.null(rv$taaa_result) && !is.null(rv$taaa_result$assignment_df)) {
      DT::datatable(rv$taaa_result$assignment_df, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    } else {
      DT::datatable(data.frame(Message = "No row/sample TAAA assignment table is available."), rownames = FALSE)
    }
  })

  output$coword_term_frequency_table <- renderDT({
    if (isTRUE(rv$text_coword_mode) && !is.null(rv$coword_term_frequency)) {
      DT::datatable(rv$coword_term_frequency, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    } else if (!is.null(rv$taaa_result)) {
      DT::datatable(make_taaa_term_frequency_table(rv$taaa_result), rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    } else {
      DT::datatable(data.frame(Message = "No term-frequency table is available."), rownames = FALSE)
    }
  })

  output$coword_edge_table <- renderDT({
    if (isTRUE(rv$text_coword_mode) && !is.null(rv$coword_edges)) {
      DT::datatable(rv$coword_edges, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    } else if (!is.null(rv$taaa_result)) {
      DT::datatable(make_flca_process_full_edges(rv$taaa_result), rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    } else {
      DT::datatable(data.frame(Message = "No co-word edge table is available."), rownames = FALSE)
    }
  })

  output$coword_preview_table <- renderDT({
    if (isTRUE(rv$text_coword_mode) && !is.null(rv$coword_preview)) {
      DT::datatable(rv$coword_preview, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    } else if (!is.null(rv$sample_ids)) {
      out <- rv$sample_ids
      if (!is.null(rv$colData) && "SampleID" %in% names(rv$colData)) {
        out <- merge(out, rv$colData, by = "SampleID", all.x = TRUE)
      }
      DT::datatable(out, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    } else {
      DT::datatable(data.frame(Message = "No input preview is available."), rownames = FALSE)
    }
  })

  output$boxplot <- renderPlot({
    req(rv$loaded, rv$expr)

    expr <- as.matrix(rv$expr)
    storage.mode(expr) <- "numeric"

    # Metadata-based two-class rule:
    # first class  = Control when available, otherwise the first observed level
    # second class = Case when available, otherwise the second observed level
    if (!is.null(rv$colData) && all(c("SampleID", "Condition") %in% colnames(rv$colData))) {
      meta <- rv$colData[, c("SampleID", "Condition"), drop = FALSE]
      meta$SampleID <- as.character(meta$SampleID)
      meta$Condition <- as.character(meta$Condition)
      meta <- meta[meta$SampleID %in% colnames(expr), , drop = FALSE]
      meta <- meta[match(colnames(expr), meta$SampleID), , drop = FALSE]
    } else {
      meta <- data.frame(
        SampleID = colnames(expr),
        Condition = "Sample",
        stringsAsFactors = FALSE
      )
    }

    gene_mean <- rowMeans(expr, na.rm = TRUE)

    cond_levels <- unique(meta$Condition[!is.na(meta$Condition) & nzchar(meta$Condition)])
    if (all(c("Control", "Case") %in% cond_levels)) {
      class1 <- "Control"
      class2 <- "Case"
    } else if (length(cond_levels) >= 2) {
      class1 <- cond_levels[1]
      class2 <- cond_levels[2]
    } else {
      class1 <- cond_levels[1] %||% "Class1"
      class2 <- NA_character_
    }

    score_df <- lapply(seq_len(ncol(expr)), function(j) {
      sid <- colnames(expr)[j]
      cls <- as.character(meta$Condition[j])
      x <- expr[, j]

      if (!is.na(cls) && cls == class1) {
        keep <- is.finite(x) & is.finite(gene_mean) & x > gene_mean
        rule_value <- if (any(keep)) mean(x[keep], na.rm = TRUE) else NA_real_
        rule_text <- paste0(class1, ": mean(value > gene mean)")
      } else if (!is.na(cls) && !is.na(class2) && cls == class2) {
        keep <- is.finite(x) & is.finite(gene_mean) & x < gene_mean
        rule_value <- if (any(keep)) mean(x[keep], na.rm = TRUE) else NA_real_
        rule_text <- paste0(class2, ": mean(value < gene mean)")
      } else {
        keep <- is.finite(x)
        rule_value <- if (any(keep)) mean(x[keep], na.rm = TRUE) else NA_real_
        rule_text <- "Other: mean(value)"
      }

      data.frame(
        SampleID = sid,
        Condition = cls,
        RuleValue = rule_value,
        Rule = rule_text,
        stringsAsFactors = FALSE
      )
    })

    score_df <- do.call(rbind, score_df)
    score_df <- score_df[is.finite(score_df$RuleValue), , drop = FALSE]

    validate(need(nrow(score_df) > 0, "No valid values are available for the rule-based boxplot."))

    # Keep Control then Case when present.
    if (all(c("Control", "Case") %in% score_df$Condition)) {
      score_df$Condition <- factor(score_df$Condition, levels = c("Control", "Case"))
    } else {
      score_df$Condition <- factor(score_df$Condition, levels = unique(score_df$Condition))
    }

    ggplot(score_df, aes(x = Condition, y = RuleValue, fill = Condition)) +
      geom_boxplot(width = 0.55, alpha = 0.75, outlier.shape = NA, linewidth = 0.8) +
      geom_jitter(width = 0.08, size = 2.8, alpha = 0.85) +
      stat_summary(fun = mean, geom = "point", shape = 23, size = 4, fill = "yellow", color = "black") +
      theme_minimal(base_size = 15) +
      theme(
        legend.position = "none",
        axis.title = element_text(face = "bold"),
        axis.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5)
      ) +
      labs(
        title = paste(rv$source_label, "rule-based group boxplot"),
        subtitle = paste0(class1, " uses mean(value > gene mean); ", class2, " uses mean(value < gene mean)"),
        x = "Predefined class",
        y = "Rule-based value"
      )
  })

  output$densityplot <- renderPlot({
    req(rv$loaded, rv$expr)
    par(mar = c(4, 4, 3, 1))
    limma::plotDensities(rv$expr, main = paste(rv$source_label, "value distribution"), legend = FALSE)
  })

  output$slopegraph_prior12 <- renderPlot({
    req(rv$loaded, rv$expr, rv$taaa_result)
    slope_obj <- make_final_flca_slopegraph_data(
      ex = rv$expr,
      taaa_result = rv$taaa_result,
      n_cols = 12,
      top_n = min(20, rv$taaa_result$top_gene_n %||% 20)
    )
    validate(need(!is.null(slope_obj), "No valid final Top-20 FLCA genes/elements are available for the slopegraph."))
    p <- plot_final_flca_slopegraph(slope_obj, source_label = rv$source_label)
    validate(need(!is.null(p), "Slopegraph could not be generated from the current expression matrix."))
    print(p)
  })

  output$umapplot <- renderPlot({
    req(rv$loaded, rv$umap_df)
    ggplot(rv$umap_df, aes(x = X1, y = X2, color = Condition)) +
      geom_point(size = 3) +
      labs(title = paste0("UMAP plot, nbrs=", rv$n_neighbors_used), x = "UMAP 1", y = "UMAP 2") +
      theme_minimal(base_size = 14) +
      theme(legend.position = "bottom")
  })

  output$umaplabelplot <- renderPlot({
    req(rv$loaded, rv$umap_df)
    ggplot(rv$umap_df, aes(x = X1, y = X2, color = Condition, label = SampleID)) +
      geom_point(size = 3) +
      ggrepel::geom_text_repel(max.overlaps = Inf) +
      labs(title = paste0("UMAP plot with labels, nbrs=", rv$n_neighbors_used), x = "UMAP 1", y = "UMAP 2") +
      theme_minimal(base_size = 14) +
      theme(legend.position = "bottom")
  })

  output$dendrogram <- renderPlot({
    req(rv$loaded, rv$expr)
    n <- min(input$top_n_dendro, nrow(rv$expr))
    mat <- rv$expr[seq_len(n), , drop = FALSE]
    mat[is.na(mat)] <- 0
    d <- dist(t(mat), method = "euclidean")
    hc <- hclust(d, method = "average")
    plot(as.dendrogram(hc),
         axes = TRUE, frame.plot = FALSE,
         main = "General cluster dendrogram - average linkage (columns)",
         cex = 0.8, horiz = TRUE)
  })

  output$volcano_plot <- renderPlot({
    req(rv$loaded, rv$stats_df)
    vdf <- make_volcano_df(rv$stats_df, top_n = 100)

    ggplot(vdf, aes(x = logFC, y = log10P, color = volcano_group)) +
      geom_point(alpha = 0.65, size = 2) +
      scale_color_manual(
        values = c(
          "Top down-regulated" = "blue",
          "Other" = "grey75",
          "Top up-regulated" = "red"
        )
      ) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
      labs(
        title = "Volcano plot: top 100 up-regulated and top 100 down-regulated by log10P",
        x = "log2 Fold Change",
        y = "-log10 P-value",
        color = "group"
      ) +
      theme_minimal(base_size = 14) +
      theme(legend.position = "bottom")
  })

  get_top_heatmap_data <- function() {
    req(rv$loaded, rv$stats_df, rv$expr, rv$colData)

    heatmap_data <- make_heatmap_data(
      rv$expr,
      rv$stats_df,
      rv$colData,
      top_n = input$top_n_auc
    )

    validate(need(!is.null(heatmap_data), "Not enough rows are available to draw the heatmap."))
    validate(need(nrow(heatmap_data$mat) >= 2, "Heatmap requires at least two genes."))
    validate(need(ncol(heatmap_data$mat) >= 2, "Heatmap requires at least two matched samples."))
    heatmap_data
  }

  make_top_heatmap_ggplot <- function(heatmap_data) {
    mat <- heatmap_data$mat
    validate(need(is.matrix(mat) || is.data.frame(mat), "Heatmap matrix is unavailable."))
    mat <- as.matrix(mat)
    validate(need(nrow(mat) >= 2, "Heatmap requires at least two selected genes."))
    validate(need(ncol(mat) >= 2, "Heatmap requires at least two matched samples."))

    nr <- nrow(mat)
    nc <- ncol(mat)
    sample_ids <- colnames(mat)
    gene_ids <- rownames(mat)

    long_df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
    names(long_df) <- c("Gene", "SampleID", "Z")
    long_df$Gene <- as.character(long_df$Gene)
    long_df$SampleID <- as.character(long_df$SampleID)
    long_df$Z <- suppressWarnings(as.numeric(long_df$Z))
    long_df$row_id <- match(long_df$Gene, gene_ids)
    long_df$col_id <- match(long_df$SampleID, sample_ids)
    long_df$y_id <- nr - long_df$row_id + 1

    ann <- heatmap_data$annotation_col
    ann$SampleID <- rownames(ann)
    ann$Condition <- as.character(ann$Condition)
    ann <- ann[match(sample_ids, ann$SampleID), , drop = FALSE]
    ann$Condition[is.na(ann$Condition) | !nzchar(ann$Condition)] <- "Group"
    ann$col_id <- seq_len(nc)

    row_lookup <- heatmap_data$rows_df
    row_lookup$Gene <- as.character(row_lookup$Gene)
    row_lookup <- row_lookup[match(gene_ids, row_lookup$Gene), , drop = FALSE]
    row_lookup$Regulation <- as.character(row_lookup$Regulation)
    row_lookup$Regulation[is.na(row_lookup$Regulation) | !nzchar(row_lookup$Regulation)] <- "Other"
    row_lookup$row_id <- seq_len(nr)
    row_lookup$y_id <- nr - row_lookup$row_id + 1

    # Dynamic but stable group colors. Case/Control receive fixed colors;
    # any extra uploaded group labels receive deterministic HCL colors.
    group_levels <- unique(ann$Condition)
    group_levels <- group_levels[!is.na(group_levels) & nzchar(group_levels)]
    group_cols <- stats::setNames(grDevices::hcl.colors(max(3, length(group_levels)), "Dark 3")[seq_along(group_levels)], group_levels)
    if ("Control" %in% names(group_cols)) group_cols["Control"] <- "#1B9E77"
    if ("Case" %in% names(group_cols)) group_cols["Case"] <- "#D95F02"
    ann$fill_col <- unname(group_cols[ann$Condition])
    ann$fill_col[is.na(ann$fill_col)] <- "grey70"

    # Condition labels are placed above the top band, so Case/Control no longer
    # needs to be repeated under each sample label.
    rr <- rle(ann$Condition)
    group_label_df <- data.frame(
      Condition = rr$values,
      start = cumsum(c(1, head(rr$lengths, -1))),
      end = cumsum(rr$lengths),
      stringsAsFactors = FALSE
    )
    group_label_df$x <- (group_label_df$start + group_label_df$end) / 2

    reg_cols <- c(
      "Down-regulated" = "#2C7BB6",
      "Up-regulated"   = "#D7191C",
      "Other"          = "grey70"
    )
    row_lookup$fill_col <- unname(reg_cols[row_lookup$Regulation])
    row_lookup$fill_col[is.na(row_lookup$fill_col)] <- "grey70"

    top_band_y <- nr + 0.78
    group_label_y <- nr + 1.23
    left_band_x <- 0.35
    heat_x <- long_df$col_id
    max_x <- nc + 0.55
    min_x <- -0.30

    n_down <- suppressWarnings(as.integer(heatmap_data$n_down_present))
    n_up <- suppressWarnings(as.integer(heatmap_data$n_up_present))
    gap_y <- if (is.finite(n_down) && n_down > 0 && n_down < nr) {
      nr - n_down + 0.5
    } else NA_real_

    ttl <- paste0(
      "8. Heatmap: top ", input$top_n_auc,
      " down-regulated block + top ", input$top_n_auc,
      " up-regulated block"
    )
    subttl <- paste0(
      "Top band = group label; left band = decline/down (blue) and increase/up (red). ",
      "Rows: down first by p-value, then up by p-value. Bottom labels show SampleID only."
    )

    # Compact font sizing to keep the heatmap inside the Shiny pane.
    x_font <- if (nc <= 12) 8 else if (nc <= 30) 6 else 5
    y_font <- if (nr <= 20) 8 else if (nr <= 40) 6 else 5

    p <- ggplot2::ggplot() +
      # first/left color band: decline/down vs increase/up
      ggplot2::geom_tile(
        data = row_lookup,
        ggplot2::aes(x = left_band_x, y = y_id),
        fill = row_lookup$fill_col,
        width = 0.42,
        height = 0.92,
        color = "white",
        linewidth = 0.15
      ) +
      # top color band: group label (Case/Control or other uploaded labels)
      ggplot2::geom_tile(
        data = ann,
        ggplot2::aes(x = col_id, y = top_band_y),
        fill = ann$fill_col,
        width = 0.92,
        height = 0.34,
        color = "white",
        linewidth = 0.15
      ) +
      ggplot2::geom_text(
        data = group_label_df,
        ggplot2::aes(x = x, y = group_label_y, label = Condition),
        inherit.aes = FALSE,
        fontface = "bold",
        size = 2.7
      ) +
      ggplot2::geom_tile(
        data = long_df,
        ggplot2::aes(x = col_id, y = y_id, fill = Z),
        color = "grey88",
        linewidth = 0.12,
        width = 0.92,
        height = 0.92
      ) +
      ggplot2::scale_fill_gradient2(
        low = "#0057FF", mid = "#FFFFFF", high = "#FF0000",
        midpoint = 0, limits = c(-2, 2), breaks = c(-2, -1, 0, 1, 2),
        oob = scales::squish,
        na.value = "grey90", name = "row z-score"
      ) +
      ggplot2::scale_x_continuous(
        breaks = seq_len(nc),
        labels = sample_ids,
        limits = c(min_x, max_x),
        expand = c(0, 0)
      ) +
      ggplot2::scale_y_continuous(
        breaks = seq_len(nr),
        labels = rev(gene_ids),
        limits = c(0.35, nr + 1.52),
        expand = c(0, 0)
      ) +
      ggplot2::coord_cartesian(clip = "off") +
      ggplot2::labs(title = ttl, subtitle = subttl, x = NULL, y = NULL) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(
        text = ggplot2::element_text(face = "bold"),
        plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 14),
        plot.subtitle = ggplot2::element_text(face = "bold", hjust = 0.5, size = 9),
        axis.text.x = ggplot2::element_text(face = "bold", angle = 90, vjust = 0.5, hjust = 1, size = x_font),
        axis.text.y = ggplot2::element_text(face = "bold", size = y_font),
        axis.ticks = ggplot2::element_blank(),
        axis.title = ggplot2::element_text(face = "bold"),
        legend.title = ggplot2::element_text(face = "bold", size = 9),
        legend.text = ggplot2::element_text(face = "bold", size = 8),
        panel.grid = ggplot2::element_blank(),
        legend.position = "right",
        plot.margin = ggplot2::margin(16, 12, 12, 12)
      )

    # block separator between the down and up blocks
    if (is.finite(gap_y)) {
      p <- p + ggplot2::geom_hline(yintercept = gap_y, color = "black", linewidth = 0.9)
    }

    # Small bold labels for the annotation bands, placed at the left edge.
    p <- p +
      ggplot2::annotate("text", x = left_band_x, y = group_label_y, label = "Group",
                        size = 2.7, fontface = "bold", hjust = 0.5) +
      ggplot2::annotate("text", x = left_band_x, y = 0.70, label = "Reg.",
                        size = 2.7, fontface = "bold", hjust = 0.5)

    p
  }

  output$top_heatmap_tab <- renderPlot({
    heatmap_data <- get_top_heatmap_data()
    print(make_top_heatmap_ggplot(heatmap_data))
  }, res = 120)

  output$top_heatmap_all <- renderPlot({
    heatmap_data <- get_top_heatmap_data()
    print(make_top_heatmap_ggplot(heatmap_data))
  }, res = 120)

  save_top_heatmap_png <- function(file, width = 1200, res = 120) {
    heatmap_data <- get_top_heatmap_data()
    height <- max(760, 220 + 24 * nrow(heatmap_data$mat))

    p <- make_top_heatmap_ggplot(heatmap_data)
    if (requireNamespace("ragg", quietly = TRUE)) {
      ragg::agg_png(filename = file, width = width, height = height, units = "px", res = res)
    } else {
      grDevices::png(filename = file, width = width, height = height, res = res)
    }
    on.exit(grDevices::dev.off(), add = TRUE)
    print(p)
    invisible(list(width = width, height = height))
  }

  output$heatmap_gene_table <- renderDT({
    heatmap_data <- get_top_heatmap_data()
    tbl <- heatmap_data$rows_df %>%
      dplyr::select(dplyr::any_of(c("HeatmapBlock", "Regulation", "Gene", "logFC", "pvalue", "log10P", "contrast")))
    DT::datatable(tbl, rownames = FALSE, options = list(pageLength = 2 * input$top_n_auc, scrollX = TRUE))
  })

  output$download_heatmap_png <- downloadHandler(
    filename = function() paste0(rv$source_label %||% "current", "_top_n_down_up_heatmap.png"),
    content = function(file) {
      save_top_heatmap_png(file)
    }
  )

  output$final_roc_plot <- renderPlot({
    req(rv$loaded, rv$purified_final_fit)

    roc_obj <- rv$purified_final_fit$roc
    ci_obj <- rv$purified_final_fit$ci
    auc_val <- rv$purified_final_fit$auc

    plot(
      roc_obj,
      legacy.axes = TRUE,
      col = "red",
      lwd = 3,
      main = paste0("Final ROC curve using purified genes (final n=", length(rv$purified_genes), ")"),
      print.auc = FALSE
    )
    abline(a = 0, b = 1, lty = 2, col = "grey50")
    txt <- paste0(
      "AUC = ", sprintf("%.3f", auc_val),
      "\n95% CI = ", sprintf("%.3f", ci_obj[1]), " to ", sprintf("%.3f", ci_obj[3])
    )
    text(0.65, 0.2, labels = txt, cex = 1.1)
  })

  output$final10_auc_text <- renderPrint({
    req(rv$loaded)

    if (is.null(rv$purified_final_fit) || is.null(rv$purified_genes)) {
      cat("No final AUC result was produced.\n")
      return()
    }

    ci_obj <- rv$purified_final_fit$ci
    auc_val <- rv$purified_final_fit$auc

    cat("Final target gene number:", input$final_gene_n, "\n")
    cat("Final retained gene number:", length(rv$purified_genes), "\n")
    cat("Final AUC:", sprintf("%.4f", auc_val), "\n")
    cat("95% CI:", sprintf("%.4f", ci_obj[1]), "to", sprintf("%.4f", ci_obj[3]), "\n\n")

    cat("Final genes retained in the maximum greedy AUC combination:\n")
    print(rv$purified_genes)

    cat("\nDeletion history:\n")
    print(rv$auc_history)
  })

  output$purified_dendrogram <- renderPlot({
    req(rv$loaded, rv$purified_genes, rv$expr, rv$colData, rv$purified_final_fit)
    genes <- intersect(rv$purified_genes, rownames(rv$expr))
    validate(need(length(genes) >= 1, "No final purified genes available."))

    ordered_samples_df <- rv$colData %>%
      mutate(Condition = factor(Condition, levels = c("Control", "Case"))) %>%
      arrange(Condition, SampleID)
    ordered_samples <- intersect(ordered_samples_df$SampleID, colnames(rv$expr))

    mat <- rv$expr[genes, ordered_samples, drop = FALSE]
    mat <- t(scale(t(mat)))
    mat[!is.finite(mat)] <- 0

    hc <- hclust(dist(t(mat)), method = "average")

    ci_obj <- rv$purified_final_fit$ci
    auc_val <- rv$purified_final_fit$auc
    main_title <- paste0(
      "10A. Sample dendrogram using final ", length(genes),
      " genes | AUC=", sprintf("%.3f", auc_val),
      " (95% CI ", sprintf("%.3f", ci_obj[1]), "-", sprintf("%.3f", ci_obj[3]), ")"
    )

    par(mar = c(6, 4, 5, 2))
    plot(
      as.dendrogram(hc),
      main = main_title,
      ylab = "Height",
      cex = 0.85
    )

    leaf_order <- hc$labels[hc$order]
    cond_order <- ordered_samples_df$Condition[match(leaf_order, ordered_samples_df$SampleID)]
    strip_cols <- ifelse(cond_order == "Case", "salmon", "turquoise")

    usr <- par("usr")
    y0 <- usr[3] - 0.04 * (usr[4] - usr[3])
    y1 <- usr[3] - 0.015 * (usr[4] - usr[3])
    for (i in seq_along(strip_cols)) {
      rect(i - 0.5, y0, i + 0.5, y1, col = strip_cols[i], border = NA, xpd = NA)
    }
    legend("topright", legend = c("Control", "Case"), fill = c("turquoise", "salmon"), bty = "n")
  })

  output$purified_gene_dendrogram <- renderPlot({
    req(rv$loaded, rv$purified_genes, rv$expr, rv$purified_final_fit)
    genes <- intersect(rv$purified_genes, rownames(rv$expr))
    validate(need(length(genes) >= 2, "At least two final genes are needed for a gene dendrogram."))

    mat <- rv$expr[genes, , drop = FALSE]
    mat <- t(scale(t(mat)))
    mat[!is.finite(mat)] <- 0

    hc <- hclust(dist(mat), method = "average")

    ci_obj <- rv$purified_final_fit$ci
    auc_val <- rv$purified_final_fit$auc
    main_title <- paste0(
      "10B. Gene dendrogram for final ", length(genes),
      " genes | AUC=", sprintf("%.3f", auc_val),
      " (95% CI ", sprintf("%.3f", ci_obj[1]), "-", sprintf("%.3f", ci_obj[3]), ")"
    )

    par(mar = c(5, 4, 5, 8))
    plot(
      as.dendrogram(hc),
      main = main_title,
      ylab = "Height",
      cex = 0.85,
      horiz = TRUE
    )
  })

  output$signature_boxplot <- renderPlot({
    req(rv$loaded, rv$purified_final_fit)

    pred_tbl <- make_prediction_table(rv$purified_final_fit, rv$colData)
    validate(need(!is.null(pred_tbl), "No final prediction table is available."))

    pred_tbl$MetadataCondition <- factor(pred_tbl$MetadataCondition, levels = c("Control", "Case"))

    ci_obj <- rv$purified_final_fit$ci
    auc_val <- rv$purified_final_fit$auc

    threshold_value <- unique(pred_tbl$ROC_BestThreshold)
    threshold_value <- threshold_value[is.finite(threshold_value)][1]

    direction <- rv$purified_final_fit$roc$direction

    rule_text <- if (is.finite(threshold_value)) {
      if (identical(direction, "<")) {
        paste0("ROC threshold = ", sprintf("%.3f", threshold_value), "; score >= threshold predicts Case")
      } else {
        paste0("ROC threshold = ", sprintf("%.3f", threshold_value), "; score <= threshold predicts Case")
      }
    } else {
      "ROC threshold unavailable"
    }

    p <- ggplot(pred_tbl, aes(x = MetadataCondition, y = SignatureScore, fill = MetadataCondition)) +
      geom_boxplot(alpha = 0.55, outlier.shape = NA) +
      geom_jitter(aes(color = SuspectMismatch, label = SampleID), width = 0.12, size = 3) +
      ggrepel::geom_text_repel(aes(label = SampleID), size = 3, max.overlaps = Inf) +
      scale_fill_manual(values = c("Control" = "turquoise", "Case" = "salmon")) +
      scale_color_manual(values = c("FALSE" = "black", "TRUE" = "red"), na.value = "grey50") +
      theme_minimal(base_size = 14) +
      labs(
        title = paste0(
          "Final 10-gene signature score by metadata group | AUC=",
          sprintf("%.3f", auc_val),
          " (95% CI ", sprintf("%.3f", ci_obj[1]), "-",
          sprintf("%.3f", ci_obj[3]), ")"
        ),
        subtitle = paste0(
          rule_text,
          ". Red points indicate samples whose ROC-threshold prediction disagrees with metadata."
        ),
        x = "Metadata condition",
        y = "Final purified-gene signature score",
        color = "Possible mismatch",
        fill = "Metadata condition"
      ) +
      theme(legend.position = "bottom")

    if (is.finite(threshold_value)) {
      p <- p +
        geom_hline(
          yintercept = threshold_value,
          linetype = "dashed",
          linewidth = 1,
          color = "red"
        ) +
        annotate(
          "text",
          x = 1.5,
          y = threshold_value,
          label = paste0("ROC threshold = ", sprintf("%.3f", threshold_value)),
          vjust = -0.8,
          color = "red",
          size = 4
        )
    }

    p
  })

  output$prediction_table <- renderDT({
    req(rv$loaded, rv$purified_final_fit)

    pred_tbl <- make_prediction_table(rv$purified_final_fit, rv$colData)
    if (is.null(pred_tbl)) {
      return(datatable(data.frame(Message = "No final prediction table is available."), rownames = FALSE))
    }

    datatable(pred_tbl, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$prediction_table_tab <- renderDT({
    req(rv$loaded, rv$purified_final_fit)

    pred_tbl <- make_prediction_table(rv$purified_final_fit, rv$colData)
    if (is.null(pred_tbl)) {
      return(datatable(data.frame(Message = "No final prediction table is available."), rownames = FALSE))
    }

    datatable(pred_tbl, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$final_gene_umap_plot <- renderPlot({
    req(rv$loaded, rv$purified_genes, rv$expr, rv$colData)

    fg_umap <- prepare_umap_for_final_genes(
      ex = rv$expr,
      genes = rv$purified_genes,
      colData = rv$colData,
      n_neighbors = input$n_neighbors
    )

    validate(need(!is.null(fg_umap), "At least two final purified genes are needed to draw final-gene UMAP."))

    outlier_tbl <- make_umap_outlier_table(fg_umap)
    if (!is.null(outlier_tbl)) {
      fg_umap <- merge(
        fg_umap,
        outlier_tbl[, c("SampleID", "GroupOutlier"), drop = FALSE],
        by = "SampleID",
        all.x = TRUE
      )
    } else {
      fg_umap$GroupOutlier <- FALSE
    }

    ggplot(fg_umap, aes(x = X1, y = X2, color = Condition, label = SampleID)) +
      geom_point(aes(shape = GroupOutlier), size = 3) +
      ggrepel::geom_text_repel(size = 3, max.overlaps = Inf) +
      scale_color_manual(values = c("Control" = "turquoise", "Case" = "salmon")) +
      scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17)) +
      theme_minimal(base_size = 14) +
      labs(
        title = paste0("UMAP using final purified genes only (n=", length(rv$purified_genes), ")"),
        subtitle = "This plot is more comparable with the final ROC/boxplot than the global all-gene UMAP.",
        x = "Final-gene UMAP 1",
        y = "Final-gene UMAP 2",
        shape = "UMAP group outlier"
      ) +
      theme(legend.position = "bottom")
  })

  output$final_gene_umap_outlier_table <- renderDT({
    req(rv$loaded, rv$purified_genes, rv$expr, rv$colData)

    fg_umap <- prepare_umap_for_final_genes(
      ex = rv$expr,
      genes = rv$purified_genes,
      colData = rv$colData,
      n_neighbors = input$n_neighbors
    )

    if (is.null(fg_umap)) {
      return(datatable(data.frame(Message = "At least two final purified genes are needed."), rownames = FALSE))
    }

    outlier_tbl <- make_umap_outlier_table(fg_umap)

    if (is.null(outlier_tbl)) {
      return(datatable(data.frame(Message = "Not enough samples per group to calculate centroid-distance outliers."), rownames = FALSE))
    }

    datatable(outlier_tbl, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_kappa_plot <- renderPlot({
    req(rv$loaded, rv$taaa_result)

    df <- rv$taaa_result$assignment_df
    validate(need(!is.null(df) && nrow(df) > 0, "No TAAA assignment data available."))

    df <- df %>%
      dplyr::mutate(
        SampleID = factor(SampleID, levels = SampleID),
        Predefined_Label = factor(Predefined_Label, levels = c("Control", "Case")),
        PostTAAA_Assignment = factor(PostTAAA_Assignment, levels = c("Control", "Case"))
      )

    plot_df <- rbind(
      data.frame(SampleID = df$SampleID, Layer = "Predefined Case/Control", Label = as.character(df$Predefined_Label)),
      data.frame(SampleID = df$SampleID, Layer = "Post-TAAA assignment", Label = as.character(df$PostTAAA_Assignment))
    )
    plot_df$Layer <- factor(plot_df$Layer, levels = c("Predefined Case/Control", "Post-TAAA assignment"))
    plot_df$Label <- factor(plot_df$Label, levels = c("Control", "Case"))

    ggplot(plot_df, aes(x = SampleID, y = Layer, fill = Label)) +
      geom_tile(color = "white", linewidth = 0.6) +
      scale_fill_manual(values = c("Control" = "turquoise", "Case" = "salmon"), na.value = "grey80") +
      theme_minimal(base_size = 13) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom"
      ) +
      labs(
        title = paste0(
          "12A. TAAA mapping power using final top ", rv$taaa_result$top_gene_n,
          " genes | Cohen kappa = ", ifelse(is.finite(rv$taaa_result$kappa), sprintf("%.3f", rv$taaa_result$kappa), "NA")
        ),
        subtitle = paste0(
          "Leader-theme orientation: ", rv$taaa_result$orientation,
          "; observed agreement = ", ifelse(is.finite(rv$taaa_result$observed), sprintf("%.1f%%", 100 * rv$taaa_result$observed), "NA")
        ),
        x = "Sample",
        y = NULL,
        fill = "Class"
      )
  })

  output$taaa_kappa_value_box <- renderUI({
    req(rv$loaded, rv$taaa_result)

    kappa_txt <- ifelse(
      is.finite(rv$taaa_result$kappa),
      sprintf("%.4f", rv$taaa_result$kappa),
      "NA"
    )
    agree_txt <- ifelse(
      is.finite(rv$taaa_result$observed),
      sprintf("%.2f%%", 100 * rv$taaa_result$observed),
      "NA"
    )

    div(
      style = "background:#fff3cd; border:2px solid #ff9800; border-radius:10px; padding:12px; margin:8px 0 12px 0;",
      tags$div(
        style = "font-size:22px; font-weight:bold; color:#b00020;",
        paste0("Mapping Power (MP), Cohen kappa (κ) = ", kappa_txt)
      ),
      tags$div(
        style = "font-size:15px; color:#333;",
        paste0("Observed agreement = ", agree_txt, "; orientation: ", rv$taaa_result$orientation)
      )
    )
  })

  output$taaa_kappa_value_box_tab <- renderUI({
    req(rv$loaded, rv$taaa_result)

    kappa_txt <- ifelse(
      is.finite(rv$taaa_result$kappa),
      sprintf("%.4f", rv$taaa_result$kappa),
      "NA"
    )
    agree_txt <- ifelse(
      is.finite(rv$taaa_result$observed),
      sprintf("%.2f%%", 100 * rv$taaa_result$observed),
      "NA"
    )

    div(
      style = "background:#fff3cd; border:2px solid #ff9800; border-radius:10px; padding:12px; margin:8px 0 12px 0;",
      tags$div(
        style = "font-size:22px; font-weight:bold; color:#b00020;",
        paste0("Mapping Power (MP), Cohen kappa (κ) = ", kappa_txt)
      ),
      tags$div(
        style = "font-size:15px; color:#333;",
        paste0("Observed agreement = ", agree_txt, "; orientation: ", rv$taaa_result$orientation)
      )
    )
  })

  output$taaa_kappa_text <- renderPrint({
    req(rv$loaded, rv$taaa_result)

    cat("TAAA mapping power against predefined Case/Control\n")
    cat("===============================================\n")
    cat("Selected final top genes:", rv$taaa_result$top_gene_n, "\n")
    cat("FLCA-like leader themes:", paste(rv$taaa_result$leaders, collapse = " vs "), "\n")
    cat("0/1 orientation selected to maximize kappa (Hungarian-style best mapping):\n")
    cat(rv$taaa_result$orientation, "\n\n")
    cat("Mapping Power (MP), Cohen kappa (κ):", ifelse(is.finite(rv$taaa_result$kappa), sprintf("%.4f", rv$taaa_result$kappa), "NA"), "\n")
    cat("Observed agreement:", ifelse(is.finite(rv$taaa_result$observed), sprintf("%.2f%%", 100 * rv$taaa_result$observed), "NA"), "\n")
    cat("Expected agreement:", ifelse(is.finite(rv$taaa_result$expected), sprintf("%.2f%%", 100 * rv$taaa_result$expected), "NA"), "\n\n")

    cat("Confusion table: predefined Case/Control vs post-TAAA assignment\n")
    print(make_complete_case_control_confusion(rv$taaa_result$assignment_df$Predefined_Label, rv$taaa_result$assignment_df$PostTAAA_Assignment))
    cat("\n")

    cat("Rule:\n")
    cat("1. Select final top genes, default n = 20: top 10 down + top 10 up by p-value/log10P.\n")
    cat("2. For each sample, assign gene-name tokens from genes with expression larger than their gene-specific mean.\n")
    cat("3. Construct a gene co-word network from co-occurring gene tokens across samples.\n")
    cat("4. Use a two-leader FLCA-like network assignment to classify genes into binary themes 0/1.\n")
    cat("5. Replace each active gene token with its FLCA_LeaderTheme and assign each sample by the highest-frequency FLCA_LeaderTheme.\n")
    cat("6. Use Hungarian-style orientation testing against Case/Control and keep the mapping with the highest Cohen kappa.\n")
  })

  output$taaa_assignment_table <- renderDT({
    req(rv$loaded, rv$taaa_result)

    df <- rv$taaa_result$assignment_df
    keep_cols <- c(
      "SampleID",
      "FLCA_LeaderThemeTokens",
      "TAAA_LeaderTheme",
      "Predefined_Label",
      "PostTAAA_Assignment",
      "TAAA_Match",
      "FLCA_LeaderThemeCounts",
      "TopGene",
      "TopGene_FLCA_LeaderTheme"
    )
    keep_cols <- intersect(keep_cols, colnames(df))
    df <- df[, keep_cols, drop = FALSE]

    # User-facing names
    names(df) <- gsub("FLCA_LeaderThemeTokens", "GeneTokens", names(df), fixed = TRUE)
    names(df) <- gsub("TAAA_LeaderTheme", "postTAAAtheme", names(df), fixed = TRUE)

    datatable(df, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_gene_cluster_table <- renderDT({
    req(rv$loaded, rv$taaa_result)
    datatable(rv$taaa_result$gene_cluster_df, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_token_table <- renderDT({
    req(rv$loaded, rv$taaa_result)

    df <- rv$taaa_result$token_wide
    # Expected columns: SampleID, GeneTokens, postTAAAtheme
    keep_cols <- intersect(c("SampleID", "GeneTokens", "postTAAAtheme"), colnames(df))
    df <- df[, keep_cols, drop = FALSE]

    datatable(df, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_confusion_table <- renderDT({
    req(rv$loaded, rv$taaa_result)

    df <- make_complete_case_control_confusion(
      true_label = rv$taaa_result$assignment_df$Predefined_Label,
      pred_label = rv$taaa_result$assignment_df$PostTAAA_Assignment
    )

    datatable(df, rownames = FALSE, options = list(pageLength = 25))
  })


  output$taaa_kappa_plot_tab <- renderPlot({
    req(rv$loaded, rv$taaa_result)

    df <- rv$taaa_result$assignment_df
    validate(need(!is.null(df) && nrow(df) > 0, "No TAAA assignment data available."))

    df <- df %>%
      dplyr::mutate(
        SampleID = factor(SampleID, levels = SampleID),
        Predefined_Label = factor(Predefined_Label, levels = c("Control", "Case")),
        PostTAAA_Assignment = factor(PostTAAA_Assignment, levels = c("Control", "Case"))
      )

    plot_df <- rbind(
      data.frame(SampleID = df$SampleID, Layer = "Predefined Case/Control", Label = as.character(df$Predefined_Label)),
      data.frame(SampleID = df$SampleID, Layer = "Post-TAAA assignment", Label = as.character(df$PostTAAA_Assignment))
    )
    plot_df$Layer <- factor(plot_df$Layer, levels = c("Predefined Case/Control", "Post-TAAA assignment"))
    plot_df$Label <- factor(plot_df$Label, levels = c("Control", "Case"))

    ggplot(plot_df, aes(x = SampleID, y = Layer, fill = Label)) +
      geom_tile(color = "white", linewidth = 0.6) +
      scale_fill_manual(values = c("Control" = "turquoise", "Case" = "salmon"), na.value = "grey80") +
      theme_minimal(base_size = 13) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom"
      ) +
      labs(
        title = paste0(
          "12A. TAAA mapping power using final top ", rv$taaa_result$top_gene_n,
          " genes | Cohen kappa = ",
          ifelse(is.finite(rv$taaa_result$kappa), sprintf("%.3f", rv$taaa_result$kappa), "NA")
        ),
        subtitle = paste0(
          "Leader-theme orientation: ", rv$taaa_result$orientation,
          "; observed agreement = ",
          ifelse(is.finite(rv$taaa_result$observed), sprintf("%.1f%%", 100 * rv$taaa_result$observed), "NA")
        ),
        x = "Sample",
        y = NULL,
        fill = "Class"
      )
  })

  output$taaa_kappa_text_tab <- renderPrint({
    req(rv$loaded, rv$taaa_result)

    cat("TAAA mapping power against predefined Case/Control\n")
    cat("===============================================\n")
    cat("Selected final top genes:", rv$taaa_result$top_gene_n, "\n")
    cat("FLCA-like leader themes:", paste(rv$taaa_result$leaders, collapse = " vs "), "\n")
    cat("0/1 orientation selected to maximize kappa (Hungarian-style best mapping):\n")
    cat(rv$taaa_result$orientation, "\n\n")
    cat("Mapping Power (MP), Cohen kappa (κ):", ifelse(is.finite(rv$taaa_result$kappa), sprintf("%.4f", rv$taaa_result$kappa), "NA"), "\n")
    cat("Observed agreement:", ifelse(is.finite(rv$taaa_result$observed), sprintf("%.2f%%", 100 * rv$taaa_result$observed), "NA"), "\n")
    cat("Expected agreement:", ifelse(is.finite(rv$taaa_result$expected), sprintf("%.2f%%", 100 * rv$taaa_result$expected), "NA"), "\n\n")

    cat("Confusion table: predefined Case/Control vs post-TAAA assignment\n")
    print(make_complete_case_control_confusion(rv$taaa_result$assignment_df$Predefined_Label, rv$taaa_result$assignment_df$PostTAAA_Assignment))
    cat("\n")

    cat("Rule:\n")
    cat("1. Select final top genes, default n = 20: top 10 down + top 10 up by p-value/log10P.\n")
    cat("2. For each sample, assign gene-name tokens from genes with expression larger than their gene-specific mean.\n")
    cat("3. Construct a gene co-word network from co-occurring gene tokens across samples.\n")
    cat("4. Use a two-leader FLCA-like network assignment to classify genes into binary themes 0/1.\n")
    cat("5. Replace each active gene token with its FLCA_LeaderTheme and assign each sample by the highest-frequency FLCA_LeaderTheme.\n")
    cat("6. Use Hungarian-style orientation testing against Case/Control and keep the mapping with the highest Cohen kappa.\n")
  })

  output$taaa_confusion_table_tab <- renderDT({
    req(rv$loaded, rv$taaa_result)

    df <- make_complete_case_control_confusion(
      true_label = rv$taaa_result$assignment_df$Predefined_Label,
      pred_label = rv$taaa_result$assignment_df$PostTAAA_Assignment
    )

    datatable(df, rownames = FALSE, options = list(pageLength = 25))
  })

  output$taaa_assignment_table_tab <- renderDT({
    req(rv$loaded, rv$taaa_result)

    df <- rv$taaa_result$assignment_df
    keep_cols <- c(
      "SampleID",
      "FLCA_LeaderThemeTokens",
      "TAAA_LeaderTheme",
      "Predefined_Label",
      "PostTAAA_Assignment",
      "TAAA_Match",
      "FLCA_LeaderThemeCounts",
      "TopGene",
      "TopGene_FLCA_LeaderTheme"
    )
    keep_cols <- intersect(keep_cols, colnames(df))
    df <- df[, keep_cols, drop = FALSE]

    names(df) <- gsub("FLCA_LeaderThemeTokens", "GeneTokens", names(df), fixed = TRUE)
    names(df) <- gsub("TAAA_LeaderTheme", "postTAAAtheme", names(df), fixed = TRUE)

    datatable(df, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_token_table_tab <- renderDT({
    req(rv$loaded, rv$taaa_result)

    df <- rv$taaa_result$token_wide
    keep_cols <- intersect(c("SampleID", "GeneTokens", "postTAAAtheme"), colnames(df))
    df <- df[, keep_cols, drop = FALSE]

    datatable(df, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_gene_cluster_table_tab <- renderDT({
    req(rv$loaded, rv$taaa_result)
    datatable(rv$taaa_result$gene_cluster_df, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })



  output$taaa_kappa_metric_table_plain <- renderTable({
    req(rv$loaded, rv$taaa_result)
    make_taaa_kappa_metric_table(rv$taaa_result)
  }, striped = TRUE, bordered = TRUE, spacing = "s")

  output$taaa_kappa_metric_table_plain_tab <- renderTable({
    req(rv$loaded, rv$taaa_result)
    make_taaa_kappa_metric_table(rv$taaa_result)
  }, striped = TRUE, bordered = TRUE, spacing = "s")

  output$taaa_confusion_table_plain <- renderTable({
    req(rv$loaded, rv$taaa_result)

    df <- make_complete_case_control_confusion(
      true_label = rv$taaa_result$assignment_df$Predefined_Label,
      pred_label = rv$taaa_result$assignment_df$PostTAAA_Assignment
    )

    df
  }, striped = TRUE, bordered = TRUE, spacing = "s")

  output$taaa_assignment_table_plain <- renderTable({
    req(rv$loaded, rv$taaa_result)

    df <- rv$taaa_result$assignment_df
    keep_cols <- c(
      "SampleID",
      "FLCA_LeaderThemeTokens",
      "TAAA_LeaderTheme",
      "Predefined_Label",
      "PostTAAA_Assignment",
      "TAAA_Match"
    )
    keep_cols <- intersect(keep_cols, colnames(df))
    df <- df[, keep_cols, drop = FALSE]

    names(df) <- gsub("FLCA_LeaderThemeTokens", "GeneTokens", names(df), fixed = TRUE)
    names(df) <- gsub("TAAA_LeaderTheme", "postTAAAtheme", names(df), fixed = TRUE)

    df
  }, striped = TRUE, bordered = TRUE, spacing = "s")

  output$taaa_confusion_table_plain_tab <- renderTable({
    req(rv$loaded, rv$taaa_result)

    df <- make_complete_case_control_confusion(
      true_label = rv$taaa_result$assignment_df$Predefined_Label,
      pred_label = rv$taaa_result$assignment_df$PostTAAA_Assignment
    )

    df
  }, striped = TRUE, bordered = TRUE, spacing = "s")

  output$taaa_assignment_table_plain_tab <- renderTable({
    req(rv$loaded, rv$taaa_result)

    df <- rv$taaa_result$assignment_df
    keep_cols <- c(
      "SampleID",
      "FLCA_LeaderThemeTokens",
      "TAAA_LeaderTheme",
      "Predefined_Label",
      "PostTAAA_Assignment",
      "TAAA_Match"
    )
    keep_cols <- intersect(keep_cols, colnames(df))
    df <- df[, keep_cols, drop = FALSE]

    names(df) <- gsub("FLCA_LeaderThemeTokens", "GeneTokens", names(df), fixed = TRUE)
    names(df) <- gsub("TAAA_LeaderTheme", "postTAAAtheme", names(df), fixed = TRUE)

    df
  }, striped = TRUE, bordered = TRUE, spacing = "s")


  output$taaa_network_plot <- renderPlot({
    req(rv$loaded, rv$taaa_result)

    node_df <- make_flca_single_link_nodes(rv$taaa_result)
    edge_df <- make_flca_single_link_edges(rv$taaa_result)

    validate(need(nrow(node_df) > 0, "No top-gene nodes are available for the FLCA network plot."))

    # If no follower->leader edges exist, still show isolated leader nodes.
    if (nrow(edge_df) == 0) {
      g <- igraph::make_empty_graph(n = nrow(node_df), directed = TRUE)
      V(g)$name <- node_df$Gene
    } else {
      g <- igraph::graph_from_data_frame(edge_df[, c("from", "to", "weight")], directed = TRUE, vertices = node_df)
    }

    V(g)$label <- V(g)$name
    vmatch <- match(V(g)$name, node_df$Gene)
    V(g)$color <- node_df$node_color[vmatch]
    V(g)$size <- node_df$node_size[vmatch]
    V(g)$frame.color <- ifelse(node_df$is_leader[vmatch], "black", "grey35")
    V(g)$label.cex <- ifelse(node_df$is_leader[vmatch], 1.0, 0.85)
    V(g)$label.color <- "black"

    if (ecount(g) > 0) {
      ematch_from <- ends(g, E(g))[, 1]
      ematch_to <- ends(g, E(g))[, 2]
      eidx <- match(paste(ematch_from, ematch_to), paste(edge_df$from, edge_df$to))
      edge_weights <- edge_df$weight[eidx]
      edge_weights[!is.finite(edge_weights)] <- 1
      E(g)$width <- 1 + 3 * edge_weights / max(edge_weights, na.rm = TRUE)
      E(g)$color <- "grey55"
      E(g)$arrow.size <- 0.35
      E(g)$curved <- 0.05
    }

    set.seed(123)
    lay <- igraph::layout_with_fr(g)

    plot(
      g,
      layout = lay,
      main = paste0(
        "12B. FLCA single-link network | top ", rv$taaa_result$top_gene_n,
        " genes | all samples"
      ),
      vertex.label.family = "sans",
      margin = 0.15
    )

    legend(
      "topleft",
      legend = c("Cluster 0", "Cluster 1", "Leader gene"),
      col = c("tomato", "steelblue", "black"),
      pch = c(16, 16, 21),
      pt.bg = c("tomato", "steelblue", "white"),
      pt.cex = c(1.5, 1.5, 1.8),
      bty = "n"
    )
  })

  output$taaa_network_plot_tab <- renderPlot({
    req(rv$loaded, rv$taaa_result)

    node_df <- make_flca_single_link_nodes(rv$taaa_result)
    edge_df <- make_flca_single_link_edges(rv$taaa_result)

    validate(need(nrow(node_df) > 0, "No top-gene nodes are available for the FLCA network plot."))

    if (nrow(edge_df) == 0) {
      g <- igraph::make_empty_graph(n = nrow(node_df), directed = TRUE)
      V(g)$name <- node_df$Gene
    } else {
      g <- igraph::graph_from_data_frame(edge_df[, c("from", "to", "weight")], directed = TRUE, vertices = node_df)
    }

    V(g)$label <- V(g)$name
    vmatch <- match(V(g)$name, node_df$Gene)
    V(g)$color <- node_df$node_color[vmatch]
    V(g)$size <- node_df$node_size[vmatch]
    V(g)$frame.color <- ifelse(node_df$is_leader[vmatch], "black", "grey35")
    V(g)$label.cex <- ifelse(node_df$is_leader[vmatch], 1.0, 0.85)
    V(g)$label.color <- "black"

    if (ecount(g) > 0) {
      ematch_from <- ends(g, E(g))[, 1]
      ematch_to <- ends(g, E(g))[, 2]
      eidx <- match(paste(ematch_from, ematch_to), paste(edge_df$from, edge_df$to))
      edge_weights <- edge_df$weight[eidx]
      edge_weights[!is.finite(edge_weights)] <- 1
      E(g)$width <- 1 + 3 * edge_weights / max(edge_weights, na.rm = TRUE)
      E(g)$color <- "grey55"
      E(g)$arrow.size <- 0.35
      E(g)$curved <- 0.05
    }

    set.seed(123)
    lay <- igraph::layout_with_fr(g)

    plot(
      g,
      layout = lay,
      main = paste0(
        "12B. FLCA single-link network | top ", rv$taaa_result$top_gene_n,
        " genes | all samples"
      ),
      vertex.label.family = "sans",
      margin = 0.15
    )

    legend(
      "topleft",
      legend = c("Cluster 0", "Cluster 1", "Leader gene"),
      col = c("tomato", "steelblue", "black"),
      pch = c(16, 16, 21),
      pt.bg = c("tomato", "steelblue", "white"),
      pt.cex = c(1.5, 1.5, 1.8),
      bty = "n"
    )
  })

  output$taaa_network_edge_table_tab <- renderDT({
    req(rv$loaded, rv$taaa_result)

    edge_df <- make_flca_single_link_edges(rv$taaa_result)
    if (nrow(edge_df) == 0) {
      edge_df <- data.frame(
        from = character(),
        to = character(),
        weight = numeric(),
        cluster = character(),
        stringsAsFactors = FALSE
      )
    }
    datatable(edge_df, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })


  # ---- 12B FLCA Process outputs ---------------------------------------------
  output$taaa_flca_step1_nodes <- renderDT({
    req(rv$loaded, rv$taaa_result)
    nd <- make_flca_process_nodes(rv$taaa_result) %>%
      dplyr::select(Gene, TAAA_GeneCluster, FLCA_LeaderTheme, Count, EdgeWCD, CoWordStrength, logFC, pvalue, log10P, value, value2, is_leader)
    datatable(nd, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_flca_step1_nodes_tab <- renderDT({
    req(rv$loaded, rv$taaa_result)
    nd <- make_flca_process_nodes(rv$taaa_result) %>%
      dplyr::select(Gene, TAAA_GeneCluster, FLCA_LeaderTheme, Count, EdgeWCD, CoWordStrength, logFC, pvalue, log10P, value, value2, is_leader)
    datatable(nd, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_flca_step1_edges <- renderDT({
    req(rv$loaded, rv$taaa_result)
    ed <- make_flca_process_full_edges(rv$taaa_result)
    datatable(ed, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_flca_step1_edges_tab <- renderDT({
    req(rv$loaded, rv$taaa_result)
    ed <- make_flca_process_full_edges(rv$taaa_result)
    datatable(ed, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_flca_step2_full_graph <- renderPlot({
    req(rv$loaded, rv$taaa_result)
    plot_flca_static_network(
      rv$taaa_result,
      edge_type = "full",
      title = paste0("12B Step 2. Full weighted co-word graph: final top ", rv$taaa_result$top_gene_n, " genes")
    )
  })

  output$taaa_flca_step2_full_graph_tab <- renderPlot({
    req(rv$loaded, rv$taaa_result)
    plot_flca_static_network(
      rv$taaa_result,
      edge_type = "full",
      title = paste0("12B Step 2. Full weighted co-word graph: final top ", rv$taaa_result$top_gene_n, " genes")
    )
  })

  output$taaa_flca_step4_cluster_summary <- renderDT({
    req(rv$loaded, rv$taaa_result)
    datatable(make_flca_cluster_summary(rv$taaa_result), rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_flca_step4_cluster_summary_tab <- renderDT({
    req(rv$loaded, rv$taaa_result)
    datatable(make_flca_cluster_summary(rv$taaa_result), rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$taaa_flca_step5_sankey <- renderPlot({
    req(rv$loaded, rv$taaa_result)
    plot_flca_sankey_static(rv$taaa_result)
  })

  output$taaa_flca_step5_sankey_tab <- renderPlot({
    req(rv$loaded, rv$taaa_result)
    plot_flca_sankey_static(rv$taaa_result)
  })

  output$taaa_sankeymatic_code <- renderText({
    req(rv$loaded, rv$taaa_result)
    make_taaa_sankeymatic_code(rv$taaa_result)
  })

  output$taaa_sankeymatic_code_tab <- renderText({
    req(rv$loaded, rv$taaa_result)
    make_taaa_sankeymatic_code(rv$taaa_result)
  })

  output$download_taaa_sankeymatic_code <- downloadHandler(
    filename = function() paste0("TAAA_FLCA_SankeyMATIC_code_", Sys.Date(), ".txt"),
    content = function(file) {
      req(rv$loaded, rv$taaa_result)
      writeLines(make_taaa_sankeymatic_code(rv$taaa_result), con = file, useBytes = TRUE)
    }
  )

  output$download_taaa_sankeymatic_code_tab <- downloadHandler(
    filename = function() paste0("TAAA_FLCA_SankeyMATIC_code_", Sys.Date(), ".txt"),
    content = function(file) {
      req(rv$loaded, rv$taaa_result)
      writeLines(make_taaa_sankeymatic_code(rv$taaa_result), con = file, useBytes = TRUE)
    }
  )

  output$taaa_flca_step6_ssplot <- renderPlot({
    req(rv$loaded, rv$taaa_result)
    plot_flca_ssplot_static(rv$taaa_result)
  })

  output$taaa_flca_step6_ssplot_tab <- renderPlot({
    req(rv$loaded, rv$taaa_result)
    plot_flca_ssplot_static(rv$taaa_result)
  })

  output$taaa_flca_step6b_kano <- renderPlot({
    req(rv$loaded, rv$taaa_result)
    plot_flca_kano_static(rv$taaa_result)
  })

  output$taaa_flca_step6b_kano_tab <- renderPlot({
    req(rv$loaded, rv$taaa_result)
    plot_flca_kano_static(rv$taaa_result)
  })

  output$taaa_flca_step6c_chord <- renderPlot({
    req(rv$loaded, rv$taaa_result)
    plot_flca_chord_like_static(rv$taaa_result)
  })

  output$taaa_flca_step6c_chord_tab <- renderPlot({
    req(rv$loaded, rv$taaa_result)
    plot_flca_chord_like_static(rv$taaa_result)
  })

  output$sample_table <- renderDT({
    req(rv$sample_ids)
    datatable(rv$sample_ids, rownames = FALSE, options = list(pageLength = 25))
  })

  output$coldata_table <- renderDT({
    req(rv$loaded, rv$colData)
    datatable(rv$colData, rownames = FALSE, options = list(pageLength = 25))
  })

  output$mapping_table <- renderDT({
    if (is.null(rv$mapping_table)) {
      datatable(data.frame(Message = "Probe-to-gene conversion was not selected."), rownames = FALSE)
    } else {
      datatable(rv$mapping_table, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    }
  })

  output$stats_table <- renderDT({
    req(rv$loaded, rv$stats_df)
    datatable(rv$stats_df %>% arrange(pvalue), rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
  })

  output$purified_table <- renderDT({
    req(rv$loaded)
    if (is.null(rv$purified_genes) || length(rv$purified_genes) == 0) {
      datatable(data.frame(Message = "No purified genes were produced."), rownames = FALSE)
    } else {
      tbl <- rv$stats_df %>%
        filter(Gene %in% rv$purified_genes) %>%
        arrange(pvalue)
      datatable(tbl, rownames = FALSE, options = list(pageLength = 25, scrollX = TRUE))
    }
  })

  output$auc_history_table <- renderDT({
    req(rv$loaded)
    if (is.null(rv$auc_history) || nrow(rv$auc_history) == 0) {
      datatable(data.frame(Message = "No AUC history available."), rownames = FALSE)
    } else {
      datatable(rv$auc_history, rownames = FALSE, options = list(pageLength = 25))
    }
  })

  output$pdata_table <- renderDT({
    req(rv$pData)
    pd <- rv$pData
    keep <- intersect(c("SampleID", "title", "geo_accession", "source_name_ch1", "characteristics_ch1"), colnames(pd))
    if (length(keep) > 0) pd <- pd[, keep, drop = FALSE]
    datatable(pd, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
  })

  output$umap_table <- renderDT({
    req(rv$loaded, rv$umap_df)
    datatable(rv$umap_df, rownames = FALSE, options = list(pageLength = 25))
  })

  output$debug_text <- renderPrint({
    if (!isTRUE(rv$loaded)) {
      cat("No data loaded yet.\n")
    } else if (isTRUE(rv$text_coword_mode)) {
      cat("Source:", rv$source_label, "\n")
      cat("Mode: TAAA co-word FLCA theme-frequency analysis\n")
      cat("Theme frequency table:\n")
      print(rv$coword_cluster_frequency)
      cat("\nTop term-frequency rows:\n")
      print(utils::head(rv$coword_term_frequency, 30))
    } else {
      top_sel <- select_top_by_direction(rv$stats_df, n_up = input$top_n_auc, n_down = input$top_n_auc)

      cat("Source:", rv$source_label, "\n")
      cat("Annotation:", rv$annotation, "\n")
      cat("Chosen platform:", rv$chosen_platform, "\n")
      cat("Log2 transformed:", rv$log_transformed, "\n")
      cat("Probe-to-gene mapping:\n")
      cat(rv$mapping_summary, "\n")
      cat("Expression dimensions used for analysis:\n")
      print(dim(rv$expr))
      cat("\nCondition table:\n")
      print(table(rv$colData$Condition, useNA = "ifany"))
      cat("\nStatistic contrast:\n")
      print(unique(rv$stats_df$contrast))
      cat("\nTop selected up-regulated rows by log10P:\n")
      print(top_sel$up[, c("Gene", "logFC", "pvalue", "log10P"), drop = FALSE])
      cat("\nTop selected down-regulated rows by log10P:\n")
      print(top_sel$down[, c("Gene", "logFC", "pvalue", "log10P"), drop = FALSE])
      cat("\nTarget final purified gene number:\n")
      print(input$final_gene_n)
      cat("\nPurified genes:\n")
      print(rv$purified_genes)
      cat("\nAUC history:\n")
      print(rv$auc_history)
      if (!is.null(rv$purified_final_fit)) {
        cat("\nFinal AUC:", rv$purified_final_fit$auc, "\n")
        cat("Final 95% CI:\n")
        print(rv$purified_final_fit$ci)
      }
    }
  })

  output$download_current_expression <- downloadHandler(
    filename = function() paste0(rv$source_label %||% "current", "_expression_with_computed_stats.csv"),
    content = function(file) {
      req(rv$loaded, rv$expr, rv$stats_df)
      write.csv(make_expression_download_df(rv$expr, rv$stats_df), file, row.names = FALSE)
    }
  )

  output$download_gene_expression <- downloadHandler(
    filename = function() paste0(rv$source_label %||% "current", "_gene_level_expression.csv"),
    content = function(file) {
      req(rv$loaded, rv$expr)
      write.csv(data.frame(Gene = rownames(rv$expr), rv$expr, check.names = FALSE), file, row.names = FALSE)
    }
  )

  output$download_mapping <- downloadHandler(
    filename = function() paste0(rv$source_label %||% "current", "_probe_to_gene_mapping.csv"),
    content = function(file) {
      if (is.null(rv$mapping_table)) {
        write.csv(data.frame(Message = "Probe-to-gene conversion was not selected."), file, row.names = FALSE)
      } else {
        write.csv(rv$mapping_table, file, row.names = FALSE)
      }
    }
  )

  output$download_metadata_template <- downloadHandler(
    filename = function() paste0(rv$source_label %||% "current", "_metadata_template.csv"),
    content = function(file) {
      if (!is.null(rv$sample_ids)) {
        out <- data.frame(SampleID = rv$sample_ids$SampleID, Condition = "", stringsAsFactors = FALSE)
      } else {
        out <- data.frame(SampleID = c("Sample_1", "Sample_2"), Condition = c("Case", "Control"))
      }
      write.csv(out, file, row.names = FALSE)
    }
  )

  output$download_stats <- downloadHandler(
    filename = function() paste0(rv$source_label %||% "current", "_computed_logFC_log10P.csv"),
    content = function(file) {
      req(rv$loaded, rv$stats_df)
      write.csv(rv$stats_df, file, row.names = FALSE)
    }
  )

  output$download_purified_genes <- downloadHandler(
    filename = function() paste0(rv$source_label %||% "current", "_purified_genes.csv"),
    content = function(file) {
      req(rv$loaded)
      if (is.null(rv$purified_genes) || length(rv$purified_genes) == 0) {
        write.csv(data.frame(Message = "No purified genes were produced."), file, row.names = FALSE)
      } else {
        out <- rv$stats_df %>%
          filter(Gene %in% rv$purified_genes) %>%
          arrange(pvalue)
        write.csv(out, file, row.names = FALSE)
      }
    }
  )

  output$download_umap <- downloadHandler(
    filename = function() paste0(rv$source_label %||% "current", "_UMAP_coordinates.csv"),
    content = function(file) {
      req(rv$loaded, rv$umap_df)
      write.csv(rv$umap_df, file, row.names = FALSE)
    }
  )

  output$download_taaa_assignment <- downloadHandler(
    filename = function() paste0(rv$source_label %||% "current", "_TAAA_kappa_assignment.csv"),
    content = function(file) {
      req(rv$loaded, rv$taaa_result)
      write.csv(rv$taaa_result$assignment_df, file, row.names = FALSE)
    }
  )

}

shinyApp(ui, server)
