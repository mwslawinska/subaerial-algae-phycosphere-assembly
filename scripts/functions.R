#####################
# Helper functions
#####################

#####################


# Filter the mirlyn phyloseq object
mps_filter <- function(physeq_mirlyn, col2filter, value2filter) {
  # Iterate over each physeq object in the list
  physeq_mirlyn <- lapply(physeq_mirlyn, function(physeq_object) {
    # Filter the physeq object
    physeq_object <- ps_filter(physeq_object, !!sym(col2filter) != value2filter)
    return(physeq_object)
  })
  
  return(physeq_mirlyn)
}


# function to plot the data for comparing 2 different data processings
comparison_plot <- function(data, x_axis_variable, tax_level, color_variable) {
  
  # Set the levels of the taxonomic factor
  tax_names <- unique(data[[tax_level]])
  tax_names <- tax_names[!is.na(tax_names)] # Remove NA values
  
  # Sort names alphabetically and add "low abundant" and "unknown" at the end
  sorted_tax_names <- sort(tax_names[!(tax_names %in% c("low abundant", "unknown"))])
  sorted_tax_names <- c(sorted_tax_names, "low abundant", "unknown")
  
  data[[tax_level]] <- factor(data[[tax_level]], levels = sorted_tax_names)
  
  plot <- data %>%
    ggplot(aes(x = .data[[x_axis_variable]], y = RA, color = .data[[color_variable]])) +
    geom_point(position = position_dodge(width = 0.25), size = 3, alpha = 0.5) +  # Adjust the width as needed
    labs(x = x_axis_variable,  # Use the variable name directly
         y = "Relative abundance") +
    scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1.0, 0.1), limits = c(0, 1.0)) +
    main_theme +
    theme(axis.text.x = element_text(angle = 90, hjust = 1))
  
  
  return(plot)
}

# Custom sorting function for dorfting samples according to days
custom_sort <- function(sample_id) {
  if (grepl("_d(7|14|21|28|35)$", sample_id)) {
    # Extract the number after 'd' and convert to integer
    return(as.numeric(sub(".*_d(\\d+)$", "\\1", sample_id)))
  } else {
    # Prioritize samples without 'd' by returning -Inf
    return(-Inf)
  }
}

# # aggregate abundances per taxonomic level
# aggregate_counts_per_tax_level <- function(data, tax_level, group_vars1) {
#   # Define the grouping variables
#   group_vars2 <- c(group_vars1, tax_level, "Depth")
#   group_vars3 <- c(group_vars1, "Depth")
  
#   # Perform the aggregation
#   result <- data %>%
#     ungroup() %>%
#     group_by(across(all_of(group_vars2))) %>%
#     dplyr::summarize(Counts = sum(Counts), .groups = 'drop') %>%
#     mutate(RA = Counts / Depth) 
  
#   return(result)
# }

generate_col_fun <- function(lfc_mat,
                             n = 7,
                             palette = "Purple-Green") {
  # 1. Find the true max abs, then round up to nearest 0.5
  max_abs  <- max(abs(lfc_mat), na.rm = TRUE)
  endpoint <- ceiling(max_abs * 2) / 2
  
  # 2. Build symmetric breaks
  brks <- seq(-endpoint, endpoint, length.out = n)
  
  # 3. Round inner breaks to one decimal (leave 0 and endpoints untouched)
  inner_idx <- which(brks != 0 & abs(brks) != endpoint)
  brks[inner_idx] <- round(brks[inner_idx], 1)
  
  # 4. Build your palette and force white in the middle
  cols <- diverging_hcl(n, palette = palette)
  cols[ceiling(n/2)] <- "white"
  
  # 5. Return the color function
  colorRamp2(brks, cols)
}
# generate_col_fun_RA <- function(mat, n = 7, high_col = "darkolivegreen3") {
#   max_val <- max(mat, na.rm = TRUE)
#   colorRamp2(c(0, max_val), c("black", high_col))
# }
generate_heatmap_with_annotations <- function(
    lfc_mat,
    color_type_diverging = TRUE,
    col_groups          = NULL,
    gap_size            = unit(1, "mm"),
    q_mat               = NULL,
    passed_ss_mat       = NULL,
    row_annotations     = list(),
    col_annotations     = list(),
    row_palettes        = list(),
    col_palettes        = list(),
    row_legend_titles   = list(),
    col_legend_titles   = list(),
    heatmap_title       = "Heatmap",
    output_file         = NULL,
    show_row_names      = TRUE,
    show_col_names      = FALSE,
    width               = 8,
    height              = 6,
    fontsize            = 10
) {
  library(circlize)
  library(ComplexHeatmap)
  library(grid)
  library(colorspace)
  
  # your existing annotation setup…
  row_anno <- if (length(row_annotations) > 0) {
    rowAnnotation(df = as.data.frame(row_annotations), col = row_palettes,  
                  show_annotation_name = FALSE, show_legend = FALSE,
                  simple_anno_size = unit(width*(1/ncol(lfc_mat)), "mm"))
  } else NULL
  
  col_anno <- if (length(col_annotations) > 0) {
    HeatmapAnnotation(df = as.data.frame(col_annotations), col = col_palettes,
                      show_annotation_name = FALSE, show_legend = FALSE,
                      simple_anno_size = unit(width*(1/ncol(lfc_mat)), "mm"))
  } else NULL
  
  # your existing cell_fun for stars…
  cell_fun <- NULL
  if (!is.null(q_mat)) {
    star_mat <- apply(q_mat, c(1,2), function(q) {
      if (q < 0.001) "***" else if (q < 0.01) "**" else if (q < 0.05) "*" else ""
    })
    cell_fun <- function(j, i, x, y, w, h, fill) {
      star <- star_mat[i,j]
      if (star != "") grid.text(star, x, y, gp = gpar(fontsize = fontsize))
    }
  }
  if (color_type_diverging == TRUE){
    ht_col_fun <- generate_col_fun(lfc_mat)
  } else {
    ht_col_fun <- generate_col_fun_RA(lfc_mat)
  }
  # Build the heatmap call
  ht <- Heatmap(
    lfc_mat,
    name               = heatmap_title,
    col                = ht_col_fun,
    cluster_rows       = TRUE,
    cluster_columns    = FALSE,
    show_column_names  = FALSE,
    show_row_names     = FALSE,
    show_row_dend      = FALSE,
    top_annotation     = col_anno,
    left_annotation    = row_anno,
    cell_fun           = cell_fun,
    height             = height,
    width              = width,
    show_heatmap_legend= FALSE,
    column_title = NULL,

    show_row_names      = TRUE,
    show_col_names      = FALSE,
    column_split       = col_groups,
    column_gap         = gap_size
  )
  
  return(ht)
}


create_discrete_legends <- function(anno_data, palettes, legend_titles, fontsize = 10, sort_labels = TRUE,
                                    grid_height = 2, grid_width = 2) {
  legends <- list()
  
  for (name in names(anno_data)) {
    labels <- unique(anno_data[[name]])
    
    if (sort_labels) {
      labels <- sort(labels)
    }
    
    # Ensure labels are character for consistent indexing
    labels <- as.character(labels)
    
    # Retrieve corresponding colors from the palette
    fill_colors <- palettes[[name]][labels]
    
    # Create the legend
    legends[[name]] <- Legend(
      labels = labels,
      legend_gp = gpar(fill = fill_colors),
      title = legend_titles[[name]],
      labels_gp = gpar(fontsize = fontsize),
      title_gp = gpar(fontsize = fontsize),
      grid_height = unit(grid_height, "mm"),
      grid_width = unit(grid_width, "mm")
    )
  }
  
  return(legends)
}

assign_new_ids <- function(df, taxonomy_df, prefix = "B_ASV_") {
  # Join existing newIDs
  df_joined <- df %>%
    left_join(taxonomy_df %>% dplyr::select(ID, newID), by = "ID")
  
  # Identify unmatched ASVs
  unmatched <- df_joined %>% filter(is.na(newID)) %>% distinct(ID)
  
  # Get the highest existing numeric suffix
  used_ids <- taxonomy_df$newID
  used_nums <- as.integer(stringr::str_extract(used_ids, "\\d+$"))
  max_used <- max(used_nums, na.rm = TRUE)
  
  # Count unmatched rows
  num_unmatched <- nrow(unmatched)
  
  # Generate new unique IDs for unmatched ASVs
  unmatched <- unmatched %>%
    mutate(newID = paste0(prefix, seq(from = max_used + 1, length.out = num_unmatched)))
  
  # Merge newIDs back into main data frame
  df_with_new_ids <- df_joined %>%
    left_join(unmatched, by = "ID", suffix = c("", ".new")) %>%
    mutate(newID = coalesce(newID, newID.new)) %>%
    dplyr::select(-newID.new)
  
  return(df_with_new_ids)
}

remove_legend <- function(p) {
  p + theme(legend.position = "none")
}

remove_facet_labels <- function(p) {
  p + theme(strip.text = element_blank(),
            strip.background = element_blank())
}


# test differences between matrices within and between groups of samples (on distance matrices)
test_within_between_distances <- function(distance_matrix, sample_metadata, group_col = "General_site") {
  if (inherits(distance_matrix, "dist")) {
    dist_mat <- as.matrix(distance_matrix)
  } else {
    dist_mat <- as.matrix(distance_matrix)
  }
  
  sample_ids <- rownames(dist_mat)
  
  # Create all unique pairs of samples with distances
  dist_df <- expand.grid(Sample1 = sample_ids, Sample2 = sample_ids, stringsAsFactors = FALSE) %>%
    filter(Sample1 < Sample2) %>%
    mutate(Distance = mapply(function(x,y) dist_mat[x,y], Sample1, Sample2))
  
  # Join group info
  dist_df <- dist_df %>%
    left_join(sample_metadata %>% dplyr::select(SampleID, !!sym(group_col)), by = c("Sample1" = "SampleID")) %>%
    dplyr::rename(Group1 = !!sym(group_col)) %>%
    left_join(sample_metadata %>% dplyr::select(SampleID, !!sym(group_col)), by = c("Sample2" = "SampleID")) %>%
    dplyr::rename(Group2 = !!sym(group_col))
  
  # Label pairs as within or between
  dist_df <- dist_df %>%
    mutate(GroupComparison = ifelse(Group1 == Group2, "Within-site", "Between-site"))
  
  # Overall summary (Within vs Between)
  overall_summary <- dist_df %>%
    group_by(GroupComparison) %>%
    dplyr::summarise(
      mean_distance = mean(Distance, na.rm = TRUE),
      median_distance = median(Distance, na.rm = TRUE),
      count = n()
    )
  
  # Detailed summary by group pair:
  # For within-site, Group1 == Group2, so "within SiteA", "within SiteB", etc.
  # For between-site, group pairs like "SiteA-SiteB", "SiteB-SiteC", etc.
  
  dist_df <- dist_df %>%
    mutate(GroupPair = ifelse(
      Group1 == Group2,
      Group1,
      pmap_chr(list(Group1, Group2), ~ paste(sort(c(..1, ..2)), collapse = "-"))
    )) %>%
    ungroup()
  
  detailed_summary <- dist_df %>%
    group_by(GroupComparison, GroupPair) %>%
    dplyr::summarise(
      mean_distance = mean(Distance, na.rm = TRUE),
      median_distance = median(Distance, na.rm = TRUE),
      count = n()
    ) %>%
    arrange(GroupComparison, GroupPair)
  
  # Wilcoxon test on overall within vs between
  wilcox_test <- wilcox.test(Distance ~ GroupComparison, data = dist_df, alternative = "less")
  
  list(
    distance_data = dist_df,
    overall_summary = overall_summary,
    detailed_summary = detailed_summary,
    wilcox_test = wilcox_test
  )
  
}



###########
# server-friendly generate_heatmap_with_annotations
generate_heatmap_with_annotations <- function(
    lfc_mat,
    color_type_diverging = TRUE,
    col_groups          = NULL,
    gap_size            = unit(1, "mm"),
    q_mat               = NULL,
    passed_ss_mat       = NULL,
    row_annotations     = list(),
    col_annotations     = list(),
    row_palettes        = list(),
    col_palettes        = list(),
    row_legend_titles   = list(),
    col_legend_titles   = list(),
    heatmap_title       = "Heatmap",
    output_file         = NULL,
    show_row_names      = TRUE,
    show_col_names      = FALSE,
    width               = 8,
    height              = 6,
    fontsize            = 10,
    cluster_rows        = FALSE,
    cluster_columns     = FALSE
) {
  library(circlize)
  library(ComplexHeatmap)
  library(grid)
  library(colorspace)

  # ensure numeric matrix
  lfc_mat <- as.matrix(lfc_mat)
  storage.mode(lfc_mat) <- "numeric"

  # choose color function
  ht_col_fun <- if (color_type_diverging) {
    generate_col_fun(lfc_mat)
  } else {
    generate_col_fun_RA(lfc_mat)
  }

  # annotations
  row_anno <- if (length(row_annotations) > 0) {
    rowAnnotation(df = as.data.frame(row_annotations),
                  col = row_palettes,
                  show_annotation_name = FALSE,
                  show_legend = FALSE)
  } else NULL

  col_anno <- if (length(col_annotations) > 0) {
    HeatmapAnnotation(df = as.data.frame(col_annotations),
                      col = col_palettes,
                      show_annotation_name = FALSE,
                      show_legend = FALSE)
  } else NULL

  # significance stars
  cell_fun <- NULL
  if (!is.null(q_mat)) {
    star_mat <- apply(q_mat, c(1, 2), function(q) {
      if (q < 0.001) "***"
      else if (q < 0.01) "**"
      else if (q < 0.05) "*"
      else ""
    })
    cell_fun <- function(j, i, x, y, w, h, fill) {
      star <- star_mat[i, j]
      if (star != "") grid.text(star, x, y, gp = gpar(fontsize = fontsize))
    }
  }

  # build heatmap
  ht <- Heatmap(
    lfc_mat,
    name                = heatmap_title,
    col                 = ht_col_fun,
    cluster_rows        = cluster_rows,
    cluster_columns     = cluster_columns,
    show_row_names      = show_row_names,
    show_column_names   = show_col_names,
    top_annotation      = col_anno,
    left_annotation     = row_anno,
    cell_fun            = cell_fun,
    width               = unit(width, "cm"),
    height              = unit(height, "cm"),
    column_split        = col_groups,
    column_gap          = gap_size,
    show_heatmap_legend = FALSE
  )

  return(ht)
}


# new version supporting separate_zero
generate_col_fun_RA <- function(mat, n = 7, high_col = "darkolivegreen3", separate_zero = FALSE) {
  max_val <- max(mat, na.rm = TRUE)
  if (separate_zero) {
    # white for 0, gradient for nonzero
    colorRamp2(
      c(0, 1e-6, max_val),  # add tiny offset so 0 is distinct
      c("white", "black", high_col)
    )
  } else {
    colorRamp2(c(0, max_val), c("black", high_col))
  }
}

generate_heatmap_with_annotations <- function(
    lfc_mat,
    color_type_diverging = TRUE,
    col_groups          = NULL,
    gap_size            = unit(1, "mm"),
    q_mat               = NULL,
    passed_ss_mat       = NULL,
    row_annotations     = list(),
    col_annotations     = list(),
    row_palettes        = list(),
    col_palettes        = list(),
    row_legend_titles   = list(),
    col_legend_titles   = list(),
    heatmap_title       = "Heatmap",
    output_file         = NULL,
    show_row_names      = TRUE,
    show_col_names      = FALSE,
    width               = 8,
    height              = 6,
    fontsize            = 10,
    cluster_rows        = FALSE,
    cluster_columns     = FALSE,
    separate_zero       = FALSE        # 👈 new argument
) {
  library(circlize)
  library(ComplexHeatmap)
  library(grid)
  library(colorspace)

  # ensure numeric matrix
  lfc_mat <- as.matrix(lfc_mat)
  storage.mode(lfc_mat) <- "numeric"

  # choose color function
  ht_col_fun <- if (color_type_diverging) {
    generate_col_fun(lfc_mat)
  } else {
    generate_col_fun_RA(lfc_mat, separate_zero = separate_zero)
  }

  # annotations
  row_anno <- if (length(row_annotations) > 0) {
    rowAnnotation(df = as.data.frame(row_annotations),
                  col = row_palettes,
                  show_annotation_name = FALSE,
                  show_legend = FALSE)
  } else NULL

  col_anno <- if (length(col_annotations) > 0) {
    HeatmapAnnotation(df = as.data.frame(col_annotations),
                      col = col_palettes,
                      show_annotation_name = FALSE,
                      show_legend = FALSE)
  } else NULL

  # significance stars
  cell_fun <- NULL
  if (!is.null(q_mat)) {
    star_mat <- apply(q_mat, c(1, 2), function(q) {
      if (q < 0.001) "***"
      else if (q < 0.01) "**"
      else if (q < 0.05) "*"
      else ""
    })
    cell_fun <- function(j, i, x, y, w, h, fill) {
      star <- star_mat[i, j]
      if (star != "") grid.text(star, x, y, gp = gpar(fontsize = fontsize))
    }
  }

  # build heatmap
  ht <- Heatmap(
    lfc_mat,
    name                = heatmap_title,
    col                 = ht_col_fun,
    cluster_rows        = cluster_rows,
    cluster_columns     = cluster_columns,
    show_row_names      = show_row_names,
    show_column_names   = show_col_names,
    top_annotation      = col_anno,
    left_annotation     = row_anno,
    cell_fun            = cell_fun,
    width               = unit(width, "cm"),
    height              = unit(height, "cm"),
    column_split        = col_groups,
    column_gap          = gap_size,
    show_heatmap_legend = FALSE
  )

  return(ht)
}

# generate_col_fun_RA suppporting power setting to make low RAs better visible if high RAs are present
generate_col_fun_RA_auto<- function(
  mat,
  low_col = "#000000",            # black for low nonzero
  high_col = "darkolivegreen3",   # final high color (kept as user chose)
  zero_col = "white",
  separate_zero = TRUE,
  quantile_probs = c(0.10, 0.25, 0.50, 0.80, 0.95)
) {
  require(circlize)

  # get non-zero values
  nz <- as.numeric(mat[mat > 0])
  if (length(nz) == 0) {
    # no non-zero values -> trivial mapper
    cmap <- colorRamp2(c(0, 1), c(zero_col, high_col))
    attr(cmap, "legend_breaks") <- c(0, 1)
    attr(cmap, "legend_labels") <- c("0", "1")
    return(cmap)
  }

  # compute raw quantile breakpoints
  q_raw <- as.numeric(quantile(nz, probs = quantile_probs, na.rm = TRUE, names = FALSE))

  # compute max and small epsilon > 0
  maxv <- max(nz, na.rm = TRUE)
  min_nz <- min(nz, na.rm = TRUE)
  eps <- min_nz / 1000
  if (eps == 0 || !is.finite(eps)) eps <- maxv * 1e-6
  if (eps == 0) eps <- 1e-9

  # assemble breaks: 0, eps, quantiles..., max
  raw_breaks <- c(0, eps, q_raw, maxv)

  # remove duplicates (very small datasets or repeated quantiles) while keeping order
  # if duplicates appear, slightly jitter them upward (safe small perturbation)
  make_unique <- function(vec) {
    for (k in seq_along(vec)) {
      if (k > 1 && vec[k] <= vec[k-1]) {
        vec[k] <- vec[k-1] + max(1e-12, abs(vec[k-1]) * 1e-9 + 1e-12)
      }
    }
    vec
  }
  raw_breaks <- make_unique(raw_breaks)

  # create darker variants of high_col for intermediate steps
  darken <- function(col, amount = 0.35) {
    rgb_col <- col2rgb(col) / 255
    dark <- rgb_col * (1 - amount)
    grDevices::rgb(dark[1], dark[2], dark[3])
  }

  # build monotone palette: black -> darken(high_col, ...) -> high_col
  # number of color anchors must match number of breaks
  n_breaks <- length(raw_breaks)
  # choose anchor colors: first = low_col, last = high_col, intermediate steps = progressively darker high_col
  # create (n_breaks) colors spaced from deep -> high_col
  if (n_breaks <= 2) {
    cols <- c(low_col, high_col)
  } else {
    # make a sequence of darkening amounts (largest darkening at low end, 0 at high end)
    amounts <- seq(0.9, 0, length.out = n_breaks - 1)
    mid_cols <- vapply(amounts, function(a) darken(high_col, amount = a), FUN.VALUE = character(1))
    # ensure first anchor is low_col
    cols <- c(low_col, mid_cols)
  }

  # build the colorRamp2 on *raw* breaks
  cmap <- colorRamp2(raw_breaks, cols)

  # return a function that maps values to colors; also attach legend info
  col_fun <- function(x) {
    col <- cmap(x)
    if (separate_zero) {
      col[x == 0] <- zero_col
    }
    col
  }

  # prepare legend breaks (raw values) and labels
  # choose a small set to show in legend: 0 + unique quantiles + max
  legend_raw_breaks <- unique(round(c(0, q_raw, maxv), digits = 6))
  legend_raw_breaks <- legend_raw_breaks[order(legend_raw_breaks)]
  legend_labels <- formatC(legend_raw_breaks, digits = 3, format = "g")

  attr(col_fun, "legend_breaks") <- legend_raw_breaks
  attr(col_fun, "legend_labels") <- legend_labels

  col_fun
}



# helper: cbind matrices by rownames (union), fill missing with 0
cbind_fill_rownames <- function(...) {
  mats <- list(...)
  all_rn <- Reduce(union, lapply(mats, rownames))

  mats2 <- lapply(mats, function(m) {
    out <- matrix(0, nrow = length(all_rn), ncol = ncol(m),
                  dimnames = list(all_rn, colnames(m)))
    out[rownames(m), colnames(m)] <- m
    out
  })

  do.call(cbind, mats2)
}
