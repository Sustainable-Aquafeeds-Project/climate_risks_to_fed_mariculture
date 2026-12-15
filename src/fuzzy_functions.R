# Fuzzy logic and membership functions
# 
# Used for the fuzzy-logic risk calculations (hazard x exposure) in documentation-qmds/08_risk_fuzzy_logic.qmd and related documents.

membership_threshold <- 0.20         # Minimum membership required to retain membership in a fuzzy set

# Triangular membership function
triangle_mf <- function(x, left, peak, right) {
  pmax(0,
    pmin(
      (x - left) / (peak - left),
      (right - x) / (right - peak)
    )
  )
}

# Left-shoulder membership function: full membership up to "full_until", then declines to 0
left_shoulder_mf <- function(x, full_until, zero_at) {
  dplyr::case_when(
    is.na(x) ~ NA_real_,
    x <= full_until ~ 1,
    x >= zero_at ~ 0,
    TRUE ~ (zero_at - x) / (zero_at - full_until)
  )
}

# Right-shoulder membership function: begins at 0 at "zero_until", then increases to full membership
right_shoulder_mf <- function(x, zero_until, full_at) {
  dplyr::case_when(
    is.na(x) ~ NA_real_,
    x <= zero_until ~ 0,
    x >= full_at ~ 1,
    TRUE ~ (x - zero_until) / (full_at - zero_until)
  )
}

# Apply the minimum membership threshold (default 0.2)
apply_membership_threshold <- function(x, threshold = 0.2) {
  dplyr::case_when(
    is.na(x) ~ NA_real_,
    x < threshold ~ 0,
    TRUE ~ x
  )
}

# Hazard x exposure rule matrix --------------------------------------------
#
# | Hazard / Exposure | Low    | Medium | High      | Very high |
# | Low               | Low    | Low    | Medium    | High      |
# | Medium            | Low    | Medium | High      | High      |
# | High              | Medium | High   | High      | Very high |
# | Very high         | High   | High   | Very high | Very high |
#
# Rule strength uses the fuzzy AND (min); rules sharing an output category are aggregated with the fuzzy OR (max).
#
# `df` must contain the (thresholded) membership columns hazard_low, hazard_medium, hazard_high, hazard_very_high, exposure_low, exposure_medium, exposure_high, exposure_very_high.
#
# `no_risk_when` is an optional unquoted logical expression evaluated within `df` (e.g. `hazard_value == 0 | biomass_2025 == 0`). Rows where it is TRUE get all risk memberships set to 0 and are flagged in a `no_risk` column. This distinguishes "no modeled risk" from genuine low risk: a hazard of 0 has full membership in low hazard, which would otherwise still yield medium/high risk when exposure is high.
#
# Returns `df` with risk_low, risk_medium, risk_high, risk_very_high and no_risk added. Set `keep_rules = TRUE` to also keep the 16 rule_* columns.
apply_fuzzy_rules <- function(df, no_risk_when = NULL, keep_rules = FALSE) {
  no_risk_when <- rlang::enquo(no_risk_when)

  out <- df %>%
    dplyr::mutate(
      # Hazard LOW
      rule_L_L   = pmin(hazard_low, exposure_low),                 # Low
      rule_L_M   = pmin(hazard_low, exposure_medium),              # Low
      rule_L_H   = pmin(hazard_low, exposure_high),                # Medium
      rule_L_VH  = pmin(hazard_low, exposure_very_high),           # High

      # Hazard MEDIUM
      rule_M_L   = pmin(hazard_medium, exposure_low),              # Low
      rule_M_M   = pmin(hazard_medium, exposure_medium),           # Medium
      rule_M_H   = pmin(hazard_medium, exposure_high),             # High
      rule_M_VH  = pmin(hazard_medium, exposure_very_high),        # High

      # Hazard HIGH
      rule_H_L   = pmin(hazard_high, exposure_low),                # Medium
      rule_H_M   = pmin(hazard_high, exposure_medium),             # High
      rule_H_H   = pmin(hazard_high, exposure_high),               # High
      rule_H_VH  = pmin(hazard_high, exposure_very_high),          # Very high

      # Hazard VERY HIGH
      rule_VH_L  = pmin(hazard_very_high, exposure_low),           # High
      rule_VH_M  = pmin(hazard_very_high, exposure_medium),        # High
      rule_VH_H  = pmin(hazard_very_high, exposure_high),          # Very high
      rule_VH_VH = pmin(hazard_very_high, exposure_very_high),     # Very high

      # Aggregate rules within each output category using MAX
      risk_low       = pmax(rule_L_L, rule_L_M, rule_M_L),
      risk_medium    = pmax(rule_L_H, rule_M_M, rule_H_L),
      risk_high      = pmax(rule_L_VH, rule_M_H, rule_M_VH, rule_H_M, rule_H_H, rule_VH_L, rule_VH_M),
      risk_very_high = pmax(rule_H_VH, rule_VH_H, rule_VH_VH)
    )

  # Override fuzzy memberships for genuine no-risk observations
  if (rlang::quo_is_null(no_risk_when)) {
    out <- out %>% dplyr::mutate(no_risk = FALSE)
  } else {
    out <- out %>%
      dplyr::mutate(
        no_risk        = dplyr::coalesce(!!no_risk_when, FALSE),
        risk_low       = dplyr::if_else(no_risk, 0, risk_low),
        risk_medium    = dplyr::if_else(no_risk, 0, risk_medium),
        risk_high      = dplyr::if_else(no_risk, 0, risk_high),
        risk_very_high = dplyr::if_else(no_risk, 0, risk_very_high)
      )
  }

  if (!keep_rules) {
    out <- out %>% dplyr::select(-dplyr::starts_with("rule_"))
  }

  out
}

# Defuzzification ----------------------------------------------------------
#
# Weighted-average defuzzification of the four risk memberships into a single score, using the representative values of Tigchelaar et al. (2021): low = 0.01, medium = 0.25, high = 0.75, very high = 1.00. Zero is reserved for `no_risk` observations (no modeled risk).
#
# `df` must contain risk_low, risk_medium, risk_high, risk_very_high and (optionally) a logical `no_risk` column, i.e. the output of apply_fuzzy_rules(). Returns `df` with risk_membership_sum, risk_score and risk_class added.
#
# `risk_class` assigns each score to the category whose representative value is nearest (see classify_risk()). `no_risk` observations are labelled with `no_risk_label` (default "no_risk") to preserve the distinction between no modeled risk and genuine low risk; set `no_risk_label = NA` to leave them unclassified, or "low" to fold them into the lowest category.
defuzzify_risk <- function(
  df, 
  values = c(low = 0.01, medium = 0.25, high = 0.75, very_high = 1.00),
  no_risk_label = "no_risk"
) {
  if (!"no_risk" %in% names(df)) df$no_risk <- FALSE

  df %>%
    dplyr::mutate(
      # Sum of fuzzy output memberships
      risk_membership_sum = risk_low + risk_medium + risk_high + risk_very_high,

      # Weighted-average defuzzification
      risk_score = dplyr::case_when(
        no_risk ~ 0,                            # Structural absence of modeled risk
        is.na(risk_membership_sum) ~ NA_real_,  # Missing memberships
        risk_membership_sum == 0 ~ NA_real_,    # Should not occur, but retain as a safeguard
        TRUE ~ (
          risk_low       * values[["low"]] +
          risk_medium    * values[["medium"]] +
          risk_high      * values[["high"]] +
          risk_very_high * values[["very_high"]]
        ) / risk_membership_sum
      ),

      # Nearest-representative-value classification
      risk_class = classify_risk(risk_score, no_risk = no_risk, values = values, no_risk_label = no_risk_label)
    )
}

# Classification -----------------------------------------------------------
#
# Assign each defuzzified score to the risk category whose representative value is nearest. Ties go to the lower category. Returns an ordered factor with levels `no_risk_label` (if not NA) followed by the names of `values`.
#
# `no_risk` is an optional logical vector flagging observations with no modeled risk, which receive `no_risk_label` (or NA if `no_risk_label` is NA). NA scores return NA.
classify_risk <- function(
  score,
  no_risk = NULL,
  values = c(low = 0.01, medium = 0.25, high = 0.75, very_high = 1.00),
  no_risk_label = "no_risk"
) {
  if (is.null(no_risk)) no_risk <- rep(FALSE, length(score))

  # Index of nearest representative value for each score
  nearest <- apply(abs(outer(score, values, `-`)), 1, function(d) {
    if (all(is.na(d))) NA_integer_ else which.min(d)
  })

  out <- names(values)[nearest]
  out[no_risk %in% TRUE] <- no_risk_label

  levels <- c(if (!is.na(no_risk_label)) no_risk_label, names(values))
  factor(out, levels = levels, ordered = TRUE)
}

# Some plotting functions -------------------------------------------------
# Creates a 2D colour palette for showing levels of risk along two different axes
bivariate_palette <- function(
  lv1, lv2,
  col_00 = "#e8e8e8",  # lv1 low,  lv2 low
  col_10 = "#5ac8c8",  # lv1 high, lv2 low
  col_01 = "#be64ac",  # lv1 low,  lv2 high
  col_11 = "#3b4994",  # lv1 high, lv2 high
  sep = "."
) {
  n1 <- length(lv1); n2 <- length(lv2)
  t2 <- seq(0, 1, length.out = n2)

  # Edges running along lv2, at lv1 = low and lv1 = high
  left  <- colorRamp(c(col_00, col_01), space = "Lab")(t2)
  right <- colorRamp(c(col_10, col_11), space = "Lab")(t2)

  # expand.grid varies the first factor fastest, the same order interaction() uses
  g <- expand.grid(i = seq_len(n1), j = seq_len(n2))

  cols <- mapply(function(i, j) {
    ramp <- colorRamp(
      c(rgb(left[j, , drop = FALSE],  maxColorValue = 255),
        rgb(right[j, , drop = FALSE], maxColorValue = 255)),
      space = "Lab"
    )
    rgb(ramp((i - 1) / (n1 - 1)), maxColorValue = 255)
  }, g$i, g$j)

  setNames(cols, paste(lv1[g$i], lv2[g$j], sep = sep))
}

# Some colour sets for use with bivariate_palette()
corner_sets <- list(
  amber_purple = c(col_00 = "#d4e6f1", col_10 = "#f4a300",
                   col_01 = "#7b3fa0", col_11 = "#8b0000"),
  yellow_blue  = c(col_00 = "#cde4f5", col_10 = "#e6c229",
                   col_01 = "#1f78b4", col_11 = "#7f0000"),
  green_pink   = c(col_00 = "#c6dbef", col_10 = "#41ab5d",
                   col_01 = "#e7298a", col_11 = "#800026"),
  orange_teal  = c(col_00 = "#d0e7f7", col_10 = "#f08a4b",
                   col_01 = "#1b9e9e", col_11 = "#67000d")
)

# preview_df <- purrr::imap(corner_sets, \(cs, nm) {
#   pal <- do.call(bivariate_palette, c(list(risk_levels, risk_levels), as.list(cs)))
#   expand.grid(farm = factor(risk_levels, risk_levels),
#               feed = factor(risk_levels, risk_levels)) |>
#     mutate(set  = nm,
#            fill = pal[paste(farm, feed, sep = ".")])
# }) |> purrr::list_rbind()

# ggplot(preview_df, aes(farm, feed, fill = fill)) +
#   geom_tile(colour = "white", linewidth = 0.5) +
#   scale_fill_identity() +
#   coord_fixed() +
#   facet_wrap(~set) +
#   labs(x = "Farm risk \u2192", y = "Feed risk \u2192") +
#   theme_minimal(base_size = 9) +
#   theme(panel.grid = element_blank(),
#         axis.text.x = element_text(angle = 45, hjust = 1))

# Create a legend to show the bivariate palette
bivariate_legend <- function(farm_risk_levels, feed_risk_levels, risk_pal) {
  legend_df <- expand.grid(
    farm = factor(farm_risk_levels, levels = farm_risk_levels),
    feed = factor(feed_risk_levels, levels = feed_risk_levels)
  ) |>
    mutate(fill = risk_pal[paste(farm, feed, sep = ".")])

  ggplot(legend_df, aes(farm, feed, fill = fill)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    scale_fill_identity() +
    coord_fixed() +
    labs(x = "Farm risk \u2192", y = "Feed risk \u2192") +
    theme_minimal(base_size = 9) +
    theme(
      panel.grid  = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

