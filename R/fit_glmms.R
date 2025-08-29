#' Title: Fit multiple GLMMs
#'
#' Function to run multiple GLMMs per viral taxon. Nested models can be run sequentially and tested using a
#' likelihood ratio test -LRT-. Function is adapted to run in parallel for each taxon.
#'
#' This function uses \pkg{furrr} to map over a list of data frames in parallel.
#' Users should call [future::plan()] before using this function to control
#' the parallel backend.
#'
#' @param taxon_list A list with the taxon names used to run the models
#' @param data A data frame in long format containing the taxon names, reads and other relevant model parameters
#' @param formulas List of formulas to be tested
#' @param nested_pairs If testing nested formulas, a list of list containing which formula names to nest
#' @return A list containing two tibbles: one with all the model information per taxon and another with LRT results
#' @importFrom magrittr %>%
#' @importFrom rlang .data
#' @export
fit_glmms <- function(taxon_list, data, formulas, nested_pairs) {
  model_grid <- expand.grid(
    taxon = taxon_list,
    model_name = names(formulas),
    stringsAsFactors = FALSE
  )

  # Step 1: Fit all models and store them
  all_models <- furrr::future_pmap_dfr(model_grid, function(taxon, model_name) {
    data_taxon <- data %>% dplyr::filter(.data$name == taxon)
    model_formula <- stats::as.formula(formulas[[model_name]])

    message(glue::glue("Fitting model {model_name} for {taxon}"))

    model <- glmmTMB::glmmTMB(
      formula = model_formula,
      weights = .data$weightTEDDY,
      data = data_taxon,
      family = glmmTMB::nbinom2,
      control = glmmTMB::glmmTMBControl(optimizer = stats::nlminb)
    )

    model_summary <- broom.mixed::tidy(model, conf.int = TRUE) %>%
      dplyr::mutate(
        risk_ratio = exp(.data$estimate),
        CI_lower = exp(.data$conf.low),
        CI_upper = exp(.data$conf.high)
      )

    wald_test <- car::Anova(model, type = 2) %>%
      as.data.frame() %>%
      tibble::rownames_to_column("term")

    term_labels <- attr(stats::terms(model_formula), "term.labels")
    has_interaction <- any(grepl(":", term_labels))
    interaction_pred <- NA

    if (has_interaction) {
      spline_var <- dplyr::case_when(
        stringr::str_detect(model_name, "time") ~ "timefromonsetmonths_midpoint",
        stringr::str_detect(model_name, "age") ~ "age_sample_collection_month",
        TRUE ~ NA_character_
      )
      model_vars <- names(stats::model.frame(model))

      if (!is.na(spline_var) && spline_var %in% model_vars) {
        interaction_pred <- ggeffects::ggpredict(
          model,
          terms = c(paste0(spline_var, " [all]"), "Condition"),
          type = "fixed",
          bias_correction = TRUE
        ) %>%
          tibble::as_tibble() %>%
          dplyr::mutate(taxon = taxon, model_name = model_name)
      }
    }

    tibble::tibble(
      taxon = taxon,
      model_name = model_name,
      model = list(model),
      summary = list(model_summary),
      wald_test = list(wald_test),
      predictions = list(interaction_pred)
    )
  }, .options = furrr::furrr_options(packages = c("splines", "glmmTMB", "glue", "ggeffects", "car", "broom.mixed", "dplyr")))

  # Step 2: Run LRTs using stored models
  lrt_results <- purrr::map_dfr(taxon_list, function(taxon) {
    taxon_models <- all_models %>% dplyr::filter(.data$taxon == !!taxon)

    purrr::map_dfr(nested_pairs, function(triplet) {
      m1 <- taxon_models$model[[which(taxon_models$model_name == triplet[1])]]
      m2 <- taxon_models$model[[which(taxon_models$model_name == triplet[2])]]
      m3 <- taxon_models$model[[which(taxon_models$model_name == triplet[3])]]

      an1 <- stats::anova(m1, m2, test = "Chisq") %>%
        as.data.frame() %>%
        tibble::rownames_to_column("model_term") %>%
        dplyr::mutate(taxon = taxon,
                      model_small = triplet[1],
                      model_large = triplet[2]
                      )

      an2 <- stats::anova(m2, m3, test = "Chisq") %>%
        as.data.frame() %>%
        tibble::rownames_to_column("model_term") %>%
        dplyr::mutate(taxon = taxon,
                      model_small = triplet[2],
                      model_large = triplet[3]
                      )

      dplyr::bind_rows(an1, an2)
    })
  })

  # Step 3: Drop model objects to save memory
  all_models$model <- NULL

  list(
    models = all_models,
    lrt = lrt_results
  )
}
