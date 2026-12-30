# Run from repository root. All functions use standard R.
source("R/ct_engine.R")

event_labels <- paste0(rep(c("H","T","O"), each = 3L), 1:3)

read_visits <- function(file) {
    required <- c("subject_id", "time_years", "hippocampus", "temporal", "other_cortical")
    if (!file.exists(file) || dir.exists(file)) stop("Expected a CSV file: ", file)
    fields <- names(read.csv(file, nrows = 0, check.names = FALSE))
    if (anyDuplicated(fields) || !all(required %in% fields))
        stop("Use unique column names including: ", paste(required, collapse = ", "))
    x <- tryCatch(read_ct_visits(file), error = function(e)
        stop("Check IDs, numeric z scores, non-negative times, duplicate visits or delta_years. ",
             conditionMessage(e), call. = FALSE))
    if (any(!nzchar(trimws(x$subjects)))) stop("Empty subject ID.")
    x
}

# The subtype count is supplied, while orders, fractions and rates are estimated.
fit_ct <- function(data, seed = 41827L) {
    if (!any(data$lengths > 1L)) stop("Rate estimation needs longitudinal observations.")
    ct_search(data, starts = random_starts(seed, subtypes = 2L))
}

# Forward-backward smoothing in a fixed subtype. Stored scales cancel the
# likelihood accumulated up to each visit, including for unequal visit counts.
smooth_one <- function(data, fit, s) {
    e <- emission(data, fit$orders[[s]])
    tr <- transitions(data, fit$rates[s, ])
    fw <- forward(data, e, tr, fit$pi, save = TRUE)
    beta <- matrix(1, nrow(data$x), 10L)
    for (j in rev(seq_along(data$blocks)[-1L])) {
        ix <- data$blocks[[j]]
        right <- beta[ix,,drop=FALSE] * e$prob[ix,,drop=FALSE] / fw$scale[ix]
        beta[ix-1L, ] <- batch_transition(right, tr$blocks[[j]], backward = TRUE)
    }
    p <- fw$alpha * beta
    list(loglik = fw$ll, stage = p / rowSums(p))
}

# Retrospective inference. Every visit in each subject's supplied history is used.
# Pass another dataset with the same z-score definitions to score it without refitting.
score_ct <- function(data, fit) {
    stopifnot(length(fit$orders) == 2L, all(fit$rates > 0),
              abs(sum(fit$fractions) - 1) < 1e-8)
    sm <- lapply(1:2, function(s) smooth_one(data, fit, s))
    mix <- mixture(lapply(sm, "[[", "loglik"), fit$fractions)
    w <- mix$weights
    subtype <- max.col(w, ties.method = "first")
    prob <- w[cbind(seq_len(data$n), subtype)]
    subjects <- data.frame(subject_id = data$subjects, n_visits = data$lengths,
                           map_subtype = subtype, subtype_probability = prob,
                           p_subtype_1 = w[,1], p_subtype_2 = w[,2])
    idx <- data$id
    # Keep both conditional distributions. The main call uses the MAP subtype.
    cond <- sm[[1]]$stage
    take2 <- subtype[idx] == 2L
    cond[take2, ] <- sm[[2]]$stage[take2, , drop = FALSE]
    marginal <- sm[[1]]$stage * w[idx,1] + sm[[2]]$stage * w[idx,2]
    if (any(!is.finite(marginal)) || max(abs(rowSums(marginal) - 1)) > 1e-8)
        stop("Invalid posterior mass. Check time units and marker scaling.")
    k <- max.col(cond, ties.method = "first")
    colnames(cond) <- paste0("p_stage_", 0:9)
    visits <- data.frame(subject_id = data$subjects[idx], time_years = data$times,
                         map_subtype = subtype[idx], subtype_probability = prob[idx],
                         map_stage = k-1L,
                         stage_probability = cond[cbind(seq_along(k), k)],
                         expected_stage = drop(cond %*% (0:9)),
                         marginal_map_stage = max.col(marginal, ties.method = "first")-1L,
                         marginal_expected_stage = drop(marginal %*% (0:9)), cond)
    list(subjects = subjects, visits = visits, log_likelihood = sum(mix$ll))
}

# Summarize the fitted model on the training data. Counts and exposure include
# unobserved inter-visit transitions under the model, weighted by subtype.
summarize_ct <- function(data, fit) {
    post <- score_ct(data, fit)
    if (abs(post$log_likelihood - fit$log_likelihood) > 1e-6)
        stop("Expected the training visits. Use score_ct() for a new cohort.")
    ev <- evaluate_rates(data, lapply(fit$orders, function(o) emission(data, o)),
                         fit$rates, fit$fractions, fit$pi)
    sojourn <- do.call(rbind, lapply(1:2, function(s) {
        events <- event_labels[fit$orders[[s]]]
        rate <- fit$rates[s, ]
        data.frame(subtype = s, stage = 0:8, to_stage = 1:9,
                   from_event = c("entry_state", head(events, -1)),
                   next_event = events, rate_per_year = rate, mean_years = 1/rate,
                   expected_exits = ev$stats[[s]]$events,
                   expected_exposure_years = ev$stats[[s]]$exposure)
    }))
    subtypes <- data.frame(subtype = 1:2, fraction = fit$fractions,
                           n_map = tabulate(post$subjects$map_subtype, 2),
                           event_order = vapply(fit$orders, function(o)
                               paste(event_labels[o], collapse = " > "), ""),
                           first_to_last_years = rowSums(1 / fit$rates[,2:9,drop=FALSE]))
    list(subjects = post$subjects, visits = post$visits, sojourn = sojourn,
         subtypes = subtypes, initial_stage = data.frame(stage = 0:9, probability = fit$pi))
}

write_results <- function(results, fit, path) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(path)) stop("Cannot create output directory.")
    for (nm in names(results))
        write.csv(results[[nm]], file.path(path, paste0(nm, ".csv")), row.names = FALSE)
    saveRDS(fit, file.path(path, "fit.rds"), version = 2)
    writeLines(capture.output(sessionInfo()), file.path(path, "session.txt"))
}
