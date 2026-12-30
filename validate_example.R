# Synthetic-only evaluation. Never sourced by the fitter.
validate <- function(folder) {
    load_csv <- function(f) read.csv(file.path(folder, paste0(f, ".csv")))
    truth <- read.csv("data/truth/latent_states.csv")
    pars <- read.csv("data/truth/parameters.csv")
    visits <- load_csv("visits")
    subjects <- load_csv("subjects")
    durations <- load_csv("sojourn")
    # Resolve arbitrary subtype labels by minimizing rank discrepancies.
    distance <- function(i, j) {
        obs <- durations$next_event[durations$subtype == i]
        ref <- pars$next_event[pars$true_subtype == j]
        sum(abs(match(obs, ref) - seq_along(ref)))
    }
    aligned <- if (distance(1,1)+distance(2,2) <= distance(1,2)+distance(2,1)) 1:2 else 2:1
    ids <- match(subjects$subject_id, truth$subject_id)
    stopifnot(!anyNA(ids), length(ids) == length(unique(truth$subject_id)),
              !anyDuplicated(subjects$subject_id))
    sub_hit <- aligned[subjects$map_subtype] == truth$true_subtype[ids]
    z <- merge(visits, truth, by = c("subject_id", "time_years"))
    stopifnot(nrow(z) == nrow(visits), nrow(z) == nrow(truth))
    durations$true_subtype <- aligned[durations$subtype]
    a <- merge(durations, pars, by.x = c("true_subtype", "stage"),
               by.y = c("true_subtype", "from_stage"), suffixes = c("_fit","_true"))
    stopifnot(nrow(a) == 18L)
    a$abs_error_years <- abs(a$mean_years_fit - a$mean_years_true)
    metrics <- c(subject_accuracy = mean(sub_hit), visit_stage_accuracy = mean(z$map_stage == z$true_stage),
                 visit_stage_mae = mean(abs(z$map_stage-z$true_stage)),
                 exact_orders = sum(vapply(1:2, function(i) distance(i,aligned[i]) == 0, FALSE)),
                 sojourn_mae_stages_0_8_years = mean(a$abs_error_years),
                 sojourn_mae_stages_1_8_years = mean(a$abs_error_years[a$stage > 0]))
    write.csv(a, file.path(folder, "recovery.csv"), row.names = FALSE)
    write.csv(data.frame(metric = names(metrics), value = unname(metrics)),
              file.path(folder, "metrics.csv"), row.names = FALSE)
    print(metrics, digits = 5)
    invisible(metrics)
}
if (sys.nframe() == 0L) {
    args <- commandArgs(TRUE)
    validate(if (length(args)) args[1L] else "results/refit")
}
