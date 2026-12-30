# From repo root: Rscript --vanilla run_example.R [--quick | visits.csv output_dir]
source("R/ct_sustain.R")
source("R/plot.R")
main <- function(args) {
    quick <- identical(args, "--quick")
    custom <- length(args) == 2L && !startsWith(args[1], "--")
    if (!(quick || custom || !length(args)))
        stop("Use no arguments, --quick, or visits.csv output_dir.")
    input <- if (custom) args[1] else "data/visits.csv"
    dest <- if (custom) args[2] else if (quick) "results/quick" else "results/refit"
    if (custom && file.exists(dest))
        stop("Please specify a new output folder for your own data.")
    data <- read_visits(input)
    cat("Subjects:", data$n, " Visits:", nrow(data$x), "\n")
    if (quick) {
        message("Using the saved synthetic fit. No parameter search.")
        fit <- readRDS("example_fit.rds")
    } else {
        message("Fitting two subtypes with four random starts ...")
        fit <- fit_ct(data)
    }
    results <- summarize_ct(data, fit)
    write_results(results, fit, dest)
    plot_ct(results, file.path(dest, "timelines.png"))
    print(results$subtypes, row.names = FALSE, digits = 4)
    print(head(results$visits[,1:7]), row.names = FALSE, digits = 3)
    cat("Results:", dest, "\n")
    invisible(results)
}
if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
