# Rebuild the teaching dataset from scratch: Rscript --vanilla generate_data.R
# All subjects, visit schedules and measurements are simulated.
source("R/ct_engine.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(18632)
n <- 200L
subtype <- sample(rep(1:2, c(90L, 110L)))
orders <- list(c(4, 7, 5, 8, 1, 6, 9, 2, 3), c(1, 2, 4, 3, 7, 5, 8, 6, 9))
# Columns represent stages 0:8. Stage 9 is absorbing.
duration <- rbind(c(1.2, 1.1, 1.3, 1.6, 1.5, 1.3, 1.1, 1.0, 1.2),
                  c(1.5, 2.0, 1.9, 1.7, 1.8, 1.6, 1.8, 1.5, 1.6))
means <- lapply(orders, stage_means)
initial <- sample(0:7, n, replace = TRUE, prob = c(3,3,3,3,2,2,1,1))
sim <- lapply(seq_len(n), function(i) {
    s <- subtype[i]
    times <- c(0, cumsum(sample(3:18, sample(4:7, 1L), replace = TRUE))) / 12
    # Simulate a continuous path, then observe it only at the visit times.
    waits <- rexp(9L - initial[i], rate = 1 / duration[s, (initial[i]+1L):9L])
    stage <- initial[i] + findInterval(times, cumsum(waits))
    y <- means[[s]][stage+1L, , drop = FALSE] + matrix(rnorm(length(times)*3L), ncol = 3L)
    data.frame(subject_id = sprintf("SYN%03d", i), time_years = round(times, 8),
               hippocampus = round(y[,1], 6), temporal = round(y[,2], 6),
               other_cortical = round(y[,3], 6), true_subtype = s, true_stage = stage)
})
sim <- do.call(rbind, sim)
events <- paste0(rep(c("H","T","O"), each = 3), 1:3)
pars <- data.frame(true_subtype = rep(1:2, each = 9), from_stage = 0:8,
                   next_event = events[unlist(orders)], mean_years = as.vector(t(duration)))
dir.create("data/truth", recursive = TRUE, showWarnings = FALSE)
write.csv(sim[,1:5], "data/visits.csv", row.names = FALSE)
write.csv(sim[,c(1,2,6,7)], "data/truth/latent_states.csv", row.names = FALSE)
write.csv(pars, "data/truth/parameters.csv", row.names = FALSE)
cat(n, "synthetic subjects,", nrow(sim), "visits\n")
