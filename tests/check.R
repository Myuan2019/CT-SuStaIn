# Run at repository root with Rscript --vanilla tests/check.R
source("R/ct_sustain.R")
source("validate_example.R")
fit <- readRDS("example_fit.rds")
x <- read_visits("data/visits.csv")
res <- summarize_ct(x, fit)
near <- function(a, b, eps = 1e-8) stopifnot(all(is.finite(a)), all(is.finite(b)),
                                           length(a) == length(b), max(abs(a-b)) < eps)
stopifnot(x$n == 200L, nrow(x$x) == 1278L, all(x$gaps[x$gaps>0] > 0),
          all(res$visits$map_subtype == res$subjects$map_subtype[x$id]),
          all(res$visits$map_stage %in% 0:9), nrow(res$sojourn) == 18L)
near(rowSums(res$subjects[,5:6]), rep(1,x$n))
near(rowSums(res$visits[paste0("p_stage_",0:9)]), rep(1,nrow(x$x)))
near(res$sojourn$mean_years, 1/res$sojourn$rate_per_year)
near(res$subtypes$first_to_last_years, rowSums(1/fit$rates[,2:9]))
near(sum(res$initial_stage$probability),1)
for (o in fit$orders) {
    stopifnot(all(sort(o) == 1:9))
    for (k in 0:2) stopifnot(all(diff(match(3*k+1:3,o)) > 0))
}

# Compare direct summation over all two-visit paths against smoothing.
# A second subject with only one visit exercises the ragged history.
tiny <- pack_ct_visits(x$x[1:3,], c("a","b"), c(2L,1L), c(0,.7,0), c(0,.7,0),
                       times = c(0,.7,0))
post <- score_ct(tiny,fit)
joint <- lapply(1:2, function(s) {
    mu <- stage_means(fit$orders[[s]])
    density <- function(i) apply(mu,1,function(m) prod(dnorm(tiny$x[i,], m)))
    P <- matrix(transitions(tiny,fit$rates[s,])$blocks[[2]][1,],10,10)
    near(rowSums(P),rep(1,10))
    stopifnot(all(P[lower.tri(P)] == 0))
    fit$fractions[s] * outer(fit$pi*density(1),density(2)) * P
})
weight <- vapply(joint,sum,0)
near(post$subjects$p_subtype_1[1],weight[1]/sum(weight))
p <- joint[[which.max(weight)]]
near(as.matrix(post$visits[1:2,paste0("p_stage_",0:9)]),
     rbind(rowSums(p),colSums(p))/sum(p))
solo <- score_ct(subset_ct_visits(tiny,2L),fit)
near(solo$visits$expected_stage,post$visits$expected_stage[3])
near(solo$subjects$p_subtype_1,post$subjects$p_subtype_1[2])
# Exponential equal-rate special case: Poisson counts capped at nine.
P <- matrix(transitions(tiny,rep(1,9))$blocks[[2]][1,],10,10)
near(P[1,],c(dpois(0:8,.7),ppois(8,.7,lower.tail=FALSE)))

tmp <- tempfile()
write_results(res, fit, tmp)
metrics <- validate(tmp)
stopifnot(metrics[["exact_orders"]] == 2, metrics[["subject_accuracy"]] > .9)
# Invalid input should fail before estimation.
raw <- read.csv("data/visits.csv", nrows=3)
bad <- file.path(tmp,"duplicate.csv")
write.csv(rbind(raw,raw[1,]), bad, row.names=FALSE)
stopifnot(inherits(try(read_visits(bad),silent=TRUE),"try-error"))
cat("All checks passed.\n")
