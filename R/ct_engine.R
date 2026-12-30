# CT-SuStaIn estimation for three longitudinal z scores and one to five subtypes.
# R uses event IDs 1:9 in biomarker-major order (H1..H3, T1..T3, O1..O3).

pack_ct_visits <- function(x, subjects, lengths, gaps, em_gaps, baseline_dx = NULL, times = NULL, z_max = 5) {
    visit <- sequence(lengths)
    list(x = x, id = rep(seq_along(subjects), lengths), subjects = subjects, lengths = lengths,
         n = length(subjects), gaps = gaps, em_gaps = em_gaps, baseline_dx = baseline_dx, times = times, z_max = z_max,
         blocks = unname(split(seq_along(visit), factor(visit, levels = seq_len(max(visit))))))
}

read_ct_visits <- function(path) {
    markers <- c("hippocampus", "temporal", "other_cortical")
    fields <- c(subject_id = "character", time_years = "numeric", delta_years = "numeric",
                baseline_dx = "character", setNames(rep("numeric", 3L), markers),
                age_at_scan = "numeric", SEX_MALE = "numeric", PTEDUCAT = "numeric")
    read_fields <- function(file, types) {
        header <- names(read.csv(file, nrows = 0L))
        classes <- unname(types[header])
        classes[is.na(classes)] <- "NULL"
        read.csv(file, colClasses = classes)
    }
    if (dir.exists(path)) {
        d <- read_fields(file.path(path, "visit_metadata.csv"), c(row_id = "character", fields[setdiff(names(fields),markers)]))
        z <- read_fields(file.path(path, "biomarker_matrix.csv"), c(row_id = "character", fields[markers]))
        stopifnot("row_id" %in% names(d), "row_id" %in% names(z),
                  all(markers %in% names(z)), !anyNA(d$row_id), !anyNA(z$row_id),
                  !anyDuplicated(d$row_id), !anyDuplicated(z$row_id), setequal(d$row_id, z$row_id))
        d[markers] <- z[match(d$row_id, z$row_id), markers, drop = FALSE]
    } else {
        d <- read_fields(path, fields)
    }
    stopifnot(all(c("subject_id", "time_years", markers) %in% names(d)), nrow(d) > 0L,
              !anyNA(d$subject_id), all(nzchar(d$subject_id)),
              is.numeric(d$time_years), all(is.finite(d$time_years)), all(d$time_years >= 0))
    subjects <- sort(unique(d$subject_id), method = "radix")
    if (all(grepl("^[0-9]+$", subjects))) subjects <- subjects[order(as.numeric(subjects))]
    d <- d[order(match(d$subject_id, subjects), d$time_years), ]
    x <- as.matrix(d[, markers])
    stopifnot(is.numeric(x), all(is.finite(x)))
    id <- match(d$subject_id, unique(d$subject_id))
    lengths <- tabulate(id)
    visit <- sequence(lengths)
    gaps <- c(0, diff(d$time_years))
    gaps[visit == 1L] <- 0
    stopifnot(all(gaps[visit > 1L] > 0))
    em_gaps <- gaps
    if ("delta_years" %in% names(d)) {
        em_gaps <- d$delta_years
        stopifnot(all(is.finite(em_gaps)), all(em_gaps[visit == 1L] == 0),
                  all(em_gaps[visit > 1L] > 0), all(abs(em_gaps-gaps) <= 1e-12+1e-10*abs(gaps)))
    }
    dx <- NULL
    if ("baseline_dx" %in% names(d)) {
        dx <- d$baseline_dx[visit == 1L]
        inconsistent <- is.na(d$baseline_dx) | is.na(dx[id]) | d$baseline_dx != dx[id]
        dx[unique(id[inconsistent])] <- NA_character_
    }
    result <- pack_ct_visits(x, subjects, lengths, gaps, em_gaps, dx, d$time_years)
    result$demographics <- d[visit==1L,intersect(c("age_at_scan","SEX_MALE","PTEDUCAT"),names(d)),drop=FALSE]
    result
}

subset_ct_visits <- function(data, index) {
    stopifnot(length(index) > 0L, all(index %in% seq_len(data$n)))
    lengths <- data$lengths[index]
    first <- cumsum(c(1L, head(data$lengths, -1L)))
    rows <- rep(first[index], lengths) + sequence(lengths) - 1L
    pack_ct_visits(data$x[rows, , drop = FALSE], data$subjects[index], lengths,
                   data$gaps[rows], data$em_gaps[rows], data$baseline_dx[index], data$times[rows], data$z_max)
}

stage_means <- function(order, z_max = 5) {
    stopifnot(identical(sort(as.integer(order)), 1:9))
    pos <- match(1:9, order)
    vapply(0:2, function(b) {
        knots <- pos[3*b + 1:3]
        stopifnot(all(diff(knots) > 0))
        approx(c(0, knots, 10), c(0:3, z_max), xout = 0:9 + .5)$y
    }, numeric(10))
}

emission <- function(data, order) {
    means <- stage_means(order, if (is.null(data$z_max)) 5 else data$z_max)
    log_e <- tcrossprod(data$x, means) -
        outer(.5 * rowSums(data$x^2) + 1.5 * log(2*pi), .5 * rowSums(means^2), "+")
    offset <- Reduce(pmax, lapply(1:10, function(j) log_e[, j]))
    list(prob = exp(log_e - offset), offset = offset)
}

# Uniformization gives all exp(Q * gap) values from the same small matrix powers.
# q is held fixed when differentiating this identity. Equal rates are allowed.
transitions <- function(data, rates) {
    q <- max(rates)
    B <- diag(10)
    B[cbind(1:9, 1:9)] <- 1 - rates/q
    B[cbind(1:9, 2:10)] <- rates/q
    mu <- q * data$gaps
    last <- max(1L, qpois(1e-17, max(mu), lower.tail = FALSE) + 1L)
    weights <- matrix(vapply(0:last, dpois, numeric(length(mu)), lambda = mu), nrow = length(mu))
    powers <- vector("list", last + 1L)
    powers[[1L]] <- diag(10)
    for (k in seq_len(last)) powers[[k+1L]] <- powers[[k]] %*% B
    flat <- weights %*% t(vapply(powers, as.numeric, numeric(100)))
    blocks <- lapply(data$blocks, function(ix) flat[ix, , drop = FALSE])
    list(blocks = blocks, weights = weights, powers = powers, B = B, q = q)
}

# Each row holds one visit's 10-by-10 transition matrix in column-major order.
batch_transition <- function(x, P, backward = FALSE) {
    n <- nrow(x)
    cols <- lapply(1:10, function(j) {
        cols <- if (backward) j + 10L*(0:9) else 1:10 + 10L*(j-1L)
        rowSums(x * P[, cols, drop = FALSE])
    })
    matrix(unlist(cols, use.names = FALSE), n, 10L)
}

forward <- function(data, e, tr, pi, save = FALSE) {
    ll <- numeric(data$n)
    a <- matrix(0, data$n, 10L)
    if (save) {
        alpha <- matrix(0, nrow(data$x), 10L)
        scale <- numeric(nrow(data$x))
    }
    for (k in seq_along(data$blocks)) {
        ix <- data$blocks[[k]]
        id <- data$id[ix]
        pred <- if (k == 1L) matrix(pi, length(id), 10L, byrow = TRUE) else
                    batch_transition(a[id, , drop = FALSE], tr$blocks[[k]])
        w <- pred * e$prob[ix, , drop = FALSE]
        z <- rowSums(w)
        a[id, ] <- w/z
        ll[id] <- ll[id] + log(z) + e$offset[ix]
        if (save) {
            alpha[ix, ] <- a[id, , drop = FALSE]
            scale[ix] <- z
        }
    }
    if (save) list(ll = ll, alpha = alpha, scale = scale) else ll
}

# Reverse the forward recursion and the recurrence B^k = B^(k-1) B.
# diag(d log L / d Q) is exposure; the superdiagonal times the rate is count.
path_statistics <- function(data, e, tr, fw, responsibility, rates) {
    b <- matrix(1, data$n, 10L)
    G <- matrix(0, nrow(data$x), 100L)
    for (k in rev(seq_along(data$blocks)[-1L])) {
        ix <- data$blocks[[k]]
        id <- data$id[ix]
        right <- b[id, , drop = FALSE] * e$prob[ix, , drop = FALSE] / fw$scale[ix]
        left <- fw$alpha[ix-1L, , drop = FALSE] * responsibility[id]
        G[ix, ] <- do.call(cbind, lapply(1:10, function(j) left * right[, j]))
        b[id, ] <- batch_transition(right, tr$blocks[[k]], backward = TRUE)
    }
    by_power <- crossprod(tr$weights, G)
    m <- length(tr$powers)
    adj <- matrix(by_power[m, ], 10L, 10L)
    grad <- matrix(0, 10L, 10L)
    for (k in m:2L) {
        grad <- grad + crossprod(tr$powers[[k-1L]], adj)
        adj <- matrix(by_power[k-1L, ], 10L, 10L) + tcrossprod(adj, tr$B)
    }
    grad <- grad / tr$q
    list(exposure = diag(grad)[1:9], events = rates * grad[cbind(1:9, 2:10)],
         intervals = sum((data$lengths-1L) * responsibility))
}

mixture <- function(columns, fractions) {
    if (length(columns) == 1L)
        return(list(ll = columns[[1L]], weights = matrix(1, length(columns[[1L]]), 1L)))
    if (length(columns) == 2L) {
        a <- columns[[1L]] + log(fractions[1L])
        b <- columns[[2L]] + log1p(-fractions[1L])
        m <- pmax(a, b)
        ll <- m + log(exp(a-m) + exp(b-m))
        w <- exp(a-ll)
        return(list(ll = ll, weights = cbind(w, 1-w)))
    }
    joint <- sweep(do.call(cbind, columns), 2L, log(fractions), "+")
    top <- Reduce(pmax, asplit(joint, 2L))
    masses <- exp(joint - as.numeric(top))
    total <- rowSums(masses)
    list(ll = as.numeric(top) + log(total), weights = masses / total)
}

evaluate_rates <- function(data, em, rates, fractions, pi) {
    subtypes <- seq_along(em)
    tr <- lapply(subtypes, function(s) transitions(data, rates[s, ]))
    fw <- lapply(subtypes, function(s) forward(data, em[[s]], tr[[s]], pi, TRUE))
    columns <- lapply(fw, "[[", "ll")
    mix <- mixture(columns, fractions)
    st <- lapply(subtypes, function(s)
        path_statistics(data, em[[s]], tr[[s]], fw[[s]], mix$weights[, s], rates[s, ]))
    updated <- colMeans(mix$weights)
    if (length(em) == 2L) updated <- c(mean(mix$weights[, 1L]), 1-mean(mix$weights[, 1L]))
    list(ll = sum(mix$ll), fractions = updated, stats = st, transitions = tr, columns = columns)
}

gamma_log_prior <- function(rates) sum(.1625 * log(rates) - .25 * rates)

fixed_objective <- function(data, orders, pi, penalized = TRUE) {
    em <- lapply(orders, function(o) emission(data, o))
    D <- diff(diag(8), differences = 2L)
    function(x) {
        p <- decode(x)
        rates <- p$rates
        theta <- matrix(head(x, length(rates)), nrow(rates), byrow = TRUE)
        fit <- evaluate_rates(data, em, rates, p$fractions, pi)
        g <- t(vapply(seq_along(orders), function(s) rates[s, ] * fit$stats[[s]]$exposure -
                                           fit$stats[[s]]$events, numeric(9)))
        value <- -fit$ll
        if (penalized) {
            curvature <- theta[, -1L, drop = FALSE] %*% t(D)
            centered <- theta - log(.65)
            value <- value - gamma_log_prior(rates) + 2*sum(curvature^2) + .5*sum(centered^2)
            g <- g - .1625 + .25*rates + centered
            g[, -1L] <- g[, -1L] + 4 * curvature %*% D
        }
        list(value = value, gradient = c(t(g), data$n * head(p$fractions-fit$fractions, -1L)),
             log_likelihood = fit$ll)
    }
}

encode <- function(rates, f) {
    k <- nrow(rates)
    ratios <- if (k == 2L) qlogis(f[1L]) else log(head(f, -1L) / f[k])
    c(log(t(rates)), ratios)
}

decode <- function(x) {
    k <- (length(x)+1L) %/% 10L
    stopifnot(k %in% 1:5, length(x) == 10L*k-1L)
    index <- seq_len(9L*k)
    if (k == 2L) {
        f <- plogis(x[19L])
        fractions <- c(f, 1-f)
    } else {
        logits <- c(x[-index], 0)
        weights <- exp(logits - max(logits))
        fractions <- weights / sum(weights)
    }
    list(rates = matrix(exp(x[index]), k, byrow = TRUE), fractions = fractions, fraction = fractions[1L])
}

polish <- function(objective, start, penalized, simulation = FALSE) {
    last_x <- NULL
    last <- NULL
    eval <- function(x) {
        if (!identical(x, last_x)) {
            last <<- objective(x)
            last_x <<- x
        }
        last
    }
    k <- (length(start)+1L) %/% 10L
    alr_bound <- if (penalized && !simulation) 15 else Inf
    low <- c(rep(log(if (simulation) 1e-6 else .01), 9L*k), rep(-alr_bound, k-1L))
    high <- c(rep(log(50), 9L*k), rep(alr_bound, k-1L))
    trial <- function(x, ftol, gtol, it, memory) {
        optim(x, function(y) eval(y)$value, function(y) eval(y)$gradient, method = "L-BFGS-B",
              lower = low, upper = high, control = list(factr = ftol/.Machine$double.eps,
              pgtol = gtol, maxit = it, lmm = memory))
    }
    initial <- eval(start)$value
    if (penalized) {
        x <- start
        for (i in 1:3) {
            if (simulation) {
                x <- trial(x, 2.3e-16, 1e-7, 1000L, 16L)$par
                if (max(abs(eval(x)$gradient)) < 1e-4) break
                next
            }
            opt <- trial(x, 1e-15, 1e-10, 700L, 30L)
            if (is.finite(opt$value) && opt$value <= eval(x)$value + 1e-9) x <- opt$par
        }
    } else {
        opt <- trial(start, 1e-12, 1e-8, 500L, 10L)
        if (opt$convergence != 0L || max(abs(eval(opt$par)$gradient)) >= .001 ||
            opt$value > initial + 1e-8) {
            second <- trial(opt$par, 1e-15, 1e-9, 2000L, 10L)
            if (second$value <= opt$value) opt <- second
        }
        # R may end a line search at a stationary point. Let L-BFGS-B test
        # its projected gradient there at the study's acceptance tolerance.
        if (opt$convergence == 52L) {
            restart <- trial(opt$par, 1e-15, .001, 2000L, 10L)
            if (restart$convergence == 0L && restart$value <= opt$value + 1e-10) opt <- restart
        }
        x <- opt$par
    }
    result <- eval(x)
    g <- result$gradient
    eps <- if (penalized) 1e-8 else log1p(1e-6)
    g[(x <= low + eps & g > 0) | (x >= high - eps & g < 0)] <- 0
    if (!simulation && !penalized && (opt$convergence != 0L || max(abs(g)) >= .001 || result$value > initial + 1e-8))
        stop("Preliminary fixed-sequence polish failed its stationarity check.")
    list(point = x, value = result$value, gradient = result$gradient, projected_score = max(abs(g)),
         log_likelihood = result$log_likelihood)
}

insertions <- function(order, event) {
    reduced <- order[order != event]
    lower <- if ((event-1L) %% 3L == 0L) 0L else match(event-1L, reduced)
    upper <- if (event %% 3L == 0L) 8L else match(event+1L, reduced)-1L
    lapply(lower:upper, function(i) append(reduced, event, after = i))
}

sequence_key <- function(order) paste(order, collapse = "")
emission_cache <- function(data) {
    cache <- new.env(hash = TRUE, parent = emptyenv())
    function(order) {
        key <- sequence_key(order)
        if (is.null(cache[[key]])) cache[[key]] <- emission(data, order)
        cache[[key]]
    }
}

greedy_sweep <- function(data, orders, get_emission, fit, fractions, pi, sweep) {
    cols <- fit$columns
    value <- fit$ll
    k <- length(orders)
    for (position in seq_along(orders)) {
        s <- sweep[position]
        events <- sweep[k + (position-1L)*9L + 1:9]
        for (event in events) {
            from <- orders[[s]]
            for (candidate in insertions(from, event)) {
                if (all(from == candidate)) next
                ll <- forward(data, get_emission(candidate), fit$transitions[[s]], pi)
                columns <- cols
                columns[[s]] <- ll
                proposed <- sum(mixture(columns, fractions)$ll)
                if (proposed > value + 1e-6) {
                    cols[[s]] <- ll
                    orders[[s]] <- candidate
                    value <- proposed
                }
            }
        }
    }
    orders
}

random_legal_order <- function() {
    counts <- integer(3)
    vapply(1:9, function(i) {
        available <- which(counts < 3L)
        b <- available[sample.int(length(available), 1L)]
        counts[b] <<- counts[b]+1L
        (b-1L)*3L + counts[b]
    }, integer(1L))
}

random_starts <- function(seed, subtypes = 2L) {
    stopifnot(length(subtypes) == 1L, subtypes %in% 1:5)
    set.seed(seed)
    starts <- vector("list", 4L)
    seen <- character()
    for (i in seq_along(starts)) {
        repeat {
            orders <- replicate(subtypes, random_legal_order(), simplify = FALSE)
            key <- paste(sort(vapply(orders, sequence_key, "")), collapse = "/")
            if (!(key %in% seen)) break
        }
        seen <- c(seen, key)
        rates <- matrix(pmin(50/1.01, pmax(.0101, .65*exp(rnorm(9L*subtypes, sd = .25)))), subtypes, byrow = TRUE)
        f <- rgamma(subtypes, shape = 1)
        sweeps <- t(replicate(160L, c(sample.int(subtypes), replicate(subtypes, sample.int(9L)))))
        fractions <- f/sum(f)
        starts[[i]] <- list(orders = orders, rates = rates, fractions = fractions,
                            fraction = fractions[1L], sweeps = sweeps)
    }
    starts
}

em_start <- function(data, start, get_emission, simulation = FALSE) {
    original_gaps <- data$gaps
    data$gaps <- data$em_gaps
    pi <- rep(.1, 10L)
    orders <- start$orders
    rates <- start$rates
    fractions <- start[["fractions"]]
    if (is.null(fractions) && length(orders) == 2L) fractions <- c(start$fraction, 1-start$fraction)
    stopifnot(length(fractions) == length(orders), all(fractions > 0), abs(sum(fractions)-1) < 1e-10)
    stationary <- 0L
    state <- function() evaluate_rates(data, lapply(orders, get_emission), rates, fractions, pi)
    fit <- state()
    for (i in seq_len(if (simulation) 40L else 160L)) {
        old <- fit$ll + if (simulation) 0 else gamma_log_prior(rates)
        f <- pmax(fit$fractions, 1e-8)
        fractions <- if (simulation) fit$fractions else f/sum(f)
        for (s in seq_along(orders)) {
            st <- fit$stats[[s]]
            if (simulation) {
                identified <- st$exposure > 0
                rates[s, identified] <- pmin(50, pmax(1e-6, st$events[identified]/st$exposure[identified]))
            } else rates[s, ] <- pmin(50, pmax(.01, (st$events+.1625)/(st$exposure+.25)))
        }
        fit <- state()
        moved <- greedy_sweep(data, orders, get_emission, fit, fractions, pi, start$sweeps[i, ])
        if (!identical(moved, orders)) {
            orders <- moved
            fit <- state()
        }
        current <- fit$ll + if (simulation) 0 else gamma_log_prior(rates)
        relative <- (current - old)/max(1, abs(old))
        small_score <- simulation || all(vapply(seq_along(orders), function(s) {
            st <- fit$stats[[s]]
            r <- rates[s, ]
            g <- r*(st$exposure+.25) - st$events-.1625
            g[(abs(r-.01) <= 1e-12+1e-8*.01 & g>0) | (abs(r-50) <= 1e-12+1e-8*50 & g<0)] <- 0
            max(abs(g)) <= .001*max(1, st$intervals)
        }, logical(1L)))
        stationary <- if (relative < 1e-4 && small_score) stationary+1L else 0L
        if (stationary >= 3L) break
    }
    if (!simulation && stationary < 3L) stop("Four-start search exceeded the 160-iteration EM budget.")
    data$gaps <- original_gaps
    opt <- polish(fixed_objective(data, orders, pi, penalized = FALSE), encode(rates, fractions), FALSE, simulation)
    c(list(orders = orders, nll = opt$value, iterations = i), decode(opt$point))
}

calibrate_pi <- function(data, orders, fraction, tolerance = 1e-10) {
    ix <- data$blocks[[1L]]
    e <- lapply(orders, function(o) emission(data, o))
    if (length(orders) == 2L) fraction <- c(fraction[1L], 1-fraction[1L])
    offset <- Reduce(pmax, lapply(e, function(z) z$offset[ix]))
    base <- Reduce(`+`, lapply(seq_along(orders), function(s)
        fraction[s] * exp(e[[s]]$offset[ix]-offset) * e[[s]]$prob[ix, , drop = FALSE]))
    pi <- rep(.1, 10L)
    for (i in seq_len(20000L)) {
        w <- sweep(base, 2L, pi, "*")
        updated <- (colSums(w/rowSums(w)) + .2)/(nrow(w)+2)
        if (max(abs(updated-pi)) <= tolerance) return(updated)
        pi <- updated
    }
    stop("Initial-stage calibration did not converge.")
}

neighbors <- function(order) {
    moves <- do.call(c, lapply(order, function(event) insertions(order, event)))
    keys <- vapply(moves, sequence_key, "")
    wanted <- sort(setdiff(unique(keys), sequence_key(order)))
    c(list(order), moves[match(wanted, keys)])
}

# Each matrix contains participant log likelihoods, with one column per legal order.
# The best remaining order for each individual bounds every joint completion.
best_joint <- function(columns, fractions) {
    k <- length(columns)
    add_logs <- function(a, b) {
        top <- pmax(a, b)
        value <- top + log1p(exp(-abs(a-b)))
        value[top == -Inf] <- -Inf
        value
    }
    weighted <- Map(function(m, f) m + log(f), columns, fractions)
    tail_bound <- vector("list", k+1L)
    empty <- rep(-Inf, nrow(columns[[1L]]))
    tail_bound[[k+1L]] <- empty
    for (s in rev(seq_len(k))) {
        maxima <- apply(weighted[[s]], 1L, max)
        tail_bound[[s]] <- add_logs(maxima, tail_bound[[s+1L]])
    }
    baseline <- sum(Reduce(add_logs, lapply(weighted, function(m) m[, 1L])))
    best <- baseline
    indices <- rep(1L, k)
    visit <- function(s, partial, path) {
        next_ll <- add_logs(weighted[[s]], partial)
        if (s == k) {
            scores <- colSums(next_ll)
            j <- which.max(scores)
            if (scores[j] > best) {
                best <<- scores[j]
                indices <<- c(path, j)
            }
            return(invisible(NULL))
        }
        bounds <- colSums(add_logs(next_ll, tail_bound[[s+1L]]))
        for (j in order(bounds, decreasing = TRUE, method = "radix")) {
            if (bounds[j] < best - 1e-8) break
            visit(s+1L, next_ll[, j], c(path, j))
        }
    }
    visit(1L, empty, integer())
    list(indices = indices, gain = best-baseline)
}

scan_joint <- function(data, orders, x, pi, get_emission) {
    p <- decode(x)
    choices <- lapply(orders, neighbors)
    columns <- lapply(seq_along(orders), function(s) {
        tr <- transitions(data, p$rates[s, ])
        do.call(cbind, lapply(choices[[s]], function(o) forward(data, get_emission(o), tr, pi)))
    })
    scan <- best_joint(columns, p$fractions)
    list(orders = Map(function(options, j) options[[j]], choices, scan$indices), gain = scan$gain)
}

align_two_orders <- function(orders, reference) {
    stopifnot(length(orders) == 2L, length(reference) == 2L)
    concordance <- function(p) sum(vapply(1:2, function(s)
        cor(order(orders[[p[s]]]), order(reference[[s]]), method = "kendall"), 0.))
    if (concordance(2:1) > concordance(1:2)) 2:1 else 1:2
}

ct_search <- function(data, starts = random_starts(41827L), cohort = TRUE, reference_orders = NULL, simulation = FALSE,
                      pi_tolerance = if (simulation) 1e-11 else 1e-10) {
    stopifnot(length(starts) == 4L, any(data$lengths > 1L))
    get_emission <- emission_cache(data)
    fits <- lapply(seq_along(starts), function(i) {
        fit <- em_start(data, starts[[i]], get_emission, simulation)
        message(sprintf("Start %d: %d EM iterations, negative log likelihood %.9f", i, fit$iterations, fit$nll))
        fit
    })
    winner <- which.min(vapply(fits, "[[", 0., "nll"))
    pre <- fits[[winner]]
    k <- length(pre$orders)
    idx <- seq_len(k)
    if (!is.null(reference_orders)) {
        idx <- align_two_orders(pre$orders, reference_orders)
    } else if (cohort) {
        idx <- order(vapply(pre$orders, function(o) match(4L, o), integer(1L)))
    }
    orders <- pre$orders[idx]
    preliminary_orders <- orders
    rates <- pre$rates[idx, , drop = FALSE]
    f <- pre$fractions[idx]
    pi <- calibrate_pi(data, orders, f, pi_tolerance)
    objective <- fixed_objective(data, orders, pi)
    equal <- rep(1/k, k)
    initial <- list(encode(rates, f), encode(matrix(.4, k, 9L), equal), encode(matrix(.1, k, 9L), equal))
    candidates <- lapply(initial, function(x) polish(objective, x, TRUE, simulation))
    fit <- candidates[[which.min(vapply(candidates, "[[", 0., "value"))]]
    for (moves in 0:8) {
        scan <- scan_joint(data, orders, fit$point, pi, get_emission)
        if (scan$gain <= 1e-6) break
        if (moves == 8L) stop("Final sequence search exceeded the move budget.")
        orders <- scan$orders
        fit <- polish(fixed_objective(data, orders, pi), fit$point, TRUE, simulation)
    }
    if (if (simulation) max(abs(fit$gradient)) > .001 else fit$projected_score/data$n > 1e-5)
        stop("Final rate and fraction score exceeded the study tolerance.")
    pars <- decode(fit$point)
    list(orders = orders, rates = pars$rates, fractions = pars$fractions, fraction = pars$fraction, pi = pi,
         pi_tolerance = pi_tolerance, objective = fit$value,
         score = fit$projected_score/data$n, log_likelihood = fit$log_likelihood, winner = winner, starts = fits,
         preliminary_orders = preliminary_orders, preliminary_fraction = f[1L], preliminary_fractions = f, preliminary_rates = rates,
         neighborhood_gain = scan$gain, joint_moves = moves)
}
