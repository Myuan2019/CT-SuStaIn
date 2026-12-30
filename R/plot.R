# Event positions are expected times since each subtype's own first event.
plot_ct <- function(results, file) {
    cols <- c(H = "#2858A5", T = "#A54D18", O = "#087C6C")
    tt <- lapply(1:2, function(s) {
        z <- subset(results$sojourn, subtype == s)
        c(0, cumsum(z$mean_years[-1]))
    })
    last <- max(unlist(tt))
    png(file, width = 1560, height = 740, res = 150, bg = "white")
    on.exit(dev.off())
    par(mar = c(4.8, 1.6, 3.3, 1.7), family = "sans", fg = "#27364A",
        col.axis = "#465669", col.lab = "#27364A", mgp = c(2.2,.65,0))
    plot.new()
    plot.window(c(-0.025*last, 1.035*last), c(0, 2.7))
    title(main = "Fitted event order and mean passage times", adj = 0,
          cex.main = 1.28, line = 1.2, col.main = "#162C44")
    at <- pretty(c(0,last), 7)
    at <- at[at >= 0 & at <= last * 1.04]
    abline(v = at, col = "#E6ECF1", lty = 1)
    axis(1, at = at, tck = -.015, col = "#9CADB9", cex.axis = .84)
    title(xlab = "Years since each subtype's first event", cex.lab = .92)
    for (s in 1:2) {
        x <- tt[[s]]
        y <- 2.0 - (s-1)*1.22
        z <- subset(results$sojourn, subtype == s)
        cc <- cols[substr(z$next_event, 1, 1)]
        segments(0, y, tail(x,1), y, col = "#B7C6D2", lwd = 3)
        points(x, rep(y,9), pch = 21, bg = cc, col = "white", lwd = 1.4, cex = 1.6)
        text(x, y - .22, z$next_event, font = 2, col = cc, cex = .86)
        text(0, y + .34, sprintf("Subtype %d     %.1f%%     %.2f years", s,
             100*results$subtypes$fraction[s], tail(x, 1)), adj = 0,
             font = 2, col = "#162C44", cex = .98)
    }
    legend("bottomleft", legend = c("H   Hippocampus", "T   Temporal cortex",
           "O   Other cortex"), text.col = cols, bty = "n", horiz = TRUE,
           inset = c(0, -.018), cex = .81, text.font = 2)
}
