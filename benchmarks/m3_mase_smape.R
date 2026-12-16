# Execute a partir da raiz do pacote com Mcomp e pkgload instalados.
# Use M3_CORES=1 para executar sem cluster.
library(Mcomp)

score_series <- function(z) {
  scale <- mean(abs(diff(as.numeric(z$x), lag = frequency(z$x))))
  stopifnot(length(z$xx) == z$h, is.finite(scale), scale > 0)
  models <- list(forecTheta::stm, forecTheta::otm, forecTheta::dstm, forecTheta::dotm)
  do.call(rbind, lapply(models, function(model) {
    fit <- model(z$x, h = z$h, level = NULL)
    data.frame(Model = fit$method, Period = z$period, h = z$h,
               sMAPE = forecTheta::errorMetric(z$xx, fit$mean, type = "sAPE"),
               MASE = forecTheta::errorMetric(z$xx, fit$mean, type = "AE") / scale)
  }))
}

summarise_m3 <- function(scores) {
  # Cada data prevista recebe o mesmo peso, inclusive no total.
  groups <- c(Yearly = "YEARLY", Quarterly = "QUARTERLY",
              Monthly = "MONTHLY", Other = "OTHER")
  stopifnot(all(scores$Period %in% groups))
  rows <- lapply(unique(scores$Model), function(model) {
    d <- scores[scores$Model == model, ]
    summary_row <- function(x, label) {
      data.frame(Period = label, sMAPE = weighted.mean(x$sMAPE, x$h),
                 MASE = weighted.mean(x$MASE, x$h), Model = model)
    }
    by_period <- lapply(names(groups), function(label) {
      x <- d[d$Period == groups[[label]], ]
      if (nrow(x)) summary_row(x, label)
    })
    rbind(do.call(rbind, by_period), summary_row(d, "All"))
  })
  do.call(rbind, rows)
}

benchmark_m3 <- function(series, cores = 1L) {
  stopifnot(length(series) > 0, is.finite(cores), cores >= 1)
  if (cores == 1L) {
    pkgload::load_all(".", quiet = TRUE)
    scores <- lapply(series, score_series)
  } else {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterEvalQ(cl, {
      pkgload::load_all(".", quiet = TRUE)
      NULL
    })
    scores <- parallel::parLapplyLB(cl, series, score_series)
  }
  summarise_m3(do.call(rbind, scores))
}

if (sys.nframe() == 0L) {
  cores <- as.integer(Sys.getenv("M3_CORES", "4"))
  results <- benchmark_m3(M3, cores)
  results[c("sMAPE", "MASE")] <- round(results[c("sMAPE", "MASE")], 2)
  print(results)
}
