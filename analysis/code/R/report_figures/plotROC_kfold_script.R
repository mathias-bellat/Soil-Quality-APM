plotROC_kfold <- function(model, test = NULL, show_folds = FALSE) {
  
  if (!inherits(model, "SDMmodelCV")) {
    cli::cli_abort("This function is designed for k-fold cross-validation models (SDMmodelCV objects)",
                   call = NULL)
  }
  
  type <- if (inherits(model@models[[1]]@model, "Maxent")) "raw" else "link"
  
  # Courbe ROC vectorisée : tri + cumsum, O(n log n)
  # (remplace plotROC::geom_roc, qui teste chaque seuil un par un -> O(n^2))
  roc_curve <- function(pred, pa) {
    o <- order(pred, decreasing = TRUE)
    pred <- pred[o]
    pa <- pa[o]
    keep <- c(diff(pred) != 0, TRUE)          # un seul point par seuil distinct
    tpr <- cumsum(pa == 1)[keep] / sum(pa == 1)
    fpr <- cumsum(pa == 0)[keep] / sum(pa == 0)
    data.frame(fpr = c(0, fpr), tpr = c(0, tpr))
  }
  
  # AUC par la statistique de Mann-Whitney, calculée sur les prédictions déjà faites
  fast_auc <- function(pred, pa) {
    r <- rank(pred)
    n1 <- sum(pa == 1)
    n0 <- length(pa) - n1
    (sum(r[pa == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }
  
  make_curve <- function(label, pred, pa) cbind(set = label, roc_curve(pred, pa))
  
  k <- length(model@models)
  
  # ---- Entraînement : une seule prédiction par fold ----
  pred_tr <- lapply(model@models, function(m) predict(m, data = m@data, type = type))
  pa_tr   <- lapply(model@models, function(m) m@data@pa)
  auc_tr  <- mapply(fast_auc, pred_tr, pa_tr)
  
  curves <- list(make_curve(sprintf("Mean train %.4f", mean(auc_tr)),
                            unlist(pred_tr), unlist(pa_tr)))
  
  if (isTRUE(show_folds)) {
    curves <- c(curves, lapply(seq_len(k), function(i)
      make_curve(sprintf("K-fold %d %.4f", i, auc_tr[i]), pred_tr[[i]], pa_tr[[i]])))
  }
  
  # ---- Test : une seule prédiction par fold ----
  if (!is.null(test)) {
    pred_te <- lapply(model@models, function(m) predict(m, data = test, type = type))
    auc_te  <- vapply(pred_te, fast_auc, numeric(1), pa = test@pa)
    
    curves <- c(list(make_curve(sprintf("Mean test %.4f", mean(auc_te)),
                                unlist(pred_te), rep(test@pa, k))),
                curves)
  }
  
  df <- do.call(rbind, curves)
  # le libellé (avec l'AUC) est directement la valeur du groupe :
  # plus de décalage possible entre courbes et légende
  df$set <- factor(df$set, levels = unique(df$set))
  
  my_plot <- ggplot2::ggplot(df, ggplot2::aes(x = .data$fpr, y = .data$tpr,
                                              colour = .data$set)) +
    ggplot2::geom_path(linewidth = 0.5) +
    # un seul segment, au lieu d'un segment par ligne de df
    ggplot2::annotate("segment", x = 0, y = 0, xend = 1, yend = 1,
                      colour = "grey", linetype = 2) +
    ggplot2::scale_colour_discrete(name = "AUC") +
    ggplot2::labs(x = "False Positive Rate", y = "True Positive Rate") +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal() +
    ggplot2::theme(text = ggplot2::element_text(colour = "#666666"))
  
  # ---- Statistiques console ----
  cat("Cross-Validation ROC Statistics:\n")
  cat("Mean AUC train:", round(mean(auc_tr), 4), "\n")
  cat("Standard deviation AUC train:", round(sd(auc_tr), 4), "\n")
  cat("Min AUC train:", round(min(auc_tr), 4), "\n")
  cat("Max AUC train:", round(max(auc_tr), 4), "\n")
  if (!is.null(test)) {
    cat("Mean AUC test:", round(mean(auc_te), 4), "\n")
    cat("Standard deviation AUC test:", round(sd(auc_te), 4), "\n")
    cat("Min AUC test:", round(min(auc_te), 4), "\n")
    cat("Max AUC test:", round(max(auc_te), 4), "\n")
  }
  
  my_plot
}