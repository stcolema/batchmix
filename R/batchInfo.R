#!/usr/bin/Rscript
# Batch-level covariates for the batch-shift prior (see `batch_info` in
# ?runBatchMix and src/mvnSampler.h for the model).
#
# Each covariate becomes one group of design columns sharing a scale:
#   * a factor (or character/logical) gets one column per level (one-hot),
#     centred over the batches, so its level effects are exchangeable
#     N(0, delta_2 tau^2) random effects (Gelman, 2005, Ann. Statist. 33(1));
#   * a numeric covariate is centred and scaled to unit standard deviation
#     over the batches.
# Centring every column makes the covariate part of each batch's prior
# centre sum to zero over the fitted batches, so the shifts as a whole stay
# centred at zero and the shift/class-mean confound is pinned exactly as it
# is without covariates.

# The batch labels in the order the sampler indexes batches (0, ..., B - 1):
# batchSemiSupervisedMixtureModel() uses the sorted unique labels.
.batchLabels <- function(batch_vec) {
  levels(factor(batch_vec))
}

# Put the rows of `batch_info` in batch order and drop any `batch` column.
.alignBatchInfo <- function(batch_info, batch_labels) {
  B <- length(batch_labels)
  if (is.matrix(batch_info)) {
    batch_info <- as.data.frame(batch_info, stringsAsFactors = FALSE)
  }
  if (!is.data.frame(batch_info)) {
    stop("batch_info must be a data.frame with one row per batch.")
  }
  if ("batch" %in% names(batch_info)) {
    key <- as.character(batch_info$batch)
    batch_info$batch <- NULL
  } else if (.row_names_info(batch_info) > 0) {
    key <- rownames(batch_info)
  } else {
    key <- NULL
  }
  if (!is.null(key)) {
    if (anyDuplicated(key)) {
      stop("batch_info names a batch more than once.")
    }
    idx <- match(batch_labels, key)
    if (anyNA(idx)) {
      stop(
        "batch_info has no row for batch(es) ",
        paste(batch_labels[is.na(idx)], collapse = ", "), "."
      )
    }
    batch_info <- batch_info[idx, , drop = FALSE]
  } else if (nrow(batch_info) != B) {
    stop(
      "batch_info must have one row per batch (", B, "), in the order of ",
      "sort(unique(batch_vec)), or a `batch` column or row names naming the batches."
    )
  }
  if (ncol(batch_info) == 0) {
    stop("batch_info has no covariates.")
  }
  batch_info
}

# Build the specification (how each covariate is coded) from the fitted
# batches. Covariates that cannot inform the prior (one level, or no spread)
# are dropped with a warning.
.batchInfoSpec <- function(batch_info) {
  vars <- list()
  for (name in names(batch_info)) {
    x <- batch_info[[name]]
    if (anyNA(x)) {
      stop("batch_info covariate `", name, "` has missing values.")
    }
    if (is.numeric(x)) {
      s <- stats::sd(x)
      if (!is.finite(s) || s == 0) {
        warning("batch_info covariate `", name, "` is constant across batches and is dropped.")
        next
      }
      vars[[name]] <- list(name = name, type = "numeric", mean = mean(x), sd = s)
    } else {
      x <- factor(x)
      x <- droplevels(x)
      if (nlevels(x) < 2) {
        warning("batch_info covariate `", name, "` has one level across batches and is dropped.")
        next
      }
      onehot <- outer(as.integer(x), seq_len(nlevels(x)), "==") * 1
      vars[[name]] <- list(
        name = name, type = "factor", levels = levels(x),
        centre = colMeans(onehot)
      )
    }
  }
  if (length(vars) == 0) {
    stop("No usable covariates in batch_info.")
  }
  vars
}

# Design rows for `batch_info` (rows already in the wanted order) under
# `spec`. Unseen factor levels give an all-zero one-hot row before centring;
# they are reported in attr(, "new_levels") (a named logical, one entry per
# covariate, per row as a matrix) so that a new level's own effect can be
# drawn from its prior (see .batchInfoShiftCentres()).
.batchInfoDesign <- function(batch_info, spec) {
  n <- nrow(batch_info)
  cols <- list()
  group <- integer(0)
  col_names <- character(0)
  new_levels <- matrix(FALSE, n, length(spec), dimnames = list(NULL, names(spec)))
  for (g in seq_along(spec)) {
    v <- spec[[g]]
    if (!v$name %in% names(batch_info)) {
      stop("batch_info is missing covariate `", v$name, "`.")
    }
    x <- batch_info[[v$name]]
    if (anyNA(x)) {
      stop("batch_info covariate `", v$name, "` has missing values.")
    }
    if (v$type == "numeric") {
      if (!is.numeric(x)) {
        stop("batch_info covariate `", v$name, "` was numeric when the model was fitted.")
      }
      cols[[length(cols) + 1]] <- matrix((x - v$mean) / v$sd, ncol = 1)
      col_names <- c(col_names, v$name)
      group <- c(group, g)
    } else {
      x <- as.character(x)
      onehot <- outer(x, v$levels, "==") * 1
      new_levels[, g] <- rowSums(onehot) == 0
      cols[[length(cols) + 1]] <- sweep(onehot, 2, v$centre)
      col_names <- c(col_names, paste0(v$name, v$levels))
      group <- c(group, rep(g, length(v$levels)))
    }
  }
  Z <- do.call(cbind, cols)
  colnames(Z) <- col_names
  attr(Z, "group") <- group
  attr(Z, "new_levels") <- new_levels
  Z
}

# Validate and code `batch_info` for the sampler. Returns NULL when there is
# nothing to use.
.prepareBatchInfo <- function(batch_info, batch_vec, B) {
  if (is.null(batch_info)) {
    return(NULL)
  }
  if (B < 2) {
    stop("batch_info needs at least two batches.")
  }
  batch_labels <- .batchLabels(batch_vec)
  batch_info <- .alignBatchInfo(batch_info, batch_labels)
  spec <- .batchInfoSpec(batch_info)
  Z <- .batchInfoDesign(batch_info, spec)
  group <- attr(Z, "group")
  attr(Z, "group") <- NULL
  attr(Z, "new_levels") <- NULL
  rownames(Z) <- batch_labels
  rownames(batch_info) <- batch_labels
  list(
    Z = Z, group = group, spec = spec, covariates = names(spec),
    batch_labels = batch_labels, data = batch_info
  )
}

# Prior centre of a new batch's shift for each retained draw, given its
# covariates: Z_new alpha, plus, for a factor level the model has not seen,
# a fresh draw of that level's effect from N(0, delta_2 tau_g^2) at the
# draw's tau_g (composition sampling, as for any new random-effect level;
# Gelman & Hill, 2007, sec. 12.8).
.batchInfoShiftCentres <- function(processed_chain, new_batch_info, delta_2) {
  spec <- processed_chain$batch_info_spec
  if (is.matrix(new_batch_info)) {
    new_batch_info <- as.data.frame(new_batch_info, stringsAsFactors = FALSE)
  }
  if (!is.data.frame(new_batch_info) || nrow(new_batch_info) != 1) {
    stop("new_batch_info must be a data.frame with one row: the new batch's covariates.")
  }
  z <- .batchInfoDesign(new_batch_info, spec)
  new_levels <- attr(z, "new_levels")[1, ]
  group <- attr(z, "group")
  coef <- processed_chain$batch_info_coef # P x J x n
  scale <- matrix(processed_chain$batch_info_scale, nrow = length(spec)) # G x n
  P <- dim(coef)[1]
  n <- dim(coef)[3]
  centres <- matrix(0, P, n)
  for (t in seq_len(n)) {
    centres[, t] <- matrix(coef[, , t], nrow = P) %*% as.numeric(z)
    for (g in which(new_levels)) {
      # The unseen level's one-hot entry is 1 and its centring term 0 (it
      # never occurred among the fitted batches).
      centres[, t] <- centres[, t] + stats::rnorm(P, 0, sqrt(delta_2) * scale[g, t])
    }
  }
  if (any(new_levels)) {
    message(
      "new_batch_info has unseen level(s) for: ",
      paste(names(new_levels)[new_levels], collapse = ", "),
      "; their effects are drawn from the fitted prior."
    )
  }
  centres
}

# Validate a class hierarchy (K_max x J membership matrix) and put its rows
# in component order. Component k is the k-th sorted initial label (as in
# batchSemiSupervisedMixtureModel()); rows are matched by row name when the
# row names are exactly those labels, otherwise taken in that order.
.prepareClassHierarchy <- function(class_hierarchy, K_max, label_levels, labels0, fixed) {
  if (is.null(class_hierarchy)) {
    return(NULL)
  }
  A <- class_hierarchy
  if (is.data.frame(A)) A <- as.matrix(A)
  if (is.vector(A) && is.numeric(A)) A <- matrix(A, ncol = 1)
  if (!is.matrix(A) || !is.numeric(A) || anyNA(A) || !all(A %in% c(0, 1))) {
    stop("class_hierarchy must be a 0/1 matrix with one row per class and one column per internal node.")
  }
  rn <- rownames(A)
  if (!is.null(rn) && length(label_levels) == K_max && setequal(rn, label_levels)) {
    A <- A[match(label_levels, rn), , drop = FALSE]
  } else if (nrow(A) != K_max) {
    stop("class_hierarchy must have one row per class (K_max = ", K_max, ").")
  } else if (!is.null(rn) && !identical(rn, label_levels)) {
    warning(
      "class_hierarchy row names do not match the class labels (",
      paste(label_levels, collapse = ", "), "); rows are taken in order, ",
      "as components 1 to K_max."
    )
  }
  if (is.null(colnames(A))) {
    colnames(A) <- paste0("node", seq_len(ncol(A)))
  }
  empty <- colSums(A) == 0
  if (any(empty)) {
    warning("class_hierarchy node(s) with no classes dropped: ", paste(colnames(A)[empty], collapse = ", "))
    A <- A[, !empty, drop = FALSE]
  }
  if (ncol(A) == 0) {
    stop("class_hierarchy has no node with any class under it.")
  }
  single <- colSums(A) == 1
  if (any(single)) {
    warning(
      "class_hierarchy node(s) with a single class: ", paste(colnames(A)[single], collapse = ", "),
      ". A one-class node cannot be told apart from that class's own deviation, ",
      "so only its prior separates them."
    )
  }
  if (anyDuplicated(t(A))) {
    warning("class_hierarchy has nodes with identical membership; their effects are not separately identified.")
  }
  # A tree over components is only meaningful when the components are pinned
  # to known classes: an unlabelled component can swap identity with
  # another, and its place in the hierarchy would swap with it.
  has_parent <- which(rowSums(A) > 0)
  anchored <- vapply(has_parent, function(k) any(fixed == 1 & labels0 == k - 1), logical(1))
  if (!all(anchored)) {
    stop(
      "Every class under a class_hierarchy node needs labelled items (fixed = 1); ",
      "class(es) ", paste(has_parent[!anchored], collapse = ", "), " have none."
    )
  }
  if (is.null(rownames(A))) {
    rownames(A) <- if (length(label_levels) == K_max) label_levels else NULL
  }
  storage.mode(A) <- "double"
  A
}
