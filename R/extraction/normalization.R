# Project authors: Omar Ben Cherif and Khalid Oussar

# -----------------------------------------------------------------------------
# Contour normalization and morphometric descriptors
# -----------------------------------------------------------------------------
rotation_matrix <- function(angle_radians) {
  matrix(
    c(cos(angle_radians), -sin(angle_radians),
      sin(angle_radians),  cos(angle_radians)),
    nrow = 2, byrow = TRUE
  )
}

normalize_contour <- function(contour, n = 256L, alignment_mode = "original_image",
                              orientation = "vertical", otolith_side = "left",
                              reflection = "none", sign_convention = "source_image_pc1",
                              sign_tie_tolerance = 1e-8) {
  alignment_mode <- match.arg(alignment_mode, c("original_image", "pca_vertical", "pca_horizontal"))
  orientation <- match.arg(orientation, c("vertical", "horizontal"))
  otolith_side <- match.arg(otolith_side, c("left", "right", "unspecified"))
  reflection <- match.arg(reflection, c("none", "mirror_x", "mirror_y"))
  sign_convention <- match.arg(sign_convention, c("source_image_pc1", "longer_positive_major_axis"))
  xy <- resample_closed(contour, n)
  centre <- colMeans(xy)
  centered <- sweep(xy, 2, centre, "-")
  pc <- prcomp(centered, center = FALSE, scale. = FALSE)
  vector <- pc$rotation[, 1]
  axis_ratio <- if (length(pc$sdev) >= 2L) pc$sdev[1] / max(pc$sdev[2], 1e-8) else Inf

  # `original_image` exactly reproduces the coordinate convention of the
  # user's original script: keep x and y directions from EBImage::ocontour,
  # then only centre and scale. This preserves the apparent left-otolith side.
  pc1_sign_canonicalized <- FALSE
  orientation_flip_applied <- FALSE
  if (identical(alignment_mode, "original_image")) {
    aligned <- centered
    pca_rotation <- 0
    orientation_rotation <- 0
    effective_orientation <- "original_image"
    sign_rule <- "none_image_orientation_preserved"
  } else {
    requested_orientation <- if (identical(alignment_mode, "pca_vertical")) "vertical" else "horizontal"
    source_axis_component <- if (abs(vector[2]) > sign_tie_tolerance) vector[2] else vector[1]
    if (identical(sign_convention, "source_image_pc1") && source_axis_component < 0) {
      vector <- -vector
      pc1_sign_canonicalized <- TRUE
    }
    major_axis_angle <- atan2(vector[2], vector[1])
    pca_rotation <- major_axis_angle
    orientation_rotation <- if (identical(requested_orientation, "vertical")) -pi / 2 else 0
    aligned <- centered %*% rotation_matrix(pca_rotation) %*% rotation_matrix(orientation_rotation)
    effective_orientation <- requested_orientation
    if (identical(sign_convention, "longer_positive_major_axis")) {
      major_column <- if (identical(requested_orientation, "vertical")) 2L else 1L
      positive_extent <- max(aligned[, major_column])
      negative_extent <- -min(aligned[, major_column])
      extent_tolerance <- sign_tie_tolerance * max(1, positive_extent, negative_extent)
      if (positive_extent < negative_extent - extent_tolerance) {
        aligned <- -aligned
        orientation_flip_applied <- TRUE
      }
      sign_rule <- "longer_positive_major_axis"
    } else {
      sign_rule <- "source_image_positive_pc1"
    }
  }

  scale_value <- sqrt(mean(rowSums(aligned^2)))
  aligned <- aligned / max(scale_value, 1e-8)

  # Reflection is opt-in and recorded. The left-otolith default is `none`.
  reflection_applied <- !identical(reflection, "none")
  if (identical(reflection, "mirror_x")) aligned[, 1] <- -aligned[, 1]
  if (identical(reflection, "mirror_y")) aligned[, 2] <- -aligned[, 2]
  transform_determinant <- if (reflection_applied) -1 else 1

  # Standardizing coordinate sequence changes neither point positions nor side.
  winding_reversed <- signed_area(aligned) < 0
  if (winding_reversed) aligned <- aligned[nrow(aligned):1, , drop = FALSE]
  colnames(aligned) <- c("x", "y")
  total_rotation <- pca_rotation + orientation_rotation + if (orientation_flip_applied) pi else 0
  total_rotation_deg <- atan2(sin(total_rotation), cos(total_rotation)) * 180 / pi
  list(
    contour = aligned,
    centroid_x = centre[1],
    centroid_y = centre[2],
    rotation_deg = total_rotation_deg,
    pca_alignment_rotation_deg = pca_rotation * 180 / pi,
    orientation_rotation_deg = orientation_rotation * 180 / pi,
    orientation = effective_orientation,
    alignment_mode = alignment_mode,
    display_y_inverted = TRUE,
    otolith_side = otolith_side,
    reflection_mode = reflection,
    reflection_applied = reflection_applied,
    transform_determinant = transform_determinant,
    pc1_sign_canonicalized = pc1_sign_canonicalized,
    orientation_flip_applied = orientation_flip_applied,
    orientation_sign_rule = sign_rule,
    contour_winding_reversed = winding_reversed,
    scale = scale_value,
    pca_axis_ratio = axis_ratio
  )
}

morphometrics <- function(mask, contour) {
  points <- which(mask, arr.ind = TRUE)
  x <- points[, 2]
  y <- points[, 1]
  closed <- rbind(contour, contour[1, , drop = FALSE])
  perimeter <- sum(sqrt(rowSums(diff(closed)^2)))
  hull_index <- chull(x, y)
  hull <- rbind(cbind(x[hull_index], y[hull_index]), cbind(x[hull_index[1]], y[hull_index[1]]))
  hull_area <- abs(sum(hull[-nrow(hull), 1] * hull[-1, 2] - hull[-1, 1] * hull[-nrow(hull), 2])) / 2
  data.frame(
    area_px = nrow(points),
    perimeter_px = perimeter,
    width_px = diff(range(x)) + 1,
    height_px = diff(range(y)) + 1,
    aspect_ratio = (diff(range(x)) + 1) / max(diff(range(y)) + 1, 1),
    circularity = 4 * pi * nrow(points) / max(perimeter^2, 1),
    solidity = nrow(points) / max(hull_area, 1),
    stringsAsFactors = FALSE
  )
}
