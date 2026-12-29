# Project authors: Omar Ben Cherif and Khalid Oussar

# -----------------------------------------------------------------------------
# User configuration
# -----------------------------------------------------------------------------
CONFIG <- list(
  pipeline_version = "v4.2.2_parallel_feature_preserving_contour",
  extensions = "\\.(jpg|jpeg|png|tif|tiff)$",

  # Biological/acquisition assumption for the reviewed SEANOE images.
  polarity = "bright",
  roi_margin = 0.01,
  min_area_fraction = 0.001,
  max_area_fraction = 0.45,
  reject_roi_edge_touch = TRUE,

  # Fast global stage. q70 supplies a conservative high-intensity core. The
  # other masks test whether a larger, connected outer rim remains plausible.
  fast_threshold_methods = c("otsu", "q50", "q60", "q70"),
  core_threshold_method = "q70",

  # Local adaptive stage is conditional: it runs only when the global stage is
  # absent or uncertain. EBImage::thresh is used instead of repeated gblur
  # candidates because it is the package's dedicated fast local threshold.
  use_local_fallback = TRUE,
  local_window = 35L,
  local_offsets = c(-0.01, 0.00, 0.01),
  fallback_confidence = 0.78,

  # A local fallback is a processing path, not automatically a contour defect.
  # Retain TRUE only when deliberately collecting an over-inclusive manual-QC set.
  local_fallback_requires_review = FALSE,
  candidate_consensus_score_window = 0.03,
  candidate_consensus_min_iou = 0.88,

  # Left-otolith orientation convention. The original script preserved image
  # coordinates and plotted (x, -y). Retain that convention by default: the
  # normalized CSV is centred/scaled but is NOT rotated or mirrored; its preview
  # uses x, -y only as a Cartesian display convention. PCA alignment remains an
  # explicit optional mode for analyses that need rotational standardization.
  otolith_side = "left",                         # left | right | unspecified
  normalization_alignment_mode = "original_image", # original_image | pca_vertical | pca_horizontal
  normalize_orientation = "vertical",             # retained for PCA-aligned modes only
  normalization_reflection = "none",              # none | mirror_x | mirror_y
  orientation_sign_convention = "source_image_pc1", # retained for PCA-aligned modes only
  orientation_sign_tie_tolerance = 1e-8,

  # Conservative post-selection repair. The operation is not applied unless it
  # improves topology/roughness and preserves area within the stated tolerance.
  enable_mask_repair = TRUE,
  repair_min_area_px = 1800L,
  repair_radius_large = 1L,
  max_repair_area_change = 0.035,

  # Optional targeted fallback for a candidate that is strongly suspected of
  # being merged with adjacent material. Keep FALSE until checked against an
  # independently labelled validation subset.
  use_watershed_fallback = FALSE,
  watershed_tolerance = 1,
  watershed_ext = 1,

  # Dominant-object evidence gate. A blurred grayscale support mask estimates the
  # physical bright otolith body independently of each candidate threshold. This
  # prevents detached rectangular background components and small inner regions
  # from winning merely because they are compact or high-contrast.
  use_object_support_gate = TRUE,
  object_support_blur_sigma = 6,
  object_support_threshold_method = "otsu",
  object_support_min_area_fraction = 0.01,
  object_support_max_area_fraction = 0.70,
  min_candidate_support_overlap = 0.35,
  min_support_containment = 0.35,
  min_support_iou = 0.20,
  object_support_review_distance_fraction = 0.18,

  # Contour and QC settings.
  n_resampled = 256L,
  topology_points = 128L,
  min_contour_points = 40L,
  max_jump_ratio = 6.0,
  max_perimeter_hull_ratio = 2.00,
  max_radial_spike = 0.16,
  max_radial_spike_fraction = 0.08,
  min_contour_area_fraction = 0.0005,
  near_circular_axis_ratio = 1.08,
  review_confidence = 0.75,
  small_object_area_px = 4500L,
  small_object_smoothing_iterations = 1L,
  max_smoothing_area_change = 0.030,

  # Feature-preserving contour regularization. The smoother acts on a
  # perimeter-resampled contour, not on the binary image. Smoothing is reduced
  # where curvature remains prominent at a coarser scale, which preserves
  # persistent biological notches/lobes while removing one-pixel stair steps and
  # isolated angular spikes. A contour is accepted only when topology and area
  # remain within the existing conservative limits.
  enable_feature_preserving_smoothing = TRUE,
  feature_smoothing_apply_to_all = TRUE,
  feature_smoothing_iterations = 2L,
  feature_smoothing_base_alpha = 0.42,
  feature_smoothing_scale = 7L,
  feature_preserve_quantile = 0.78,
  feature_preserve_strength = 0.90,
  feature_max_displacement_fraction = 0.018,
  feature_min_landmark_retention = 0.70,
  feature_smoothing_requires_improvement = TRUE,
  preserve_nonconvex_details = TRUE,
  fill_internal_holes_only = TRUE,

  # Output controls. review_only greatly reduces PNG/mask I/O for clean images
  # without changing segmentation or contour coordinates.
  save_previews = "review_only",       # all | review_only | none
  save_normalized_previews = "all",    # all | review_only | none; dedicated vertical contour figures
  save_masks = "review_only",          # all | review_only | none
  save_candidate_tables = TRUE,
  save_raw_contours = TRUE,
  compute_efd = TRUE,
  efd_harmonics = 20L,

  # Parallelism is applied across images with separate R sessions, so it works
  # in RStudio and on Windows, Linux, and macOS. Eight workers are supported;
  # choose a lower value if RAM becomes limiting during a representative batch.
  # Shared project default; may be overridden by OTOLITH_WORKERS.
  workers = suppressWarnings(as.integer(Sys.getenv("OTOLITH_WORKERS", "8"))),
  future_scheduling = 2L
)
