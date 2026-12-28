# Metadata tables

Place one or more semicolon-delimited CSV files here. Each file represents one class and must contain the configured image-ID and population columns. The generic defaults are `image_id` and `population`; update `config/analysis_config.yml` when your source uses different names.

Recommended fields are `image_id`, `population`, `group_id`, `age`, `length`, `weight`, `sex`, `maturity`, and `year`. Metadata CSV files are ignored by Git.
