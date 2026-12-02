# Validate the output of generate-model-fixtures.py.
library(rsemverse)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, dir.exists(args[[1L]]))
d <- args[[1L]]
manifest <- rsem_manifest(d)
model <- rsem_model_qc(d, manifest)
error <- rsem_model_error_profile(d, manifest)
mapping <- rsem_mapping_qc(d, manifest)
alignment <- rsem_alignment_profile(d, manifest)
noise <- rsem_noise_qc(d, manifest)
check <- rsem_qc_summary(d, manifest)

stopifnot(identical(as.integer(model$sample_summary$model_type), 0:3),
          identical(as.integer(mapping$read_type), 0:3),
          all(check$files_agree),
          all(noise$n_components == 3),
          length(unique(alignment$sample_id)) == 4L,
          all(error$error_probability >= 0 & error$error_probability <= 1, na.rm = TRUE),
          all(error$axis == ifelse(error$model_type %in% c(1, 3), "quality_score", "read_position")),
          all(vapply(split(error$error_probability, error$model_type), function(p) any(is.finite(p)), logical(1))))
print(aggregate(index ~ model_type + axis, error, max))
