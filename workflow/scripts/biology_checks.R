# Shared biology helpers for repeat DGE/detection reports

POLYA_CLASSES <- c("LINE", "SINE", "LTR", "Retroposon")

polya_label <- function(class_ids) {
  out <- ifelse(is.na(class_ids), "unknown",
                ifelse(class_ids %in% POLYA_CLASSES, "polyA-competent",
                       "not polyA-competent"))
  factor(out, levels = c("polyA-competent", "not polyA-competent", "unknown"))
}

family_age_label <- function(age_strings) {
  out <- ifelse(is.na(age_strings) | age_strings == "", "unknown", age_strings)
  factor(out, levels = c("young", "medium", "old", "unknown"))
}

strand_vs_gene_label <- function(strand_strings) {
  out <- ifelse(is.na(strand_strings) | strand_strings == "",
                "unknown", strand_strings)
  factor(out, levels = c("sense", "antisense", "both", "intergenic", "unknown"))
}

# Bins a per-subfamily fraction of loci with a downstream A-run >= the
a_run_label <- function(fractions,
                        class_ids = NULL,
                        low_max = 0.1,
                        high_min = 0.5,
                        exclude_classes = c("Simple_repeat",
                                            "Low_complexity",
                                            "Satellite")) {
  out <- ifelse(is.na(fractions), "unknown",
                ifelse(fractions <= low_max, "low",
                       ifelse(fractions >= high_min, "high", "medium")))
  if (!is.null(class_ids)) {
    drop <- !is.na(class_ids) & class_ids %in% exclude_classes
    out[drop] <- NA_character_
  }
  factor(out, levels = c("low", "medium", "high", "unknown"))
}

load_biology_annotation <- function(path) {
  # Per-gene_id annotation TSV with columns:
  if (is.null(path) || !file.exists(path)) return(NULL)
  readr::read_tsv(path, show_col_types = FALSE)
}

# Joins a DE top-table with the biology annotation by repeat identifier
annotate_biology <- function(tt, biology_annotation, key = "gene_id") {
  if (is.null(biology_annotation)) {
    tt$class_id <- NA_character_
    tt$family_age <- NA_character_
    tt$median_millidiv <- NA_real_
    tt$strand_vs_gene <- NA_character_
    tt$frac_downstream_a_run <- NA_real_
    return(tt)
  }
  ids <- rownames(tt)
  idx <- match(ids, biology_annotation[[key]])
  tt$class_id              <- biology_annotation$class_id[idx]
  tt$family_age            <- biology_annotation$family_age[idx]
  tt$median_millidiv       <- biology_annotation$median_millidiv[idx]
  tt$strand_vs_gene        <- biology_annotation$strand_vs_gene[idx]
  tt$frac_downstream_a_run <- biology_annotation$frac_downstream_a_run[idx]
  tt
}
