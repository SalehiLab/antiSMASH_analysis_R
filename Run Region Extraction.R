# Run from the root of the repository:
# Rscript "Run Region Extraction.R" "/path/to/antiSMASH-results"

source("Io read.R")
source("Extract Features.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !dir.exists(args[1L])) {
  stop('Usage: Rscript "Run Region Extraction.R" "/path/to/antiSMASH-results"',
       call. = FALSE)
}
results_dir <- args[1L]
gbk_files <- list.files(results_dir, pattern = "^merged.*\\.gbk$",
                        recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
if (!length(gbk_files)) {
  stop("No merged*.gbk files found in ", results_dir, call. = FALSE)
}

output <- file.path(results_dir, "region-output", "3_results_region_total_24.csv")
if (file.exists(output)) {
  stop("Output already exists: ", output, call. = FALSE)
}

region_tables <- lapply(gbk_files, function(gbk_file) {
  records <- readGBFF(gbk_file)
  records <- records[names(records) != "0"]
  if (!length(records)) {
    stop("No GenBank records found in ", gbk_file, call. = FALSE)
  }

  do.call(rbind, lapply(records, function(record) {
    id_line <- grep("^VERSION[[:space:]]+", record, value = TRUE)
    if (!length(id_line)) {
      id_line <- grep("^ACCESSION[[:space:]]+", record, value = TRUE)
    }
    if (!length(id_line)) {
      stop("Missing VERSION or ACCESSION in ", gbk_file, call. = FALSE)
    }
    refseq <- strsplit(trimws(id_line[1L]), "[[:space:]]+")[[1L]][2L]

    explanation <- NA_character_
    definition <- grep("^DEFINITION[[:space:]]+", record)
    if (length(definition)) {
      header <- record[seq.int(definition[1L], length(record))]
      fields <- grep("^[^[:space:]]", header)
      end <- if (length(fields) >= 2L) fields[2L] - 1L else length(header)
      text <- paste(trimws(header[seq_len(end)]), collapse = " ")
      explanation <- sub("^DEFINITION[[:space:]]+", "", text)
    }

    extract_region_data(record, refseq, explanation)
  }))
})

dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, region_tables), output, row.names = FALSE)
message("Wrote ", output)
