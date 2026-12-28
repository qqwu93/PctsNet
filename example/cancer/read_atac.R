# Read the filtered breast cancer ATAC matrix for the Figure 4 plots.
read_atac <- function(path) {
  if (file.exists(path)) return(readRDS(path))

  # The four files in data/cancer are consecutive bytes of the original RDS.
  parts <- sprintf("%s.%03d", path, 1:4)
  missing <- parts[!file.exists(parts)]
  if (length(missing)) stop("Missing ATAC file parts: ", paste(missing, collapse = ", "))
  tmp <- tempfile(fileext = ".RDS")
  on.exit(unlink(tmp), add = TRUE)
  if (!file.create(tmp)) stop("Cannot create a temporary file for the ATAC matrix.")
  for (part in parts) {
    if (!file.append(tmp, part)) stop("Cannot append ", part)
  }
  expected <- "fb0637bf3fcaff5e42351b0740c4bd60027b98f72016df7667cae31752523447"
  if (digest::digest(tmp, algo = "sha256", file = TRUE) != expected) {
    stop("ATAC matrix checksum mismatch. Check the four files in data/cancer.")
  }
  readRDS(tmp)
}
