# Build RDS copies of every XPT dataset in the repository.
#
# For each folder named `xpt`, writes a sibling folder named `rds` with one
# .rds file per dataset, read with haven::read_xpt(). Each file holds a tibble
# with the same values as the XPT file. Variable labels are kept in the
# "label" attribute of each column and the dataset label in the "label"
# attribute of the tibble, as haven returns them. Date and datetime
# variables become Date and POSIXct.
#
# Usage (from the repository root):
#   install.packages("haven")
#   Rscript tools/convert_rds.R

xpt_dirs <- list.dirs(".", recursive = TRUE)
xpt_dirs <- xpt_dirs[basename(xpt_dirs) == "xpt" & !grepl("/\\.git", xpt_dirs)]

n <- 0
for (d in sort(xpt_dirs)) {
  out_dir <- file.path(dirname(d), "rds")
  dir.create(out_dir, showWarnings = FALSE)
  for (f in sort(list.files(d, pattern = "\\.xpt$", full.names = TRUE))) {
    ds <- haven::read_xpt(f)
    saveRDS(ds, file.path(out_dir, sub("\\.xpt$", ".rds", basename(f))), version = 3)
    n <- n + 1
  }
}
cat("Wrote", n, "RDS files\n")
