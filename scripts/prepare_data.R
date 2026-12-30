# Makes the tables of data/processed/ from the files of data/raw/, with the settings of configs/data.yaml.
# Run from the project root; running it again gives the same files:
#   Rscript scripts/prepare_data.R
pkgload::load_all(quiet = TRUE)

folder <- read_settings("paths")$processed_dir
prepared <- prepare_data(read_settings("data"))
write_data(prepared, folder)

info <- prepared$info
for (name in names(info$rows)) {
  cat(sprintf("%s.csv: %d communities, rate 0 in %d, rate 1 in %d\n", name, info$rows[[name]],
              info$zeros[[name]], info$ones[[name]]))
}
for (name in names(info$predictor_sets)) {
  cat(sprintf("predictors %s: %s\n", name, paste(info$predictor_sets[[name]], collapse = ", ")))
}
