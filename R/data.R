# Raw files of data/raw/ -> the tables of the US and of California, and a record of what was done.
# scripts/prepare_data.R writes them to data/processed/; load_data() reads them back.
#
#   prepared <- prepare_data(read_settings("data"))         # list(us, california, info)
#   write_data(prepared, read_settings("paths")$processed_dir)
#   california <- load_data("california")                    # stops if settings or raw files have changed
#   clamp_rate(california$rate, eps = 1e-6)                  # inside (0, 1), for the beta models
#
# The tables hold the rates as published, with real zeros and ones.

# the files of data/raw/ that are read, the record next to the tables, and how to make both anew
RAW_FILES <- c("cal_cities_lat_long.csv", "communities.data", "communities.names",
               "coordinate_corrections.csv")
RECORD_FILE <- "preparation_info.json"
PREPARE_COMMAND <- "Rscript scripts/prepare_data.R"

#' Move rates closer than `eps` to 0 or 1 to that distance inside (0, 1), as the beta models need them.
clamp_rate <- function(rate, eps = 1e-6) pmin(pmax(rate, eps), 1 - eps)

# "SouthPasadenacity" of the raw file -> "South Pasadena city". The type of place stays: some communities of
# one state differ only in it.
community_names <- function(raw) {
  name <- sub("(city|town|township|village|borough|division|district)$", " \\1", raw)
  name <- gsub("([a-z])([A-Z])", "\\1 \\2", name)
  gsub("\\bMc ", "Mc", name)
}

# communities.data, with the column names that communities.names declares
read_communities <- function(raw_dir) {
  declared <- grep("^@attribute ", readLines(file.path(raw_dir, "communities.names")), value = TRUE)
  read.csv(file.path(raw_dir, "communities.data"), header = FALSE, na.strings = "?",
           col.names = vapply(strsplit(declared, " "), `[`, "", 2))
}

# Target, state, name and the predictors without missing values, in the order of the raw file
us_table <- function(raw) {
  others <- c("state", "county", "community", "communityname", "fold", "ViolentCrimesPerPop")
  predictors <- setdiff(names(raw), others)
  predictors <- predictors[!vapply(raw[predictors], anyNA, logical(1))]
  data.frame(rate = raw$ViolentCrimesPerPop, state = raw$state,
             community = community_names(raw$communityname), raw[predictors])
}

# A name in the form that communities.data and the coordinate file share: letters only, no type of place
place_key <- function(name) {
  name <- sub(" (city|town|township|village|borough|division|district)$", "", name)
  name <- sub("-Morongo Valle$", "", name)
  tolower(gsub("[^A-Za-z]", "", gsub("\u00f1", "n", name)))
}

read_corrections <- function(raw_dir) {
  read.csv(file.path(raw_dir, "coordinate_corrections.csv"), encoding = "UTF-8")
}

# The positions of Californian communities, in the order of `community`: `latitude` and `longitude` with all
# corrections, and the `_original` ones of the report, which are those of the coordinate file with only its
# gaps filled.
community_positions <- function(raw_dir, community) {
  file <- read.csv(file.path(raw_dir, "cal_cities_lat_long.csv"), encoding = "UTF-8")
  corrections <- read_corrections(raw_dir)
  unknown <- setdiff(corrections$community, community)
  if (length(unknown) > 0) {
    stop("coordinate_corrections.csv names no Californian community: ", paste(unknown, collapse = ", "))
  }
  key <- place_key(community)
  key[key == "grovercity"] <- "groverbeach"   # the coordinate file has the newer name
  in_file <- match(key, place_key(file$Name))
  listed <- match(community, corrections$community)

  original <- function(column) {
    ifelse(is.na(in_file), corrections[[tolower(column)]][listed], file[[column]][in_file])
  }
  corrected <- function(column) {
    ifelse(is.na(listed), original(column), corrections[[tolower(column)]][listed])
  }
  positions <- data.frame(latitude = corrected("Latitude"), longitude = corrected("Longitude"),
                          latitude_original = original("Latitude"),
                          longitude_original = original("Longitude"))
  without <- community[!complete.cases(positions)]
  if (length(without) > 0) stop("no position for ", paste(without, collapse = ", "))
  positions
}

# The Californian rows of the US table with their positions: in degrees, in units of 100 km from the origin of
# the settings, and as the report scaled them, each axis of the original positions to [0, 1]
california_table <- function(us, raw_dir, settings) {
  table <- us[us$state == settings$california_code, ]
  rownames(table) <- NULL
  positions <- community_positions(raw_dir, table$community)
  km_per_degree_east <- 111.32 * cos(settings$origin_latitude * pi / 180)
  # The report's models read these axes from a table with 15 digits. Further digits have no meaning, but mgcv
  # makes other spline columns from them.
  to_unit_interval <- function(x) as.numeric(sprintf("%.15g", (x - min(x)) / (max(x) - min(x))))
  data.frame(table, latitude = positions$latitude, longitude = positions$longitude,
             east = (positions$longitude - settings$origin_longitude) * km_per_degree_east / 100,
             north = (positions$latitude - settings$origin_latitude) * 110.57 / 100,
             latitude_original_scaled = to_unit_interval(positions$latitude_original),
             longitude_original_scaled = to_unit_interval(positions$longitude_original))
}

raw_md5 <- function(raw_dir) {
  as.list(setNames(unname(tools::md5sum(file.path(raw_dir, RAW_FILES))), RAW_FILES))
}

#' Raw files -> list(us, california, info). `settings` is the section data; info records them, the MD5 sums of
#' the raw files, counts and the predictor sets. It holds no date, time or folder.
prepare_data <- function(settings, raw_dir = read_settings("paths")$raw_dir) {
  us <- us_table(read_communities(raw_dir))
  california <- california_table(us, raw_dir, settings)
  both <- function(count) list(us = count(us), california = count(california))
  sets <- c(five = "five", ten = "ten", filtered = "filtered")
  info <- list(settings = unclass(settings)[names(settings)],
               raw_md5 = raw_md5(raw_dir),
               rows = both(nrow),
               zeros = both(function(table) sum(table$rate == 0)),
               ones = both(function(table) sum(table$rate == 1)),
               states = length(unique(us$state)),
               corrected_coordinates = read_corrections(raw_dir)$community,
               predictor_sets = lapply(sets, function(set) {
                 predictor_set(us, set, cutoff = settings$correlation_cutoff)
               }))
  list(us = us, california = california, info = info)
}

# Calls write(file) with `path` opened as a binary file. Opened as text, as write.csv does by itself, a line
# would end in \r\n on Windows, whatever `eol` says, and the same tables would have other MD5 sums there.
with_file <- function(path, write) {
  file <- file(path, "wb")
  on.exit(close(file))
  write(file)
}

# write.csv keeps 15 digits, which not every number survives: those get 17
write_table <- function(table, path) {
  real <- vapply(table, is.double, logical(1))
  table[real] <- lapply(table[real], function(x) {
    text <- sprintf("%.15g", x)
    known <- which(!is.na(x))
    changed <- known[as.numeric(text[known]) != x[known]]
    text[changed] <- sprintf("%.17g", x[changed])
    text
  })
  with_file(path, function(file) {
    write.csv(table, file, row.names = FALSE, quote = which(names(table) %in% c("community", "left_out")))
  })
}

# A list as a JSON file with 15 digits; a missing number becomes null
write_record <- function(record, path) {
  force(record)   # if it cannot be made, there must be no empty file either
  with_file(path, function(file) {
    jsonlite::write_json(record, file, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
  })
}

#' Write what prepare_data() returned: us.csv, california.csv and preparation_info.json.
write_data <- function(prepared, processed_dir) {
  dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
  for (name in c("us", "california")) {
    write_table(prepared[[name]], file.path(processed_dir, paste0(name, ".csv")))
  }
  write_record(prepared$info, file.path(processed_dir, RECORD_FILE))
}

# What differs between the record of a preparation and configs/data.yaml and the raw files of today
differences_since <- function(info, raw_dir) {
  now <- read_settings("data")
  keys <- union(names(now), names(info$settings))
  keys <- keys[!vapply(keys, function(key) isTRUE(all.equal(now[[key]], info$settings[[key]])), logical(1))]
  md5 <- raw_md5(raw_dir)
  files <- RAW_FILES[!vapply(RAW_FILES, function(f) identical(md5[[f]], info$raw_md5[[f]]), logical(1))]
  c(vapply(keys, function(key) {
    paste0("setting ", key, " is ", format(now[[key]]), " in configs/data.yaml and was ",
           format(info$settings[[key]]))
  }, ""),
  if (length(files) > 0) paste("changed raw files:", paste(files, collapse = ", ")))
}

#' The prepared table "us" or "california". Stops if it was made from other settings or raw files.
load_data <- function(data, processed_dir = read_settings("paths")$processed_dir,
                      raw_dir = read_settings("paths")$raw_dir) {
  data <- match.arg(data, c("us", "california"))
  record <- file.path(processed_dir, RECORD_FILE)
  if (!file.exists(record)) stop("no prepared data in ", processed_dir, "; run: ", PREPARE_COMMAND)
  differences <- differences_since(jsonlite::read_json(record, simplifyVector = TRUE), raw_dir)
  if (length(differences) > 0) {
    stop("the prepared data are out of date: ", paste(differences, collapse = "; "), ". Run: ",
         PREPARE_COMMAND)
  }
  read.csv(file.path(processed_dir, paste0(data, ".csv")))
}
