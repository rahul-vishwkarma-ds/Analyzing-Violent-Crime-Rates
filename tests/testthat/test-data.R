# Tests of R/data.R: raw files -> US and California tables, the record of what was done, reading them back.
# reference/census_points.csv holds, for each of the 278 Californian communities, its internal point in the
# US Census Gazetteer 2020 (2020_gaz_place_06.txt); it was matched by name once.
#   Rscript -e 'pkgload::load_all(quiet = TRUE); testthat::test_file("tests/testthat/test-data.R")'

raw_dir <- read_settings("paths")$raw_dir
prepared <- prepare_data(read_settings("data"))
us <- prepared$us
california <- prepared$california

# the tables of the rerun of September 2026, which the original scripts made
archived <- function(file) {
  read.csv(file.path(project_root(), "archive", "rerun_2026", "data", "processed_data", file),
           encoding = "UTF-8")
}

wrong_in_source <- c("Los Altos city", "Cypress city", "Seaside city", "Corcoran city",
                     "Thousand Oaks city", "Moorpark city")
missing_in_source <- c("Danville city", "Paradise town", "Los Gatos town", "Hillsborough town",
                       "Apple Valley town", "Benicia city")

# the communities whose position is more than `km` from their Census point
far_from_census <- function(community, latitude, longitude, km = 20) {
  census <- read.csv(file.path(project_root(), "tests", "testthat", "reference", "census_points.csv"),
                     encoding = "UTF-8")
  census <- census[match(community, census$community), ]
  east <- (longitude - census$longitude) * 111.32 * cos(latitude * pi / 180)
  north <- (latitude - census$latitude) * 110.57
  distance <- sqrt(east^2 + north^2)
  stopifnot(!anyNA(distance))
  community[distance > km]
}

# a copy of the raw folder in which one file is changed by `edit`
edited_raw <- function(file, edit) {
  folder <- withr::local_tempdir(.local_envir = parent.frame())
  file.copy(list.files(raw_dir, full.names = TRUE), folder)
  lines <- readLines(file.path(folder, file), encoding = "UTF-8", warn = FALSE)
  writeLines(edit(lines), file.path(folder, file), useBytes = TRUE)
  folder
}

test_that("the US table has the published rates of 1,994 communities in 46 states", {
  expect_equal(names(us)[1:3], c("rate", "state", "community"))
  expect_equal(nrow(us), 1994)
  expect_equal(length(unique(us$state)), 46)
  expect_equal(sum(us$rate == 0), 10)
  expect_equal(sum(us$rate == 1), 44)
  expect_false(anyNA(us))
})

test_that("a community is named by words and type of place, and with its state the name is unique", {
  examples <- c("Lakewood city", "McAllen city", "West Windsor township", "Parsippany-Troy Hills township")
  expect_true(all(examples %in% us$community))
  expect_equal(anyDuplicated(us[c("community", "state")]), 0)
})

test_that("predictors, states and clamped rates are those of the archived table", {
  old <- archived("cleaned_us_crime_data.csv")
  predictors <- setdiff(names(old), c("state", "communityname", "fold", "ViolentCrimesPerPop", "statenew"))
  expect_equal(names(us)[-(1:3)], predictors)
  expect_equal(us[predictors], old[predictors], tolerance = 0)
  expect_equal(us$state, old$state)
  expect_equal(clamp_rate(us$rate), old$ViolentCrimesPerPop, tolerance = 1e-12)
})

test_that("clamping moves only rates outside the open interval", {
  expect_equal(clamp_rate(c(0, 0.01, 0.5, 0.99, 1), eps = 0.02), c(0.02, 0.02, 0.5, 0.98, 0.98))
  expect_equal(clamp_rate(c(0, 0.01, 1)), c(1e-6, 0.01, 1 - 1e-6))
})

test_that("the California table has 278 rows, 9 ones and no missing value", {
  expect_equal(names(california),
               c(names(us), "latitude", "longitude", "east", "north",
                 "latitude_original_scaled", "longitude_original_scaled"))
  expect_equal(nrow(california), 278)
  expect_equal(sum(california$rate == 1), 9)
  expect_equal(sum(california$rate == 0), 0)
  expect_false(anyNA(california))
  expect_true(all(california$state == 6))
})

test_that("the rows of the California table are in the order of the archived one", {
  old <- archived("cleaned_california_spatial_data.csv")
  ten <- readRDS(file.path(project_root(), "archive", "rerun_2026", "data", "processed_data",
                           "features_list.rds"))$ten
  expect_equal(california[ten], old[ten], tolerance = 0)
  expect_equal(clamp_rate(california$rate), old$ViolentCrimesPerPop, tolerance = 1e-12)
})

test_that("every corrected position is within 20 km of its Census point, except San Francisco", {
  # the Census point of San Francisco lies in the sea, because the city owns islands far out
  expect_equal(far_from_census(california$community, california$latitude, california$longitude),
               "San Francisco city")
})

test_that("the original positions are too far off for exactly the six communities with wrong coordinates", {
  positions <- community_positions(raw_dir, california$community)
  far <- far_from_census(california$community, positions$latitude_original, positions$longitude_original)
  expect_setequal(setdiff(far, "San Francisco city"), wrong_in_source)
})

test_that("the original positions and their scaled axes are those of the archived table", {
  old <- archived("cleaned_california_spatial_data.csv")
  positions <- community_positions(raw_dir, california$community)
  expect_equal(positions$latitude_original, old$Latitude, tolerance = 1e-12)
  expect_equal(positions$longitude_original, old$Longitude, tolerance = 1e-12)
  # to the last digit: the spline columns that mgcv makes from them depend on it (test-models.R)
  expect_identical(california$latitude_original_scaled, old$Latitude_scaled)
  expect_identical(california$longitude_original_scaled, old$Longitude_scaled)
})

test_that("only the six wrong positions differ from the coordinate file, and the record names all twelve", {
  positions <- community_positions(raw_dir, california$community)
  changed <- positions$latitude != positions$latitude_original |
    positions$longitude != positions$longitude_original
  expect_setequal(california$community[changed], wrong_in_source)
  expect_setequal(prepared$info$corrected_coordinates, c(wrong_in_source, missing_in_source))
})

test_that("the corrections state how far off the wrong positions were, as great-circle distances", {
  corrections <- read_corrections(raw_dir)
  corrections <- corrections[match(wrong_in_source, corrections$community), ]
  stated <- as.numeric(sub(".* ([0-9]+) km off$", "\\1", corrections$reason))
  positions <- community_positions(raw_dir, california$community)
  positions <- positions[match(wrong_in_source, california$community), ] * pi / 180
  # spherical law of cosines, with the mean radius of the earth
  angle <- with(positions, acos(sin(latitude) * sin(latitude_original) + cos(latitude) *
                                  cos(latitude_original) * cos(longitude - longitude_original)))
  expect_equal(stated, round(6371 * angle))
})

test_that("east and north are hundreds of kilometres from the origin of the settings", {
  # Selma, at 36.570783 north, 119.612075 west in the coordinate file: 9.964 km west and 47.459 km south
  # of (-119.5, 37)
  selma <- california[california$community == "Selma city", ]
  expect_equal(selma$latitude, 36.570783)
  expect_equal(selma$longitude, -119.612075)
  expect_equal(selma$east, -0.09963928, tolerance = 1e-6)
  expect_equal(selma$north, -0.4745852, tolerance = 1e-6)
  moved <- read_settings("data", changes = list(origin_longitude = -119.612075, origin_latitude = 36.570783))
  selma <- prepare_data(moved)$california
  selma <- selma[selma$community == "Selma city", ]
  expect_equal(c(selma$east, selma$north), c(0, 0))
})

test_that("a correction for no community and a community without position stop and are named", {
  typo <- edited_raw("coordinate_corrections.csv", function(lines) sub("^\"?Cypress", "Cypres", lines))
  expect_error(prepare_data(read_settings("data"), raw_dir = typo), "Cypres city")
  short <- edited_raw("cal_cities_lat_long.csv",
                      function(lines) grep("^Selma,", lines, value = TRUE, invert = TRUE))
  expect_error(prepare_data(read_settings("data"), raw_dir = short), "Selma city")
})

test_that("the record names settings, raw files and counts", {
  info <- prepared$info
  expect_equal(info$settings, list(clamp_epsilon = 1e-6, correlation_cutoff = 0.7, california_code = 6,
                                   origin_longitude = -119.5, origin_latitude = 37))
  files <- c("cal_cities_lat_long.csv", "communities.data", "communities.names", "coordinate_corrections.csv")
  expect_equal(unlist(info$raw_md5),
               setNames(unname(tools::md5sum(file.path(raw_dir, files))), files))
  expect_equal(info$rows, list(us = 1994, california = 278))
  expect_equal(info$zeros, list(us = 10, california = 0))
  expect_equal(info$ones, list(us = 44, california = 9))
  expect_equal(info$states, 46)
  expect_equal(info$predictor_sets, list(five = predictor_set(us, "five"), ten = predictor_set(us, "ten"),
                                         filtered = predictor_set(us, "filtered")))
})

test_that("the tracked processed files are what a new preparation writes", {
  folders <- c(withr::local_tempdir(), withr::local_tempdir())
  for (folder in folders) write_data(prepare_data(read_settings("data")), folder)
  files <- c("us.csv", "california.csv", "preparation_info.json")
  first <- unname(tools::md5sum(file.path(folders[1], files)))
  expect_equal(unname(tools::md5sum(file.path(folders[2], files))), first)
  expect_equal(unname(tools::md5sum(file.path(read_settings("paths")$processed_dir, files))), first)
  # a record with a date or a folder of one computer would differ from run to run
  record <- paste(readLines(file.path(folders[1], "preparation_info.json")), collapse = "\n")
  expect_false(grepl(project_root(), record, fixed = TRUE))
  expect_false(grepl("[0-9]{4}-[0-9]{2}-[0-9]{2}", record))
})

test_that("the tables are read back with the same numbers", {
  folder <- withr::local_tempdir()
  write_data(prepared, folder)
  expect_equal(load_data("us", processed_dir = folder), us, tolerance = 0)
  expect_equal(load_data("california", processed_dir = folder), california, tolerance = 0)
  expect_equal(load_data("us"), us, tolerance = 0)
})

test_that("load_data stops if the tables were made with other settings", {
  folder <- withr::local_tempdir()
  write_data(prepared, folder)
  file <- file.path(folder, "preparation_info.json")
  writeLines(sub("\"correlation_cutoff\": 0.7", "\"correlation_cutoff\": 0.8", readLines(file)), file)
  message <- conditionMessage(expect_error(load_data("us", processed_dir = folder)))
  expect_match(message, "correlation_cutoff")
  expect_match(message, "Rscript scripts/prepare_data.R", fixed = TRUE)
  expect_no_match(message, "clamp_epsilon")
})

test_that("load_data stops if a raw file has changed since the preparation", {
  folder <- withr::local_tempdir()
  write_data(prepared, folder)
  changed <- edited_raw("cal_cities_lat_long.csv", function(lines) c(lines, "Nowhere,35,-120"))
  error <- expect_error(load_data("california", processed_dir = folder, raw_dir = changed))
  message <- conditionMessage(error)
  expect_match(message, "cal_cities_lat_long.csv")
  expect_match(message, "Rscript scripts/prepare_data.R", fixed = TRUE)
  expect_no_match(message, "communities.data")
})

test_that("load_data stops if nothing was prepared", {
  empty <- withr::local_tempdir()
  expect_error(load_data("us", processed_dir = empty), "Rscript scripts/prepare_data.R", fixed = TRUE)
})
