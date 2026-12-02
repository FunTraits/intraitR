## The FISHMORPH reference target of the digitizer: the store that reads and
## writes the reference workbook (R/digitizer_fishmorph.R), exercised without
## Shiny on a miniature workbook laid out like FISHMORPH_PUBLI_*.xlsx.

fm_fixture <- function() {
  testthat::skip_if_not_installed("openxlsx")
  d <- file.path(tempdir(), paste0("fm_", paste(sample(letters, 8), collapse = "")))
  dir.create(file.path(d, "Photos utilisees"), recursive = TRUE)
  dir.create(file.path(d, "Photos nouvelles"), recursive = TRUE)
  seg <- data.frame(Genus.species = c("Abramis.brama", "Barbus.barbus", "Coregonus.lavaretus"),
                    Bl = c(100, 200, NA), Bd = c(30, 40, 1), Hd = 20, Eh2 = 10,
                    Mo2 = 8, PFi2 = 6, PFl = 15, Ed = 5, Jl = 4, CPd = 9, CFd = 25)
  lm <- data.frame(Genus.species = c("Abramis.brama", "Barbus.barbus", "Coregonus.lavaretus"))
  for (p in c(1:19, 22L, 23L)) {
    lm[[paste0(p, "_X")]] <- NA_real_
    lm[[paste0(p, "_Y")]] <- NA_real_
  }
  # Barbus already landmarked (except LM12, left empty); the others are not
  for (p in setdiff(c(1:19, 22L, 23L), 12L)) {
    lm[2, paste0(p, "_X")] <- 10 * p
    lm[2, paste0(p, "_Y")] <- 5 * p
  }
  lm$quality_score <- c(NA, 4, NA)
  lm$collapse_rules <- c(NA, "Mo", NA)
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "Global_segments")
  openxlsx::writeData(wb, "Global_segments", seg)
  openxlsx::addWorksheet(wb, "Global_Landmark")
  openxlsx::writeData(wb, "Global_Landmark", lm)
  x <- file.path(d, "FISHMORPH_PUBLI_test.xlsx")
  openxlsx::saveWorkbook(wb, x)
  for (f in c("Abramis_brama.jpg", "Barbus_barbus.jpg", "Coregonus_lavaretus.jpg"))
    writeBin(as.raw(c(0xFF, 0xD8)), file.path(d, "Photos utilisees", f))
  writeBin(as.raw(c(0xFF, 0xD8)), file.path(d, "Photos nouvelles", "Squalius_cephalus.jpg"))
  list(dir = d, xlsx = x)
}
fm_open <- function(fx) suppressMessages(intraitR:::.fm_store_open(
  fx$xlsx, photo_dir = file.path(fx$dir, "Photos utilisees"),
  new_photo_dir = file.path(fx$dir, "Photos nouvelles")))

test_that("the store builds the three queues of the old FISHMORPH digitizer", {
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  st <- fm_open(fx)
  expect_true(file.exists(st$out_path))
  expect_match(basename(st$out_path), "_reconstructed\\.xlsx$")
  # Coregonus has no Bl -> no segments -> not reconstructible
  expect_equal(st$labels("reconstruct"), "Abramis.brama")
  expect_equal(st$labels("correct"), "Barbus.barbus")
  expect_equal(st$labels("new"), "Squalius_cephalus.jpg")
  e <- st$entry("correct", 1)
  expect_equal(e$key, "Barbus.barbus")        # row_key as before: the species
  expect_equal(st$entry("new", 1)$key, "Squalius_cephalus.jpg")
  expect_equal(st$entry("new", 1)$species, "Squalius cephalus")
  expect_null(st$entry("correct", 2))
})

test_that("a landmarked row is reloaded with its points, gaps and declarations", {
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  st <- fm_open(fx)
  s <- st$seed("correct", 1)
  expect_equal(unname(s$P[3, ]), c(30, 15))
  expect_equal(s$na, 12L)                     # empty anatomical point -> NA
  expect_equal(s$quality_score, 4)
  expect_equal(s$collapse_rules, "Mo")
  expect_null(st$seed("reconstruct", 1))      # nothing recorded yet
})

test_that("a species is seeded at its MEASURED proportions", {
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  st <- fm_open(fx)
  r <- st$ratios("reconstruct", 1)
  expect_equal(r[["Bd"]], 30 / 100)
  expect_equal(r[["Eh"]], 10 / 100)          # from Eh2, not Eh
  expect_length(attr(r, "fallback"), 0L)
  expect_null(st$ratios("new", 1))
  # the seed geometry uses them: a body depth twice the median gives 3-4 twice as far apart
  P <- intraitR:::empty_coords(); P[1, ] <- c(0, 0); P[2, ] <- c(1000, 0)
  a <- intraitR:::seed_configuration(P)
  b <- intraitR:::seed_configuration(P, ratios = c(Bd = 2 * intraitR:::FM_MEDIAN_RATIOS[["Bd"]]))
  da <- sqrt(sum((a[3, ] - a[4, ])^2)); db <- sqrt(sum((b[3, ] - b[4, ])^2))
  expect_equal(db / da, 2, tolerance = 1e-6)
  # a missing segment falls back on the median, and says so
  rr <- intraitR:::.fm_seed_ratios(list(Bl = 100, Bd = NA, Hd = 20))
  expect_true("Bd" %in% attr(rr, "fallback"))
  expect_equal(rr[["Bd"]], intraitR:::FM_MEDIAN_RATIOS[["Bd"]])
})

test_that("saving writes the row in place, and a new photograph appends a row", {
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  st <- fm_open(fx)
  P <- matrix(NA_real_, 25, 2)
  for (p in c(1:19, 22L, 23L)) P[p, ] <- c(p + 0.5, p + 1.5)
  st$save("reconstruct", 1, P, list(quality_score = 5, reviewed = TRUE,
                                    reviewed_by = "AT", review_date = "2026-10-23",
                                    collapse_rules = ""))
  expect_equal(st$pending(), 1L)
  Pn <- P; Pn[20, ] <- c(0, 0); Pn[21, ] <- c(100, 0)
  st$save("new", 1, Pn, list(species = "Squalius cephalus", quality_score = NA,
                             reviewed = FALSE, ruler_mm = 10, mm_per_px = 0.1))
  st$flush(force = TRUE)
  expect_equal(st$pending(), 0L)
  testthat::skip_if_not_installed("readxl")
  lm <- as.data.frame(readxl::read_excel(st$out_path, sheet = "Global_Landmark"))
  expect_equal(lm[lm$Genus.species == "Abramis.brama", "3_X"], 3.5)
  expect_equal(lm[lm$Genus.species == "Abramis.brama", "quality_score"], 5)
  expect_true(all(c("24_X", "25_Y", "reviewed_by") %in% names(lm)))
  nw <- as.data.frame(readxl::read_excel(st$out_path, sheet = "new_specimens"))
  expect_equal(nrow(nw), 1L)
  expect_equal(nw$photo_file, "Squalius_cephalus.jpg")
  expect_equal(nw[["21_X"]], 100)
  expect_equal(nw$mm_per_px, 0.1)
  # reopened, the saved species leaves "reconstruct" and joins "correct"
  st2 <- fm_open(list(dir = fx$dir, xlsx = st$out_path))
  expect_false("Abramis.brama" %in% st2$labels("reconstruct"))
  expect_true("Abramis.brama" %in% st2$labels("correct"))
  # the new specimen is in "correct" too, from the new-specimen sheet
  expect_true("Squalius cephalus" %in% st2$labels("correct"))
})

test_that("the launcher refuses a missing workbook before anything else", {
  expect_error(digitize_fishmorph_reference(file.path(tempdir(), "nope.xlsx")),
               "not found")
})

test_that("a sheet or folder named almost like the one asked for is recognised", {
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  st <- fm_open(fx)                       # creates "new_specimens" in the copy
  expect_equal(st$new_sheet, "new_specimens")
  st2 <- suppressMessages(intraitR:::.fm_store_open(
    st$out_path, photo_dir = file.path(fx$dir, "Photos utilisees"),
    new_photo_dir = file.path(fx$dir, "Photos nouvelles"),
    new_sheet = "New_specimen"))          # the name of the real workbooks
  expect_equal(st2$new_sheet, "new_specimens")
  expect_error(suppressMessages(intraitR:::.fm_store_open(
    st$out_path, photo_dir = file.path(fx$dir, "Photos utilisees"),
    new_photo_dir = file.path(fx$dir, "Photos nouvelles"), lm_sheet = "Nope")),
    "not found")
  acc <- file.path(fx$dir, "Photos utilisées")
  dir.create(acc)
  expect_equal(normalizePath(suppressMessages(
                 intraitR:::.fm_find_dir(file.path(fx$dir, "Photos utilisees x")))),
               normalizePath(file.path(fx$dir, "Photos utilisees x"), mustWork = FALSE))
  unlink(file.path(fx$dir, "Photos utilisees"), recursive = TRUE)
  expect_equal(basename(suppressMessages(
                 intraitR:::.fm_find_dir(file.path(fx$dir, "Photos utilisees")))),
               basename(acc))
})

test_that("a photo folder that matches no species is reported, not silent", {
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  empty <- file.path(fx$dir, "empty"); dir.create(empty)
  expect_warning(suppressMessages(intraitR:::.fm_store_open(
    fx$xlsx, photo_dir = empty, new_photo_dir = file.path(fx$dir, "Photos nouvelles"))),
    "matches a photograph")
})

test_that("the intake helpers frame, name and write a new photograph", {
  a <- array(0, c(4, 6, 3)); a[1, 1, ] <- 1          # a marked corner, top-left
  r <- intraitR:::.fm_rot90(a, 1L)                    # quarter turn
  expect_equal(dim(r), c(6, 4, 3))
  expect_equal(dim(intraitR:::.fm_rot90(a, 4L)), dim(a))   # full turn = identity
  expect_equal(intraitR:::.fm_rot90(a, 4L), a)
  m <- intraitR:::.fm_mirror(a, "h")
  expect_equal(m[1, 6, 1], 1)                         # corner now top-right
  expect_null(intraitR:::.fm_crop(a, 0, 2, 0, 2))     # below 8 px a side
  big <- array(0.5, c(40, 60, 3))
  expect_equal(dim(intraitR:::.fm_crop(big, 10, 30, 5, 25)), c(20, 20, 3))

  expect_equal(intraitR:::.fm_check_binomial("abramis  BRAMA")$name, "Abramis brama")
  expect_false(intraitR:::.fm_check_binomial("Abramis")$ok)
  expect_false(intraitR:::.fm_check_binomial("Abramis br4ma")$ok)
  expect_equal(intraitR:::.fm_name_from_file("Abramis_brama_2.JPG"), "Abramis brama")

  skip_if_not_installed("jpeg")
  d <- file.path(tempdir(), paste0("intake_", paste(sample(letters, 6), collapse = "")))
  dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  p1 <- intraitR:::.fm_new_photo_path(d, "Abramis brama")
  expect_equal(basename(p1), "Abramis_brama.jpg")
  intraitR:::.fm_write_img_as(big, p1)
  expect_true(file.exists(p1))
  expect_equal(basename(intraitR:::.fm_new_photo_path(d, "Abramis brama")),
               "Abramis_brama_2.jpg")                 # a second specimen, not a clash
  # writing a flip back keeps ONE pristine original in _originaux/
  res <- intraitR:::.fm_write_img(big[, 60:1, , drop = FALSE], p1)
  expect_true(res$jpeg)
  expect_true(file.exists(file.path(d, "_originaux", "Abramis_brama.jpg")))
  first <- tools::md5sum(file.path(d, "_originaux", "Abramis_brama.jpg"))
  intraitR:::.fm_write_img(big, p1)
  expect_identical(tools::md5sum(file.path(d, "_originaux", "Abramis_brama.jpg")), first)
})

test_that("a RELATIVE new_photo_dir still feeds the 'new' queue after a change of working directory", {
  # shiny::runApp() runs the app from its own folder: a relative folder typed at
  # the console must have been made absolute at opening, or the queue is empty.
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  old <- setwd(fx$dir); on.exit(setwd(old), add = TRUE)
  st <- suppressMessages(intraitR:::.fm_store_open(
    "FISHMORPH_PUBLI_test.xlsx", photo_dir = "Photos utilisees",
    new_photo_dir = "Photos nouvelles"))
  setwd(tempdir())
  st$refresh_new()
  expect_equal(st$labels("new"), "Squalius_cephalus.jpg")
  expect_equal(unname(st$counts()[["new"]]), 1L)
  expect_true(file.exists(st$entry("new", 1)$photo))
})

test_that("a measured 'new' photograph moves to photo_dir and joins 'correct'", {
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  pu <- file.path(fx$dir, "Photos utilisees"); pn <- file.path(fx$dir, "Photos nouvelles")
  # the store works on normalised paths (/var -> /private/var on macOS)
  np <- function(...) normalizePath(file.path(...), winslash = "/", mustWork = FALSE)
  # Coregonus: listed in the reference with an EMPTY landmark row, and its only
  # photograph is a new one
  file.rename(file.path(pu, "Coregonus_lavaretus.jpg"), file.path(pn, "Coregonus_lavaretus.jpg"))
  st <- fm_open(fx)
  expect_equal(st$labels("new"), c("Coregonus_lavaretus.jpg", "Squalius_cephalus.jpg"))
  n_corr0 <- st$n("correct")
  P <- matrix(NA_real_, 25, 2)
  for (p in c(1:19, 22L, 23L)) P[p, ] <- c(p + 0.5, p + 1.5)
  meta <- function(sp) list(species = sp, quality_score = NA, reviewed = FALSE,
                            ruler_mm = 10, mm_per_px = 0.1)
  d1 <- st$save("new", 1, P, meta("Coregonus lavaretus"))
  # moved, and the queue position is unchanged during the session
  expect_equal(attr(d1, "moved_to"), np(normalizePath(pu, winslash = "/"), "Coregonus_lavaretus.jpg"))
  expect_true(file.exists(file.path(pu, "Coregonus_lavaretus.jpg")))
  expect_false(file.exists(file.path(pn, "Coregonus_lavaretus.jpg")))
  expect_equal(st$n("new"), 2L)
  expect_equal(normalizePath(st$entry("new", 1)$photo, winslash = "/"), np(pu, "Coregonus_lavaretus.jpg"))
  expect_equal(st$entry("new", 2)$key, "Squalius_cephalus.jpg")
  # ...and the species is now in "correct", with its saved points
  expect_equal(st$n("correct"), n_corr0 + 1L)
  expect_true("Coregonus lavaretus" %in% st$labels("correct"))
  k <- match("Coregonus lavaretus", st$labels("correct"))
  expect_equal(unname(st$seed("correct", k)$P[3, ]), c(3.5, 4.5))
  st$flush(force = TRUE)
  # reopened: no longer "new", still "correct", photograph found in photo_dir
  st2 <- fm_open(list(dir = fx$dir, xlsx = st$out_path))
  expect_equal(st2$labels("new"), "Squalius_cephalus.jpg")
  k2 <- match("Coregonus lavaretus", st2$labels("correct"))
  expect_false(is.na(k2))
  expect_equal(normalizePath(st2$entry("correct", k2)$photo, winslash = "/"), np(pu, "Coregonus_lavaretus.jpg"))
  expect_false("Coregonus.lavaretus" %in% st2$labels("correct"))  # the empty row is gone
})

test_that("a 'new' photograph of a species that already has its photograph stays put", {
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  pn <- file.path(fx$dir, "Photos nouvelles")
  writeBin(as.raw(c(0xFF, 0xD8)), file.path(pn, "Abramis_brama_2.jpg"))
  st <- fm_open(fx)
  P <- matrix(NA_real_, 25, 2)
  for (p in c(1:19, 22L, 23L)) P[p, ] <- c(p, p)
  d <- st$save("new", 1, P, list(species = "Abramis brama", quality_score = NA,
                                 reviewed = FALSE, ruler_mm = 10, mm_per_px = 0.1))
  expect_true(is.na(attr(d, "moved_to")))
  expect_true(file.exists(file.path(pn, "Abramis_brama_2.jpg")))
})

test_that("`species =` cuts the reconstruct and correct queues to a list", {
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  open_with <- function(sp) suppressMessages(intraitR:::.fm_store_open(
    fx$xlsx, photo_dir = file.path(fx$dir, "Photos utilisees"),
    new_photo_dir = file.path(fx$dir, "Photos nouvelles"), species = sp))
  st <- open_with("Barbus barbus")
  expect_equal(st$labels("correct"), "Barbus.barbus")
  expect_length(st$labels("reconstruct"), 0L)
  expect_equal(st$labels("new"), "Squalius_cephalus.jpg")    # untouched
  st <- open_with(c("abramis_brama", "Nopeus.nusquam"))
  expect_equal(st$labels("reconstruct"), "Abramis.brama")
  expect_length(st$labels("correct"), 0L)
  expect_message(intraitR:::.fm_store_open(
    fx$xlsx, photo_dir = file.path(fx$dir, "Photos utilisees"),
    new_photo_dir = file.path(fx$dir, "Photos nouvelles"),
    species = c("Barbus.barbus", "Nopeus.nusquam")), "1 not in these queues")
  # NULL: every species, as before
  st <- open_with(NULL)
  expect_equal(st$labels("correct"), "Barbus.barbus")
  expect_equal(st$labels("reconstruct"), "Abramis.brama")
})

test_that("`species` is read from a vector, a TSV (column espece) or a text file", {
  rd <- intraitR:::.fm_read_species
  expect_null(rd(NULL))
  expect_equal(rd(c(" Barbus barbus ", "", NA, "Barbus barbus")), "Barbus barbus")
  f <- tempfile(fileext = ".tsv"); on.exit(unlink(f), add = TRUE)
  writeLines(c("espece\tphoto\tsegments_a_revoir", "Barbus.barbus\tB.jpg\tMo",
               "Abramis.brama\tA.jpg\tPFi,Eh"), f)
  expect_equal(rd(f), c("Barbus.barbus", "Abramis.brama"))
  g <- tempfile(fileext = ".txt"); on.exit(unlink(g), add = TRUE)
  writeLines(c("Barbus barbus", "Abramis brama"), g)
  expect_equal(rd(g), c("Barbus barbus", "Abramis brama"))
  expect_error(rd(character(0)), "character vector")
})

test_that("a 'new' photograph is removed to _supprimees/, never erased", {
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  nd <- file.path(fx$dir, "Photos nouvelles")
  writeBin(as.raw(c(0xFF, 0xD8)), file.path(nd, "Rutilus_rutilus.jpg"))
  st <- fm_open(fx)
  expect_equal(st$labels("new"), c("Rutilus_rutilus.jpg", "Squalius_cephalus.jpg"))
  dest <- st$discard_new(1)
  expect_true(file.exists(dest))
  expect_equal(basename(dirname(dest)), "_supprimees")
  expect_false(file.exists(file.path(nd, "Rutilus_rutilus.jpg")))
  expect_equal(st$labels("new"), "Squalius_cephalus.jpg")
  expect_equal(st$entry("new", 1)$key, "Squalius_cephalus.jpg")
  # the _supprimees/ folder is not read back as part of the queue
  expect_equal(fm_open(fx)$labels("new"), "Squalius_cephalus.jpg")
  # a second photograph of the same name does not overwrite the first
  writeBin(as.raw(c(0xFF, 0xD8)), file.path(nd, "Rutilus_rutilus.jpg"))
  st <- fm_open(fx)
  d2 <- st$discard_new(match("Rutilus_rutilus.jpg", st$labels("new")))
  expect_false(identical(d2, dest))
  expect_true(file.exists(dest) && file.exists(d2))
  expect_error(st$discard_new(5), "No photograph")
})

test_that("new_filter = 'missing' keeps only photographs filling a FISHMORPH gap", {
  fx <- fm_fixture(); on.exit(unlink(fx$dir, recursive = TRUE), add = TRUE)
  nd <- file.path(fx$dir, "Photos nouvelles")
  writeBin(as.raw(c(0xFF, 0xD8)), file.path(nd, "Abramis_brama.jpg"))   # gap
  writeBin(as.raw(c(0xFF, 0xD8)), file.path(nd, "Barbus_barbus 2.jpg")) # landmarked
  open_f <- function(flt) suppressMessages(intraitR:::.fm_store_open(
    fx$xlsx, photo_dir = file.path(fx$dir, "Photos utilisees"),
    new_photo_dir = nd, new_filter = flt))
  expect_equal(open_f("all")$labels("new"),
               c("Abramis_brama.jpg", "Barbus_barbus 2.jpg", "Squalius_cephalus.jpg"))
  st <- open_f("missing")
  expect_equal(st$labels("new"), "Abramis_brama.jpg")     # Squalius: not FISHMORPH
  expect_equal(st$labels("correct"), "Barbus.barbus")     # other queues untouched
  expect_error(open_f("nope"))
})
