#' Digitize the FISHMORPH reference workbook
#'
#' Opens the landmark digitizer of [digitize_landmarks()] on the FISHMORPH
#' reference workbook (`FISHMORPH_PUBLI_*.xlsx`) instead of a campaign photo
#' folder. It replaces `Rfishmorph::launch_fishmorph_digitizer()`: the same
#' three queues, the same sheets, the same journal keys -- and the
#' application, the conventions checked on save, the ml-morph prediction and the
#' append-only journal of the campaign digitizer, so the two kinds of work no
#' longer run on two separately maintained tools.
#'
#' @section The three queues:
#' * `"reconstruct"`: species WITHOUT landmarks, WITH segments and a
#'   photograph. Once the axis (1, then 2, with the hinges 22/24 on a curved
#'   fish) is placed, every landmark is seeded at the species' MEASURED
#'   proportions -- its published segments -- rather than at the median
#'   FISHMORPH proportions, so most of the work is checking.
#' * `"correct"`: rows ALREADY landmarked, on the landmark sheet or on the
#'   new-specimen sheet; their points are reloaded, to be reviewed and moved.
#' * `"new"`: the photographs of `new_photo_dir`, one entry per photograph,
#'   written to `new_sheet` (species name typed in the *Species* field, scale
#'   bar 20-21 optional). Once saved, the photograph is MOVED to `photo_dir`
#'   and the row joins `"correct"` -- unless the species already has a
#'   photograph in `photo_dir`, in which case it stays in `new_photo_dir`.
#'
#' @section What is written where:
#' Every save is appended to the journal FIRST (the source of truth, read by
#' [landmark_journal_read()] and [consolidate_landmarks()] together with the
#' journals written by the old Rfishmorph digitizer), then to the working
#' copy of the workbook (`out_path`), edited in place through openxlsx and
#' written atomically every `xlsx_flush_every` records. The journal `row_key`
#' is the species name (`"reconstruct"`, `"correct"`) or the photograph file
#' name (`"new"`), as before, so the history of a species continues across the
#' two tools. The quality score is on the common scale, 1 (unusable) to
#' 5 (excellent), empty when not scored.
#'
#' @param xlsx_path The FISHMORPH workbook (sheets `seg_sheet` and `lm_sheet`).
#' @param photo_dir Folder of the species photographs. The default,
#'   `Photos utilisees` beside the workbook, is also found under its accented
#'   name `Photos utilisées`.
#' @param out_path Working copy that is written. `NULL` (default): `xlsx_path`
#'   itself when its name ends in `_reconstructed.xlsx`, otherwise
#'   `<name>_reconstructed.xlsx`, created from `xlsx_path` if absent.
#' @param seg_sheet,lm_sheet,new_sheet Sheet names: segments, landmarks, and the
#'   new specimens (created with the header of `lm_sheet` when absent). A sheet
#'   whose name differs only by case, separators or a final "s"
#'   (`new_specimens` / `New_specimen`) is recognised as the one asked for.
#' @param new_photo_dir Folder of the new photographs (the `"new"` queue).
#' @param ruler_mm Real length (mm) of the scale bar 20-21, `"new"` queue.
#' @param journal_dir Journal folder. Default: `landmark_journal` beside the
#'   workbook -- the folder the old digitizer used, so both histories are read
#'   together.
#' @param operator Operator identifier (`NULL`: the system user).
#' @param xlsx_flush_every Records between two writes of the workbook.
#' @param mode Starting queue; switchable in the app.
#' @param new_filter Which photographs of `new_photo_dir` make the `"new"`
#'   queue: `"all"` (default) every one, `"missing"` only those of a FISHMORPH
#'   species (present in `seg_sheet`) that has no landmark yet, neither in
#'   `lm_sheet` nor in `new_sheet` -- the photographs that fill a gap of the
#'   base. The species is read from the file name.
#' @param species Optional: restrict the `"reconstruct"` and `"correct"` queues
#'   to these species (a correction campaign). Either a character vector of
#'   names (`"Genus.species"`, `"Genus species"` or `"Genus_species"`, case
#'   ignored), or the path of a file listing them: a `.tsv`/`.csv` whose column
#'   `espece`, `species` or `Genus.species` (otherwise the first column) holds
#'   the names, or a plain text file with one name per line. `NULL` (default):
#'   every species. The `"new"` queue is not affected.
#' @param mlmorph_dir,predictor,python ml-morph resources, as in
#'   [digitize_landmarks()].
#' @param display `"canvas"` (default, drawn in the browser) or `"plot"`; see
#'   [digitize_landmarks()].
#' @param launch.browser Where the app opens (see [digitize_landmarks()]).
#' @param ... Passed to [shiny::runApp()].
#' @return The path of the working copy, invisibly. Called for its side effect.
#' @seealso [digitize_landmarks()], [landmark_journal_status()],
#'   [landmark_journal_qc()], [consolidate_landmarks()]
#' @examples
#' \dontrun{
#' digitize_fishmorph_reference(
#'   xlsx_path     = "FishMORPH/FISHMORPH_PUBLI_9556sp_reconstructed.xlsx",
#'   photo_dir     = "FishMORPH/Photos utilisees",
#'   new_photo_dir = "FishMORPH/Photos nouvelles",
#'   operator      = "AT",
#'   mode          = "correct")
#' }
#' @export
digitize_fishmorph_reference <- function(
    xlsx_path,
    photo_dir = file.path(dirname(xlsx_path), "Photos utilisees"),
    out_path = NULL,
    seg_sheet = "Global_segments",
    lm_sheet = "Global_Landmark",
    new_sheet = "New_specimen",
    new_photo_dir = file.path(dirname(xlsx_path), "Photos nouvelles"),
    ruler_mm = 10,
    journal_dir = file.path(dirname(xlsx_path), "landmark_journal"),
    operator = NULL,
    xlsx_flush_every = 10L,
    mode = c("reconstruct", "correct", "new"),
    species = NULL,
    new_filter = c("all", "missing"),
    mlmorph_dir = NULL, predictor = NULL, python = NULL,
    display = c("canvas", "plot"),
    launch.browser = TRUE, ...) {
  mode <- match.arg(mode)
  new_filter <- match.arg(new_filter)
  display <- match.arg(display)
  one <- function(x, what) {
    if (!is.character(x) || length(x) != 1L || is.na(x))
      stop("`", what, "` must be a single path.", call. = FALSE)
    x
  }
  xlsx_path <- one(xlsx_path, "xlsx_path")
  if (!file.exists(xlsx_path))
    stop("Workbook not found: ", xlsx_path, call. = FALSE)
  xlsx_path <- normalizePath(xlsx_path, mustWork = TRUE)
  photo_dir <- one(photo_dir, "photo_dir")
  photo_dir <- .fm_find_dir(photo_dir)
  new_photo_dir <- .fm_find_dir(one(new_photo_dir, "new_photo_dir"))
  if (!dir.exists(photo_dir))
    stop("Photograph folder not found: ", photo_dir, call. = FALSE)
  photo_dir <- normalizePath(photo_dir, mustWork = TRUE)
  # Every path handed to the app is made ABSOLUTE here: shiny::runApp() runs the
  # app from its own folder inside the installed package, so a relative path
  # typed at the console ("00_Data/.../Photos nouvelles") points nowhere there.
  # new_photo_dir was the one left relative -- the "new" queue came up empty
  # (0 photograph) while list.files() at the console found them all.
  new_photo_dir <- normalizePath(new_photo_dir, winslash = "/", mustWork = FALSE)
  journal_dir <- normalizePath(one(journal_dir, "journal_dir"), winslash = "/",
                               mustWork = FALSE)
  ruler_mm <- suppressWarnings(as.numeric(ruler_mm))
  if (length(ruler_mm) != 1L || is.na(ruler_mm) || ruler_mm <= 0)
    stop("`ruler_mm` must be a single positive number.", call. = FALSE)
  xlsx_flush_every <- max(1L, suppressWarnings(as.integer(xlsx_flush_every)))
  if (is.na(xlsx_flush_every)) stop("`xlsx_flush_every` must be an integer.", call. = FALSE)
  for (pkg in c("shiny", "openxlsx", "jpeg", "png", "writexl"))
    if (!requireNamespace(pkg, quietly = TRUE))
      stop("Package \"", pkg, "\" is required by digitize_fishmorph_reference(); ",
           "install it with install.packages(\"", pkg, "\").", call. = FALSE)
  if (is.null(out_path))
    out_path <- if (grepl("_reconstructed\\.xlsx$", xlsx_path)) xlsx_path
                else sub("\\.xlsx$", "_reconstructed.xlsx", xlsx_path)
  out_path <- normalizePath(out_path, winslash = "/", mustWork = FALSE)

  app_dir <- system.file("shiny", "landmarking_app", package = "intraitR")
  if (!nzchar(app_dir) || !file.exists(file.path(app_dir, "app.R")))
    stop("Could not locate the bundled landmarking app; reinstall intraitR.",
         call. = FALSE)
  worker <- system.file("mlmorph", "predict_new_image.py", package = "intraitR")
  mlmorph_dir <- .resolve_mlmorph_dir(mlmorph_dir)
  if (!interactive())
    stop("digitize_fishmorph_reference() launches an interactive Shiny ",
         "application; run it from an interactive R session.", call. = FALSE)

  cfg <- list(
    target = "fishmorph", display = display,
    fm = list(xlsx_path = xlsx_path, out_path = out_path, photo_dir = photo_dir,
              new_photo_dir = new_photo_dir, seg_sheet = seg_sheet,
              lm_sheet = lm_sheet, new_sheet = new_sheet,
              species = .fm_read_species(species), new_filter = new_filter),
    photo_dir = photo_dir, photos = character(0), xlsx_path = out_path,
    journal_dir = journal_dir, operator = operator, mode = mode,
    ruler_mm = ruler_mm, xlsx_flush_every = xlsx_flush_every,
    individuals_per_photo = 1L, provenance_keys = character(0),
    app_version = tryCatch(as.character(utils::packageVersion("intraitR")),
                           error = function(e) "dev"))
  message(sprintf("Workbook: %s\nJournal : %s\nQueue   : %s",
                  out_path, journal_dir, mode))
  .run_digitizer_app(app_dir, cfg, mlmorph_dir = mlmorph_dir, worker = worker,
                     python = python, predictor = predictor,
                     launch.browser = launch.browser, ...)
  invisible(out_path)
}

# `species =` of digitize_fishmorph_reference(): a vector of names, or a file
# listing them (the TSV the correction scripts write, or one name per line).
.fm_read_species <- function(species) {
  if (is.null(species)) return(NULL)
  if (!is.character(species) || !length(species))
    stop("`species` must be a character vector of names or the path of a file.",
         call. = FALSE)
  if (length(species) == 1L && file.exists(species) && !dir.exists(species)) {
    f <- species
    if (grepl("\\.(tsv|csv|txt)$", f, ignore.case = TRUE) &&
        grepl("[\t,;]", readLines(f, n = 1L, warn = FALSE)[1])) {
      sep <- if (grepl("\\.csv$", f, ignore.case = TRUE)) "," else "\t"
      d <- utils::read.delim(f, sep = sep, stringsAsFactors = FALSE,
                             check.names = FALSE, encoding = "UTF-8")
      col <- intersect(c("espece", "species", "Genus.species"), names(d))
      species <- as.character(d[[if (length(col)) col[1] else 1L]])
    } else species <- readLines(f, warn = FALSE, encoding = "UTF-8")
  }
  species <- trimws(species)
  species <- unique(species[!is.na(species) & nzchar(species)])
  if (!length(species)) stop("`species` lists no species.", call. = FALSE)
  species
}

# A folder named with or without its accents is the same folder to the person
# who typed it ("Photos utilisees" / "Photos utilisées"): when the path given
# does not exist, a sibling whose name matches once accents and case are
# dropped is used instead, and reported. Anything else is returned unchanged
# (the caller decides whether a missing folder is an error).
.fm_find_dir <- function(path) {
  if (dir.exists(path) || !dir.exists(dirname(path))) return(path)
  # macOS transliterates "é" to "'e": keep letters only after transliteration
  strip <- function(x)
    gsub("[^a-z]", "", tolower(iconv(enc2utf8(x), "UTF-8", "ASCII//TRANSLIT", sub = "")))
  sib <- list.dirs(dirname(path), recursive = FALSE, full.names = TRUE)
  hit <- sib[strip(basename(sib)) == strip(basename(path))]
  if (length(hit) == 1L) {
    message(sprintf("Folder '%s' not found; using '%s'.", basename(path), basename(hit)))
    return(hit)
  }
  path
}
