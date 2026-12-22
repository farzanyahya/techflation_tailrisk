## =========================================================================
##  Techflation and tail risk: quantile connectedness, frequency spillovers,
##  and portfolio implications for AI and clean-energy stocks
##
##  REPLICATION SCRIPT
##
##  One script reproduces every table, figure and appendix item of the paper.
##  Part I    data, descriptive statistics, quantile (QVAR) and frequency
##            (TVP-VAR) connectedness, break tests, dependence, portfolios,
##            cost-push channel, headline-inflation comparison, alternative
##            proxies, sensitivity analysis, predictive regressions
##  Part II   portfolio regime tests, slope-break tests, broad tech ETFs in
##            place of the AI basket, lag-length comparison, placebo dates
##  Part III  numbered tables (Table 1-7), figures (Figure 1-7), appendix
##            (A1-A18) and three Word files
##
##  Output folder: <ROOT>/final_analysis
##    main_tables/      Table_1 ... Table_7 (CSV, one file per panel)
##    main_figures/     Figure_1 ... Figure_7 (PNG, 300 dpi)
##    appendix/         A1 ... A18 tables (CSV) and figures (PNG)
##    Word_ready/       Main_tables.docx, Main_figures.docx, Appendix.docx
##    data_for_submission/  monthly dataset used in the paper + codebook
##    detailed_output/  every intermediate table and figure
##    KEY_RESULTS.txt   headline numbers;  sessionInfo.txt  package versions
##
##  Baseline: QVAR with one lag (AIC, HQ, SC and FPE all choose one lag),
##  60-month rolling window, 10-month horizon; sample January 2007 to
##  November 2026. Random seeds are fixed, so every run gives the same numbers.
## =========================================================================

## -------------------------------------------------------------------------
## 0. SETTINGS
## -------------------------------------------------------------------------
## Project folder = the folder that holds this script (run it with source(), e.g.
## Ctrl+Shift+S in RStudio). Raw downloads are cached in ROOT/data/raw and all
## results are written to ROOT/final_analysis. The environment variable
## TECHFLATION_ROOT, if set, overrides the folder.
ROOT <- Sys.getenv("TECHFLATION_ROOT", unset = "")
if (!nzchar(ROOT)) {   # 1) folder of the file being source()d
  f <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.character(f) && length(f) == 1 && nzchar(f)) ROOT <- dirname(normalizePath(f))
}
if (!nzchar(ROOT) && requireNamespace("rstudioapi", quietly = TRUE)) {   # 2) file open in RStudio
  f <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
  if (is.character(f) && length(f) == 1 && nzchar(f)) ROOT <- dirname(normalizePath(f))
}
if (!nzchar(ROOT)) ROOT <- getwd()   # 3) working directory
message("Project folder: ", ROOT, "\nResults are written to: ", file.path(ROOT, "final_analysis"))
FORCE_DOWNLOAD <- FALSE   # TRUE re-downloads every raw file; FALSE reuses data/raw
FRED_API_KEY   <- ""      # optional. "" uses FRED's public CSV download (no key)
SAMPLE_START   <- as.Date("2007-01-01")   # first month of the sample
SAMPLE_END     <- as.Date("2026-11-01")   # fixed so all runs use the same sample (NULL = latest)
OUTROOT        <- file.path(ROOT, "final_analysis")   # everything this script writes
DET            <- file.path(OUTROOT, "detailed_output")
## Optional: folders holding QVAR estimates saved by an earlier run of this code on
## the same data (one .rds file per run). Folders that exist are copied into
## final_analysis/_cache and re-used; missing folders are ignored. Set to
## character(0) to estimate everything from scratch (about 1.5 hours).
CACHE_IMPORT_DIRS <- c(file.path(ROOT, "results_p1", "_cache"), file.path(ROOT, "additional analysis", "_cache"))
## Two QVAR runs never converge with either quantile-regression algorithm on these
## data (each would otherwise wait 2 x MAX_RUN_MINUTES); they are reported as
## missing in the notes to Tables A9 and A10. TRUE tries them anyway.
TRY_KNOWN_FAILURES <- FALSE
KNOWN_NONCONVERGENT <- c("r_AI_index-r_Clean_index-cpi_tech_g-ppi_infra_g-epu-gpr_p1_H10_W60_tau0.1",
                         "r_XLK-r_Clean_index-cpi_tech_g-ppi_broad_g-epu-gpr_p2_H10_W60_tau0.5")
MAX_RUN_MINUTES <- 15     # a single QVAR run taking longer is stopped (then retried with method "br")
QUANTILE_GRID_FIGURE <- TRUE   # 19-quantile heatmap for Figure 2 (slower)
N_BOOT         <- 2000    # bootstrap replications for Sharpe-ratio CIs
set.seed(20261215)

## Baseline model settings
QVAR_TAUS   <- c(0.05, 0.10, 0.50, 0.90, 0.95)
QVAR_NLAG   <- 1          # p = 1 chosen by AIC, HQ, SC and FPE
QVAR_H      <- 10
QVAR_WINDOW <- 60
ROLL_WINDOW <- 36
EVENT_DATES  <- as.Date(c("2020-03-01", "2022-01-01", "2022-10-01", "2023-01-01"))
EVENT_LABELS <- c("COVID/chip shortage", "Rate-hike cycle", "Export controls", "AI capex surge")
FREQ_CUTOFF  <- as.Date("2022-06-01")

## -------------------------------------------------------------------------
## 0.1 PACKAGES
## -------------------------------------------------------------------------
pkgs <- c("xts", "zoo", "quantmod", "ggplot2", "patchwork", "sandwich", "lmtest",
          "strucchange", "quantreg", "tseries", "moments", "readxl", "vars",
          "officer", "flextable", "png")
new_pkgs <- pkgs[!(pkgs %in% rownames(installed.packages()))]
if (length(new_pkgs)) install.packages(new_pkgs)
if (!("ConnectednessApproach" %in% rownames(installed.packages()))) {
  ok <- tryCatch({ install.packages("ConnectednessApproach"); TRUE }, error = function(e) FALSE)
  if (!ok || !("ConnectednessApproach" %in% rownames(installed.packages()))) {
    if (!("remotes" %in% rownames(installed.packages()))) install.packages("remotes")
    remotes::install_github("GabauerDavid/ConnectednessApproach")
  }
}
if (nzchar(FRED_API_KEY) && !("fredr" %in% rownames(installed.packages()))) install.packages("fredr")

suppressPackageStartupMessages({
  library(xts); library(zoo); library(ggplot2); library(patchwork)
  library(sandwich); library(lmtest); library(strucchange); library(quantreg)
  library(ConnectednessApproach)
})
## tseries, moments, readxl, vars, quantmod are called with pkg:: to avoid masking
## (moments::kurtosis returns raw kurtosis; excess kurtosis = kurtosis - 3).

## -------------------------------------------------------------------------
## 0.2 FOLDERS AND HELPERS
## -------------------------------------------------------------------------
SECTIONS <- c("00_data", "01_descriptives", "02_qvar", "03_frequency", "04_breaks",
              "05_dependence", "06_portfolio", "07_granger", "08_headline_inflation",
              "09_proxies", "10_sensitivity", "11_predictive")
DIR_RAW  <- file.path(ROOT, "data", "raw")
DIR_DATA <- file.path(ROOT, "data")
dir.create(DIR_RAW, recursive = TRUE, showWarnings = FALSE)
for (s in SECTIONS) {
  dir.create(file.path(DET, "tables", s),  recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(DET, "figures", s), recursive = TRUE, showWarnings = FALSE)
}
LOG_FILE <- file.path(OUTROOT, "KEY_RESULTS.txt")
cat("TECHFLATION - KEY RESULTS (replication script)\nRun started: ", format(Sys.time()), "\nProject folder: ", ROOT, "\n\n", file = LOG_FILE)

note <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}
header <- function(txt) note("\n==== ", txt, " ", strrep("=", max(3, 70 - nchar(txt))))
save_tab <- function(df, sec, name) {
  df <- as.data.frame(df)
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], function(v) signif(v, 6))
  write.csv(df, file.path(DET, "tables", sec, name), row.names = FALSE)
}
save_fig <- function(p, sec, name, w = 10, h = 6) {
  ggsave(file.path(DET, "figures", sec, name), p, width = w, height = h, dpi = 200, bg = "white")
}
stars <- function(p) ifelse(is.na(p), "", ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.10, "*", ""))))
fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
month_floor <- function(d) as.Date(format(as.Date(d), "%Y-%m-01"))
quiet <- function(expr) suppressMessages(suppressWarnings(expr))

## Labels used in every table and figure
LABELS <- c(r_AI_index = "AI", r_Clean_index = "Clean", cpi_tech_g = "CPI-tech",
            ppi_broad_g = "PPI-tech", epu = "EPU", gpr = "GPR",
            cpi_head_g = "CPI-headline", ppi_head_g = "PPI-headline",
            cpi_tech_orth = "CPI-tech (orth.)", ppi_broad_orth = "PPI-tech (orth.)",
            ppi_infra_g = "PPI-IT infrastructure", ppi_semi_g = "PPI-semiconductors",
            ppi_comp_g = "PPI-computers", ppi_elec_g = "PPI-industrial electricity",
            ppi_metal_g = "PPI-nonferrous metals", ppi_composite = "PPI composite (PC1)",
            r_GSPC = "S&P 500", r_IEF = "Treasuries", r_GLD = "Gold", r_USO = "Oil",
            r_QQQ = "QQQ (Nasdaq-100)", r_XLK = "XLK (tech sector)", r_SOXX = "SOXX (semiconductors)")
lab <- function(x) ifelse(x %in% names(LABELS), LABELS[x], x)

## Newey-West HAC test of a mean (used throughout)
## Default lag: Newey-West (1994) rule of thumb floor(4 * (n/100)^(2/9)).
nw_lag <- function(n) max(1, floor(4 * (n / 100)^(2 / 9)))
hac_mean_test <- function(d, lag = NULL) {
  d <- d[!is.na(d)]
  fit <- lm(d ~ 1)
  if (is.null(lag)) lag <- nw_lag(length(d))
  vc <- NeweyWest(fit, lag = min(lag, length(d) - 1), prewhite = FALSE, adjust = TRUE)
  se <- sqrt(vc[1, 1]); est <- unname(coef(fit)[1])
  data.frame(mean = est, hac_se = se, t_stat = est / se,
             p_value = 2 * pt(-abs(est / se), df = length(d) - 1), n = length(d))
}
## HAC coefficient table for an lm fit
hac_coefs <- function(fit, lag = NULL) {
  n <- length(residuals(fit))
  if (is.null(lag)) lag <- nw_lag(n)
  vc <- NeweyWest(fit, lag = min(lag, n - 1), prewhite = FALSE, adjust = TRUE)
  ct <- coeftest(fit, vcov. = vc)
  data.frame(term = rownames(ct), estimate = ct[, 1], hac_se = ct[, 2],
             t_stat = ct[, 3], p_value = ct[, 4], row.names = NULL)
}
hac_vcov <- function(fit, lag = NULL) {
  n <- length(residuals(fit)); if (is.null(lag)) lag <- nw_lag(n)
  NeweyWest(fit, lag = min(lag, n - 1), prewhite = FALSE, adjust = TRUE)
}
FIGS <- list()   # plot objects and data re-used for the numbered figures (Part III)

## -------------------------------------------------------------------------
## 1. DATA ACQUISITION (raw files are cached in data/raw)
## -------------------------------------------------------------------------
header("1. DATA")

with_retry <- function(fun, what, tries = 3) {
  for (i in seq_len(tries)) {
    out <- tryCatch(fun(), error = function(e) e)
    if (!inherits(out, "error")) return(out)
    message("  attempt ", i, " failed for ", what, ": ", conditionMessage(out))
    Sys.sleep(2 * i)
  }
  NULL
}
## Read a cached raw file, or fetch it and cache it. Returns NULL if unavailable.
cached <- function(file, fetch_fun, required = TRUE) {
  path <- file.path(DIR_RAW, file)
  if (!FORCE_DOWNLOAD && file.exists(path)) {
    out <- read.csv(path, stringsAsFactors = FALSE)
  } else {
    out <- with_retry(fetch_fun, file)
    if (is.null(out) || nrow(out) == 0) {
      if (file.exists(path)) {
        message("  download failed, using older cached copy of ", file)
        out <- read.csv(path, stringsAsFactors = FALSE)
      } else if (required) {
        stop("Could not obtain ", file, ". Check the internet connection, or place the file in ",
             DIR_RAW, " (columns: date,value) and run again.")
      } else {
        message("  optional series ", file, " unavailable; analyses that use it are skipped.")
        return(NULL)
      }
    } else {
      write.csv(out, path, row.names = FALSE)
    }
  }
  out$date <- as.Date(out$date)
  out
}

## FRED: public CSV endpoint (no key) or fredr if a key is supplied
fred_fetch <- function(id) {
  if (nzchar(FRED_API_KEY)) {
    fredr::fredr_set_key(FRED_API_KEY)
    d <- fredr::fredr(series_id = id, observation_start = as.Date("1990-01-01"))
    out <- data.frame(date = as.Date(d$date), value = as.numeric(d$value))
  } else {
    tmp <- tempfile(fileext = ".csv")
    utils::download.file(paste0("https://fred.stlouisfed.org/graph/fredgraph.csv?id=", id),
                         tmp, mode = "wb", quiet = TRUE)
    d <- utils::read.csv(tmp, stringsAsFactors = FALSE, na.strings = c(".", "", "NA"))
    out <- data.frame(date = as.Date(d[[1]]), value = suppressWarnings(as.numeric(d[[2]])))
  }
  out[!is.na(out$date) & out$date >= as.Date("1990-01-01"), ]
}
get_fred <- function(id, required = TRUE) cached(paste0("fred_", id, ".csv"), function() fred_fetch(id), required)

## Yahoo Finance daily adjusted close
yahoo_fetch <- function(tk) {
  x <- quantmod::getSymbols(tk, src = "yahoo", from = "1999-01-01", to = Sys.Date() + 1,
                            auto.assign = FALSE, warnings = FALSE)
  data.frame(date = as.Date(index(x)), value = as.numeric(quantmod::Ad(x)))
}

ai_tickers    <- c("NVDA", "MSFT", "GOOGL", "AMZN", "META", "AVGO")
clean_tickers <- c("ICLN", "TAN", "FSLR", "ENPH", "NEE")
control_tk    <- c(GSPC = "^GSPC", IEF = "IEF", GLD = "GLD", USO = "USO")
all_tk <- c(setNames(ai_tickers, ai_tickers), setNames(clean_tickers, clean_tickers), control_tk)

px_daily <- lapply(names(all_tk), function(nm) {
  d <- cached(paste0("yahoo_", nm, ".csv"), function() yahoo_fetch(all_tk[[nm]]))
  d[!is.na(d$value) & d$value > 0, ]
})
names(px_daily) <- names(all_tk)

## Month-end prices; the current (incomplete) month is dropped
current_month <- month_floor(Sys.Date())
month_end_price <- function(d) {
  d$month <- month_floor(d$date)
  d <- d[order(d$date), ]
  last <- d[!duplicated(d$month, fromLast = TRUE), c("month", "value")]
  last[last$month < current_month, ]
}
monthly_px <- Reduce(function(a, b) merge(a, b, by = "month", all = TRUE),
                     lapply(names(px_daily), function(nm) {
                       m <- month_end_price(px_daily[[nm]]); names(m)[2] <- nm; m }))
monthly_px <- monthly_px[order(monthly_px$month), ]

## Simple monthly returns of each name (NA unless priced at both month ends)
simple_ret <- function(p) c(NA, p[-1] / p[-length(p)] - 1)
ret_simple <- as.data.frame(lapply(monthly_px[, -1], simple_ret))
ret_simple$month <- monthly_px$month

## Index construction: equal-weighted average of constituent returns,
## rebalanced monthly over the names that trade in that month.
ew_index <- function(tks) {
  R <- as.matrix(ret_simple[, tks])
  n <- rowSums(!is.na(R))
  ew <- ifelse(n > 0, rowMeans(R, na.rm = TRUE), NA)
  list(logret = 100 * log(1 + ew), n = n)
}
ai_ew <- ew_index(ai_tickers); clean_ew <- ew_index(clean_tickers)

## Alternative construction (robustness, Appendix Table A2): each name normalised
## to 100 at its own first date, then price levels averaged.
normprice_index <- function(tks) {
  d <- Reduce(function(a, b) merge(a, b, by = "date", all = TRUE),
              lapply(tks, function(t) { x <- px_daily[[t]][, c("date", "value")]; names(x)[2] <- t; x }))
  d <- d[order(d$date), ]
  norm <- sapply(tks, function(t) { x <- d[[t]]; x / x[which(!is.na(x))[1]] * 100 })
  lvl <- data.frame(date = d$date, value = rowMeans(norm, na.rm = TRUE))
  m <- month_end_price(lvl)
  data.frame(month = m$month, logret = c(NA, 100 * diff(log(m$value))))
}
ai_np <- normprice_index(ai_tickers); clean_np <- normprice_index(clean_tickers)

eq <- data.frame(date = monthly_px$month,
                 r_AI_index = ai_ew$logret, r_Clean_index = clean_ew$logret,
                 n_AI = ai_ew$n, n_Clean = clean_ew$n)
for (nm in names(control_tk)) eq[[paste0("r_", nm)]] <- 100 * log(1 + ret_simple[[nm]])
eq <- merge(eq, setNames(ai_np, c("date", "r_AI_normprice")), by = "date", all.x = TRUE)
eq <- merge(eq, setNames(clean_np, c("date", "r_Clean_normprice")), by = "date", all.x = TRUE)

## ---- FRED macro series -----------------------------------------------------
fred_ids <- c(cpi_tech = "CUSR0000SEEE",      # CPI: IT hardware & services (SA)
              ppi_broad = "PCU51825182",      # PPI: data processing & related services
              ppi_infra = "PCU5182105182105", # PPI: IT infrastructure provisioning
              cpi_head = "CPIAUCSL",          # headline CPI (SA)
              ppi_head = "PPIACO",            # PPI all commodities (headline producer prices)
              ppi_semi = "PCU334413334413",   # PPI: semiconductor & related devices
              ppi_comp = "PCU334111334111",   # PPI: electronic computers
              ppi_elec = "WPU0543",           # PPI: industrial electric power
              ppi_metal = "WPU1022",          # PPI: primary nonferrous metals
              fedfunds = "FEDFUNDS", gs2 = "GS2", tb3ms = "TB3MS")
required_ids <- c("cpi_tech", "ppi_broad", "tb3ms")
fred <- lapply(names(fred_ids), function(nm) get_fred(fred_ids[[nm]], required = nm %in% required_ids))
names(fred) <- names(fred_ids)
vix_daily <- get_fred("VIXCLS", required = FALSE)

## Fill isolated interior gaps in price levels by log-linear interpolation
## (e.g., BLS did not publish October 2025 CPI because of the government shutdown).
filled_log <- data.frame(series = character(), date = as.Date(character()))
to_monthly_level <- function(d, nm, interpolate = TRUE) {
  d$date <- month_floor(d$date)
  d <- aggregate(value ~ date, data = d, FUN = mean, na.action = na.pass)
  grid <- data.frame(date = seq(min(d$date), max(d$date), by = "month"))
  d <- merge(grid, d, by = "date", all.x = TRUE)
  ok <- which(!is.na(d$value))
  if (interpolate && length(ok) >= 2) {
    inside <- min(ok):max(ok)
    miss <- inside[is.na(d$value[inside])]
    if (length(miss)) {
      filled_log <<- rbind(filled_log, data.frame(series = nm, date = d$date[miss]))
      d$value[inside] <- exp(zoo::na.approx(log(d$value[inside])))
    }
    d <- d[inside, ]
  }
  d
}
growth <- function(d) data.frame(date = d$date, g = c(NA, 100 * diff(log(d$value))))

macro <- data.frame(date = seq(as.Date("1990-01-01"), current_month, by = "month"))
add_col <- function(df, new, name) { names(new)[2] <- name; merge(df, new, by = "date", all.x = TRUE) }
for (nm in c("cpi_tech", "ppi_broad", "ppi_infra", "cpi_head", "ppi_head",
             "ppi_semi", "ppi_comp", "ppi_elec", "ppi_metal")) {
  if (!is.null(fred[[nm]])) macro <- add_col(macro, growth(to_monthly_level(fred[[nm]], nm)), paste0(nm, "_g"))
}
for (nm in c("fedfunds", "gs2", "tb3ms")) {
  if (!is.null(fred[[nm]])) macro <- add_col(macro, to_monthly_level(fred[[nm]], nm, interpolate = FALSE), nm)
}
if (!is.null(vix_daily)) {
  v <- vix_daily[!is.na(vix_daily$value), ]
  v$date <- month_floor(v$date)
  v <- aggregate(value ~ date, data = v, FUN = mean)
  macro <- add_col(macro, v, "vix")
}

## ---- EPU (Baker-Bloom-Davis) -------------------------------------------------
epu_fetch <- function() {
  tmp <- tempfile(fileext = ".csv")
  utils::download.file("https://www.policyuncertainty.com/media/US_Policy_Uncertainty_Data.csv",
                       tmp, mode = "wb", quiet = TRUE)
  e <- utils::read.csv(tmp, stringsAsFactors = FALSE)
  e$Year <- suppressWarnings(as.integer(e$Year)); e$Month <- suppressWarnings(as.integer(e$Month))
  e <- e[!is.na(e$Year) & !is.na(e$Month), ]
  data.frame(date = as.Date(sprintf("%d-%02d-01", e$Year, e$Month)),
             value = suppressWarnings(as.numeric(e$News_Based_Policy_Uncert_Index)))
}
epu_site <- cached("epu_policyuncertainty.csv", epu_fetch, required = FALSE)
epu_fred <- get_fred("USEPUINDXM", required = FALSE)
epu <- epu_site
if (is.null(epu) || (!is.null(epu_fred) && max(epu$date[!is.na(epu$value)]) < max(epu_fred$date[!is.na(epu_fred$value)]))) {
  if (is.null(epu_fred)) stop("EPU could not be obtained from either source.")
  note("NOTE: EPU taken from FRED (USEPUINDXM) because the policyuncertainty.com file ",
       if (is.null(epu)) "was unavailable." else "ends earlier.")
  epu <- epu_fred
} else note("EPU source: policyuncertainty.com (News_Based_Policy_Uncert_Index), as in the paper.")
macro <- add_col(macro, epu[, c("date", "value")], "epu")

## ---- GPR (Caldara-Iacoviello, historical index) ------------------------------
gpr_fetch <- function() {
  tmp <- tempfile(fileext = ".xls")
  utils::download.file("https://www.matteoiacoviello.com/gpr_files/data_gpr_export.xls",
                       tmp, mode = "wb", quiet = TRUE)
  g <- readxl::read_excel(tmp)
  data.frame(date = as.Date(g$month), value = as.numeric(g$GPRH))
}
gpr <- cached("gpr_historical.csv", gpr_fetch, required = TRUE)
macro <- add_col(macro, gpr, "gpr")

## ---- GSCPI (NY Fed), optional control -------------------------------------
gscpi_fetch <- function() {
  manual <- file.path(DIR_RAW, "gscpi_manual.csv")
  if (file.exists(manual)) { m <- read.csv(manual); return(data.frame(date = as.Date(m[[1]]), value = as.numeric(m[[2]]))) }
  tmp <- tempfile(fileext = ".xlsx")
  utils::download.file("https://www.newyorkfed.org/medialibrary/research/interactives/gscpi/downloads/gscpi_data.xlsx",
                       tmp, mode = "wb", quiet = TRUE)
  for (sh in readxl::excel_sheets(tmp)) {
    g <- as.data.frame(readxl::read_excel(tmp, sheet = sh, col_names = FALSE))
    if (ncol(g) < 2) next
    d1 <- suppressWarnings(as.Date(as.numeric(g[[1]]), origin = "1899-12-30"))
    d2 <- suppressWarnings(as.Date(as.character(g[[1]]), format = "%d-%b-%Y"))
    d3 <- suppressWarnings(as.Date(substr(as.character(g[[1]]), 1, 10)))
    dd <- d1; dd[is.na(dd)] <- d2[is.na(dd)]; dd[is.na(dd)] <- d3[is.na(dd)]
    val <- suppressWarnings(as.numeric(g[[2]]))
    ok <- !is.na(dd) & !is.na(val)
    if (sum(ok) > 100) return(data.frame(date = month_floor(dd[ok]), value = val[ok]))
  }
  stop("GSCPI layout not recognised; save it as data/raw/gscpi_manual.csv (date,value)")
}
gscpi <- cached("gscpi.csv", gscpi_fetch, required = FALSE)
if (!is.null(gscpi)) macro <- add_col(macro, aggregate(value ~ date, data = transform(gscpi, date = month_floor(date)), FUN = mean), "gscpi")

## ---- Fama-French 3 factors + momentum, optional controls -------------------
ff_fetch_one <- function(zipname) {
  tmpz <- tempfile(fileext = ".zip"); exdir <- tempfile()
  utils::download.file(paste0("https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/", zipname),
                       tmpz, mode = "wb", quiet = TRUE)
  f <- utils::unzip(tmpz, exdir = exdir)
  lines <- readLines(f[1], warn = FALSE)
  hdr <- grep("^\\s*,", lines)[1]
  cols <- trimws(strsplit(lines[hdr], ",")[[1]])[-1]
  rows <- grep("^\\s*[0-9]{6}\\s*,", lines, value = TRUE)
  rows <- rows[seq_len(min(length(rows), which(diff(as.integer(substr(trimws(rows), 1, 6))) < 0)[1], na.rm = TRUE))]
  m <- do.call(rbind, lapply(strsplit(rows, ","), function(z) as.numeric(trimws(z))))
  out <- data.frame(date = as.Date(sprintf("%s-%s-01", substr(m[, 1], 1, 4), substr(m[, 1], 5, 6))), m[, -1, drop = FALSE])
  names(out) <- c("date", make.names(cols)[seq_len(ncol(out) - 1)])
  out
}
ff_fetch <- function() {
  a <- ff_fetch_one("F-F_Research_Data_Factors_CSV.zip")
  b <- ff_fetch_one("F-F_Momentum_Factor_CSV.zip")
  names(b)[2] <- "Mom"
  merge(a, b[, c("date", "Mom")], by = "date")
}
ff <- cached("ff_factors.csv", ff_fetch, required = FALSE)
if (!is.null(ff)) {
  ff <- ff[, intersect(c("date", "Mkt.RF", "SMB", "HML", "Mom"), names(ff))]
  names(ff) <- c("date", paste0("ff_", names(ff)[-1]))
  macro <- merge(macro, ff, by = "date", all.x = TRUE)
}

if (nrow(filled_log)) {
  save_tab(filled_log, "00_data", "D1_interpolated_missing_values.csv")
  note("Interpolated (log-linear) missing price levels: ",
       paste(unique(paste0(filled_log$series, " ", format(filled_log$date, "%Y-%m"))), collapse = "; "))
}

## -------------------------------------------------------------------------
## 2. MASTER DATASET
## -------------------------------------------------------------------------
full <- merge(eq, macro, by = "date", all = TRUE)
full <- full[full$date >= SAMPLE_START, ]
CORE <- c("r_AI_index", "r_Clean_index", "r_GSPC", "r_IEF", "r_GLD", "r_USO",
          "cpi_tech_g", "ppi_broad_g", "epu", "gpr")
complete_core <- complete.cases(full[, CORE])
last_core <- max(full$date[complete_core])
if (!is.null(SAMPLE_END)) last_core <- min(last_core, SAMPLE_END)
full <- full[full$date <= last_core, ]
if (any(!complete.cases(full[, CORE]))) {
  gaps <- full$date[!complete.cases(full[, CORE])]
  stop("Core series have internal gaps at: ", paste(format(gaps, "%Y-%m"), collapse = ", "),
       ". Inspect data/raw before continuing.")
}
## derived controls
full$rf      <- if ("tb3ms" %in% names(full)) full$tb3ms / 12 else 0   # monthly %, approx.
full$d_fedfunds <- c(NA, diff(full$fedfunds))
full$d_gs2   <- if ("gs2" %in% names(full)) c(NA, diff(full$gs2)) else NA
full$d_vix   <- if ("vix" %in% names(full)) c(NA, diff(log(full$vix)) * 100) else NA
master <- full

N <- nrow(master)
note("Sample: ", format(min(master$date), "%b %Y"), " to ", format(max(master$date), "%b %Y"),
     " (", N, " monthly observations).")
avail <- sapply(setdiff(names(master), "date"), function(v) {
  ok <- master$date[!is.na(master[[v]])]
  if (length(ok)) paste(format(min(ok), "%Y-%m"), format(max(ok), "%Y-%m"), sep = " to ") else "not available"
})
save_tab(data.frame(variable = names(avail), coverage = avail), "00_data", "D2_series_coverage.csv")

## ---- Index construction: equal-weighted returns vs normalised prices ------------
idx_cmp <- master[, c("date", "r_AI_index", "r_AI_normprice", "r_Clean_index", "r_Clean_normprice", "n_AI", "n_Clean")]
idx_cmp$diff_AI <- idx_cmp$r_AI_index - idx_cmp$r_AI_normprice
idx_cmp$diff_Clean <- idx_cmp$r_Clean_index - idx_cmp$r_Clean_normprice
save_tab(idx_cmp, "00_data", "D3_index_constructions_monthly.csv")
top_diff <- idx_cmp[order(-pmax(abs(idx_cmp$diff_AI), abs(idx_cmp$diff_Clean), na.rm = TRUE)), ][1:12, ]
save_tab(top_diff, "00_data", "D4_index_largest_differences.csv")
idx_sum <- data.frame(
  index = c("AI", "Clean"),
  corr_EW_normprice = c(cor(idx_cmp$r_AI_index, idx_cmp$r_AI_normprice, use = "complete.obs"),
                        cor(idx_cmp$r_Clean_index, idx_cmp$r_Clean_normprice, use = "complete.obs")),
  mean_EW = c(mean(idx_cmp$r_AI_index), mean(idx_cmp$r_Clean_index)),
  mean_normprice = c(mean(idx_cmp$r_AI_normprice, na.rm = TRUE), mean(idx_cmp$r_Clean_normprice, na.rm = TRUE)),
  sd_EW = c(sd(idx_cmp$r_AI_index), sd(idx_cmp$r_Clean_index)),
  sd_normprice = c(sd(idx_cmp$r_AI_normprice, na.rm = TRUE), sd(idx_cmp$r_Clean_normprice, na.rm = TRUE)),
  max_abs_monthly_diff = c(max(abs(idx_cmp$diff_AI), na.rm = TRUE), max(abs(idx_cmp$diff_Clean), na.rm = TRUE)))
save_tab(idx_sum, "00_data", "D5_index_constructions_summary.csv")
note("Index check: corr(EW returns, normalised prices) AI = ", fmt(idx_sum$corr_EW_normprice[1]), ", Clean = ",
     fmt(idx_sum$corr_EW_normprice[2]), ". Largest monthly gap AI = ", fmt(idx_sum$max_abs_monthly_diff[1], 2),
     " pp (", format(idx_cmp$date[which.max(abs(idx_cmp$diff_AI))], "%Y-%m"), ").")
cmp_long <- rbind(
  data.frame(date = idx_cmp$date, index = "AI", method = "Equal-weighted returns", cum = cumsum(idx_cmp$r_AI_index)),
  data.frame(date = idx_cmp$date, index = "AI", method = "Average of normalised prices", cum = cumsum(ifelse(is.na(idx_cmp$r_AI_normprice), 0, idx_cmp$r_AI_normprice))),
  data.frame(date = idx_cmp$date, index = "Clean", method = "Equal-weighted returns", cum = cumsum(idx_cmp$r_Clean_index)),
  data.frame(date = idx_cmp$date, index = "Clean", method = "Average of normalised prices", cum = cumsum(ifelse(is.na(idx_cmp$r_Clean_normprice), 0, idx_cmp$r_Clean_normprice))))
p <- ggplot(cmp_long, aes(date, cum, colour = method)) + geom_line() + facet_wrap(~index, scales = "free_y") +
  labs(x = NULL, y = "Cumulative log return (%)", colour = NULL, title = "Index construction: equal-weighted returns vs average of normalised prices") +
  theme_minimal() + theme(legend.position = "bottom")
save_fig(p, "00_data", "FigD1_index_constructions.png", 12, 5)
cons <- rbind(data.frame(date = master$date, index = "AI", n = master$n_AI),
              data.frame(date = master$date, index = "Clean", n = master$n_Clean))
save_fig(ggplot(cons, aes(date, n, colour = index)) + geom_step() + theme_minimal() +
           labs(x = NULL, y = "Number of constituents", colour = NULL), "00_data", "FigD2_constituent_count.png", 10, 4)

xts_of <- function(vars, df = master) {
  d <- df[complete.cases(df[, vars]), c("date", vars)]
  xts(as.matrix(d[, vars]), order.by = d$date)
}

## -------------------------------------------------------------------------
## 3. DESCRIPTIVE STATISTICS AND UNIT ROOTS (Table 1)
## -------------------------------------------------------------------------
header("3. DESCRIPTIVES")
desc_vars <- c(CORE, intersect(c("ppi_infra_g", "cpi_head_g", "ppi_head_g", "ppi_semi_g", "ppi_comp_g",
                                 "ppi_elec_g", "ppi_metal_g"), names(master)))
desc_row <- function(v) {
  x <- master[[v]]; x <- x[!is.na(x)]
  jb <- tseries::jarque.bera.test(x)
  pp <- quiet(tseries::pp.test(x))
  adf <- quiet(tseries::adf.test(x))
  kp <- quiet(tseries::kpss.test(x, null = "Level"))
  data.frame(variable = v, label = lab(v), n = length(x), mean = mean(x), median = median(x),
             sd = sd(x), min = min(x), max = max(x), skewness = moments::skewness(x),
             excess_kurtosis = moments::kurtosis(x) - 3,
             JB = unname(jb$statistic), JB_p = jb$p.value,
             PP_Zalpha = unname(pp$statistic), PP_p = pp$p.value,
             ADF = unname(adf$statistic), ADF_p = adf$p.value,
             KPSS = unname(kp$statistic), KPSS_p = kp$p.value)
}
table1 <- do.call(rbind, lapply(desc_vars, desc_row))
save_tab(table1, "01_descriptives", "descriptives_unitroot.csv")
note("Excess kurtosis (positive = fatter tails than normal): ",
     paste0(table1$label[1:6], " ", fmt(table1$excess_kurtosis[1:6], 2), collapse = ", "))

lng <- function(vars) do.call(rbind, lapply(vars, function(v) data.frame(date = master$date, series = lab(v), value = master[[v]])))
p1a <- ggplot(lng(c("cpi_tech_g", "ppi_broad_g")), aes(date, value, colour = series)) + geom_line() +
  labs(title = "Techflation growth (% m/m)", x = NULL, y = NULL, colour = NULL) + theme_minimal()
p1b <- ggplot(lng(c("epu", "gpr")), aes(date, value, colour = series)) + geom_line() +
  labs(title = "Uncertainty indices", x = NULL, y = NULL, colour = NULL) + theme_minimal()
p1c <- ggplot(lng(c("r_AI_index", "r_Clean_index")), aes(date, value, colour = series)) + geom_line() +
  labs(title = "AI and Clean returns (% log, monthly)", x = NULL, y = NULL, colour = NULL) + theme_minimal()
save_fig(p1a / p1b / p1c, "01_descriptives", "raw_series.png", 12, 10)
FIGS$p1a <- p1a; FIGS$p1b <- p1b; FIGS$p1c <- p1c

## -------------------------------------------------------------------------
## 4. QVAR CONNECTEDNESS
## -------------------------------------------------------------------------
header("4. QVAR CONNECTEDNESS")
QVARS <- c("r_AI_index", "r_Clean_index", "cpi_tech_g", "ppi_broad_g", "epu", "gpr")

## Each QVAR run is executed in a SEPARATE R process so it can be killed if
## quantreg's compiled "fn" routine fails to converge. If "fn" times out, the run
## is repeated with "br"; the method used is logged in _cache/methods_used.csv.
## Finished runs are saved in final_analysis/_cache and re-used on later runs.
CACHE <- file.path(OUTROOT, "_cache"); dir.create(CACHE, showWarnings = FALSE)
if (length(CACHE_IMPORT_DIRS)) {
  for (src in CACHE_IMPORT_DIRS) {
    if (!dir.exists(src)) next
    fs <- list.files(src, pattern = "\\.rds$", full.names = TRUE)
    fs <- fs[!file.exists(file.path(CACHE, basename(fs)))]
    if (length(fs)) { file.copy(fs, CACHE); note("Re-used ", length(fs), " QVAR runs from ", src) }
  }
}
WORKER <- file.path(CACHE, "qvar_worker.R")
writeLines(c(
  "a <- commandArgs(trailingOnly = TRUE)",
  ".libPaths(c(strsplit(a[8], '|', fixed = TRUE)[[1]], .libPaths()))",
  "suppressMessages(suppressWarnings({library(zoo); library(xts); library(ConnectednessApproach)}))",
  "dat <- readRDS(a[1]); w <- suppressWarnings(as.numeric(a[6])); if (is.na(w)) w <- NULL",
  "res <- suppressMessages(suppressWarnings(ConnectednessApproach(dat, model = 'QVAR', connectedness = 'Time',",
  "  nlag = as.numeric(a[4]), nfore = as.numeric(a[5]), window.size = w,",
  "  VAR_config = list(QVAR = list(tau = as.numeric(a[3]), method = a[7])))))",
  "saveRDS(res, a[2])"), WORKER)
R_BIN <- if (.Platform$OS.type == "windows") file.path(R.home("bin"), "Rterm.exe") else file.path(R.home("bin"), "R")
METHOD_LOG <- file.path(CACHE, "methods_used.csv")
run_qvar <- function(dat, tau, nlag = QVAR_NLAG, H = QVAR_H, window = QVAR_WINDOW) {
  wtxt <- if (is.null(window)) "NA" else as.character(window)
  key <- paste0(paste(colnames(dat), collapse = "-"), "_p", nlag, "_H", H, "_W", wtxt, "_tau", tau)
  f <- file.path(CACHE, paste0(gsub("[^A-Za-z0-9_.-]", "", key), ".rds"))
  if (file.exists(f)) return(readRDS(f))
  if (!TRY_KNOWN_FAILURES && key %in% KNOWN_NONCONVERGENT) {
    note("SKIPPED (does not converge with either algorithm): ", key)
    return(NULL)
  }
  for (method in c("fn", "br")) {
    cat(format(Sys.time(), "%H:%M:%S"), " QVAR start: ", key, " [", method, "]\n", sep = ""); flush.console()
    t0 <- Sys.time()
    inp <- tempfile(fileext = ".rds"); saveRDS(dat, inp)
    suppressWarnings(system2(R_BIN,
                             args = c("--no-save", "--no-restore", "--slave", "-f", shQuote(WORKER), "--args",
                                      shQuote(inp), shQuote(f), tau, nlag, H, wtxt, method, shQuote(paste(.libPaths(), collapse = "|"))),
                             stdout = FALSE, stderr = FALSE, timeout = round(60 * MAX_RUN_MINUTES)))
    unlink(inp)
    secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
    if (file.exists(f)) {
      cat(format(Sys.time(), "%H:%M:%S"), "   done in ", secs, " s\n", sep = ""); flush.console()
      write.table(data.frame(run = key, method = method, seconds = secs), METHOD_LOG, sep = ",", row.names = FALSE,
                  col.names = !file.exists(METHOD_LOG), append = file.exists(METHOD_LOG))
      if (method == "br") note("NOTE: ", key, " estimated with method 'br' because 'fn' did not finish.")
      return(readRDS(f))
    }
    note("RUN FAILED/STOPPED with method '", method, "': ", key, " after ", secs, " s")
  }
  NULL
}
## all quantiles of one system; NULL if any run failed
qvar_runs <- function(dat, nlag = QVAR_NLAG, H = QVAR_H, window = QVAR_WINDOW) {
  res <- lapply(QVAR_TAUS, function(tau) run_qvar(dat, tau, nlag, H, window))
  if (any(vapply(res, is.null, logical(1)))) NULL else res
}
## Direction convention of the package: CT[i, j] is the share of i's forecast
## error variance due to shocks in j (j -> i). NPDC[i, j] = CT[i, j] - CT[j, i],
## so NPDC[i, j] > 0 means j is a NET TRANSMITTER to i. Pairs are stored
## explicitly as transmitter -> receiver and verified against NET (= TO - FROM).
tidy_npdc <- function(res) {
  avg <- apply(res$NPDC, c(1, 2), mean, na.rm = TRUE)    # avg[i, j]
  out <- expand.grid(receiver = rownames(avg), transmitter = colnames(avg), stringsAsFactors = FALSE)
  out$net_to <- mapply(function(r, t) avg[r, t], out$receiver, out$transmitter)  # t -> r
  out <- out[out$receiver != out$transmitter, c("transmitter", "receiver", "net_to")]
  ## check: summing net_to over receivers gives each variable's average NET
  chk <- tapply(out$net_to, out$transmitter, sum)
  net_avg <- colMeans(res$NET, na.rm = TRUE)
  stopifnot(max(abs(as.numeric(chk[names(net_avg)]) - as.numeric(net_avg))) < 1e-8)
  out
}
summarise_qvar <- function(res_list, taus) {
  tci <- data.frame(tau = taus, TCI = sapply(res_list, function(r) mean(r$TCI, na.rm = TRUE)))
  net <- do.call(rbind, lapply(seq_along(taus), function(i)
    data.frame(tau = taus[i], variable = colnames(res_list[[i]]$NET),
               NET = colMeans(res_list[[i]]$NET, na.rm = TRUE),
               TO = colMeans(res_list[[i]]$TO, na.rm = TRUE),
               FROM = colMeans(res_list[[i]]$FROM, na.rm = TRUE))))
  npdc <- do.call(rbind, lapply(seq_along(taus), function(i) cbind(tau = taus[i], tidy_npdc(res_list[[i]]))))
  list(tci = tci, net = net, npdc = npdc)
}
tci_series <- function(res_list, taus) do.call(rbind, lapply(seq_along(taus), function(i)
  data.frame(date = as.Date(rownames(res_list[[i]]$TCI)), tau = taus[i], TCI = as.numeric(res_list[[i]]$TCI))))

qdat <- xts_of(QVARS)
qvar_base <- qvar_runs(qdat)
if (is.null(qvar_base)) stop("Baseline QVAR could not be estimated; see KEY_RESULTS.txt")
note("QVAR lag length used throughout: p = ", QVAR_NLAG)
qsum <- summarise_qvar(qvar_base, QVAR_TAUS)
save_tab(qsum$tci, "02_qvar", "qvar_TCI_by_quantile.csv")
save_tab(qsum$net, "02_qvar", "qvar_NET_TO_FROM_by_quantile.csv")
npdc_wide <- reshape(qsum$npdc, idvar = c("transmitter", "receiver"), timevar = "tau", direction = "wide")
npdc_wide$transmitter_label <- lab(npdc_wide$transmitter); npdc_wide$receiver_label <- lab(npdc_wide$receiver)
save_tab(npdc_wide, "02_qvar", "qvar_net_pairwise_transmitter_to_receiver.csv")
tci_ts <- tci_series(qvar_base, QVAR_TAUS)
save_tab(tci_ts, "02_qvar", "qvar_TCI_time_series_by_quantile.csv")

## Tail-to-median TCI ratio and HAC test of the tail-median gap
med <- qsum$tci$TCI[qsum$tci$tau == 0.5]
ratios <- data.frame(tau = qsum$tci$tau, TCI = qsum$tci$TCI, ratio_to_median = qsum$tci$TCI / med)
gap_tests <- do.call(rbind, lapply(setdiff(QVAR_TAUS, 0.5), function(tau) {
  a <- tci_ts$TCI[tci_ts$tau == tau]; b <- tci_ts$TCI[tci_ts$tau == 0.5]
  cbind(tau = tau, hac_mean_test(a - b, lag = QVAR_WINDOW))
}))
save_tab(merge(ratios, gap_tests, by = "tau", all.x = TRUE), "02_qvar", "qvar_tail_to_median_ratio_and_HAC_test.csv")
note("TCI by quantile: ", paste0("q", qsum$tci$tau, "=", fmt(qsum$tci$TCI, 1), collapse = ", "))
note("Tail/median ratio: lower tail ", fmt(ratios$ratio_to_median[1], 2), " (q0.05), upper tail ",
     fmt(ratios$ratio_to_median[nrow(ratios)], 2), " (q0.95).")
nn <- qsum$net[qsum$net$variable %in% c("r_AI_index", "r_Clean_index"), ]
note("NET (TO - FROM; >0 = net transmitter): ",
     paste0(lab(nn$variable), "@", nn$tau, "=", fmt(nn$NET, 2), collapse = ", "))

## Figure 2: TCI heatmap (time x quantile)
if (QUANTILE_GRID_FIGURE) {
  grid_taus <- round(seq(0.05, 0.95, by = 0.05), 2)
  qgrid <- lapply(grid_taus, function(tau) if (tau %in% QVAR_TAUS) qvar_base[[match(tau, QVAR_TAUS)]] else run_qvar(qdat, tau))
  okg <- !vapply(qgrid, is.null, logical(1))
  heat <- tci_series(qgrid[okg], grid_taus[okg])
  save_tab(aggregate(TCI ~ tau, heat, mean), "02_qvar", "qvar_TCI_19_quantiles.csv")
} else heat <- tci_ts
p2 <- ggplot(heat, aes(date, factor(tau), fill = TCI)) + geom_tile() + scale_fill_viridis_c() +
  labs(x = NULL, y = "Quantile", title = "Total connectedness index by quantile") + theme_minimal()
save_fig(p2, "02_qvar", "qvar_TCI_heatmap.png", 14, 5)
FIGS$heat <- heat; FIGS$npdc <- qsum$npdc

## Figure 3: net pairwise heatmap, rows = transmitter, columns = receiver
plot_npdc_heat <- function(npdc, title) {
  d <- npdc; d$transmitter <- lab(d$transmitter); d$receiver <- lab(d$receiver)
  d$tau <- paste0("q = ", d$tau)
  ggplot(d, aes(receiver, transmitter, fill = net_to)) + geom_tile(colour = "white") +
    geom_text(aes(label = round(net_to, 1)), size = 2.6) +
    scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", midpoint = 0, name = "Net\ntransmission") +
    facet_wrap(~tau, ncol = 3) + labs(x = "Receiver", y = "Transmitter", title = title,
                                      subtitle = "Positive (red): row variable is a net transmitter to the column variable") +
    theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
save_fig(plot_npdc_heat(qsum$npdc, "Average net pairwise directional connectedness"), "02_qvar", "qvar_NPDC_heatmap.png", 14, 9)

## Figure 4: network (ggplot only; arrows from transmitter to receiver)
GROUP <- c(r_AI_index = "Equities", r_Clean_index = "Equities", cpi_tech_g = "Techflation",
           ppi_broad_g = "Techflation", epu = "Macro risk", gpr = "Macro risk")
GCOL <- c(Equities = "#2E8B57", Techflation = "#D2691E", `Macro risk` = "#B22222")
plot_network <- function(npdc, tau, thr = 0.25) {
  nodes <- data.frame(name = QVARS, ang = pi / 2 - 2 * pi * (seq_along(QVARS) - 1) / length(QVARS))
  nodes$x <- cos(nodes$ang); nodes$y <- sin(nodes$ang); nodes$group <- GROUP[nodes$name]
  e <- npdc[npdc$tau == tau & npdc$net_to > thr, ]
  e$x0 <- nodes$x[match(e$transmitter, nodes$name)]; e$y0 <- nodes$y[match(e$transmitter, nodes$name)]
  e$x1 <- nodes$x[match(e$receiver, nodes$name)];    e$y1 <- nodes$y[match(e$receiver, nodes$name)]
  sh <- 0.17
  e$xs <- e$x0 + sh * (e$x1 - e$x0); e$ys <- e$y0 + sh * (e$y1 - e$y0)
  e$xe <- e$x1 - sh * (e$x1 - e$x0); e$ye <- e$y1 - sh * (e$y1 - e$y0)
  e$group <- GROUP[e$transmitter]
  ggplot() +
    geom_curve(data = e, aes(x = xs, y = ys, xend = xe, yend = ye, linewidth = net_to, colour = group),
               curvature = 0.15, alpha = 0.75, arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
    geom_point(data = nodes, aes(x, y, colour = group), size = 15) +
    geom_text(data = nodes, aes(x, y, label = lab(name)), colour = "white", size = 2.6, fontface = "bold") +
    scale_colour_manual(values = GCOL, name = NULL) + scale_linewidth(range = c(0.3, 2.5), guide = "none") +
    coord_equal(xlim = c(-1.3, 1.3), ylim = c(-1.3, 1.3)) + labs(title = paste0("q = ", tau)) +
    theme_void() + theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "bottom")
}
p4 <- wrap_plots(lapply(QVAR_TAUS, function(t) plot_network(qsum$npdc, t)), ncol = 3) +
  plot_layout(guides = "collect") + plot_annotation(title = "Net pairwise directional connectedness (arrow: transmitter -> receiver)")
p4 <- p4 & theme(legend.position = "bottom")
save_fig(p4, "02_qvar", "qvar_network.png", 15, 10)

## Static full-sample QVAR (robustness to rolling-window averaging)
qvar_static <- lapply(QVAR_TAUS, function(tau) run_qvar(qdat, tau, window = NULL))
save_tab(data.frame(tau = QVAR_TAUS, TCI_static = sapply(qvar_static, function(r) if (is.null(r)) NA else as.numeric(r$TCI)),
                    TCI_rolling_avg = qsum$tci$TCI), "02_qvar", "qvar_TCI_static_vs_rolling.csv")

## -------------------------------------------------------------------------
## 5. FREQUENCY CONNECTEDNESS
## -------------------------------------------------------------------------
header("5. FREQUENCY CONNECTEDNESS")
FVARS <- c("r_AI_index", "r_Clean_index", "cpi_tech_g", "ppi_broad_g")
run_freq <- function(dat, nlag = QVAR_NLAG, H = 100, cut = pi / 4, kappa = c(0.99, 0.99),
                     prior = "BayesPrior", partition = NULL) {
  part <- if (is.null(partition)) c(pi + 0.00001, cut, 0) else partition
  quiet(ConnectednessApproach(dat, model = "TVP-VAR", connectedness = "Frequency", nlag = nlag, nfore = H,
                              window.size = NULL,
                              VAR_config = list(TVPVAR = list(kappa1 = kappa[1], kappa2 = kappa[2], prior = prior, gamma = 0.1)),
                              Connectedness_config = list(FrequencyConnectedness = list(partition = part, generalized = TRUE, scenario = "ABS"))))
}
freq_frame <- function(res) {
  tci <- res$TCI
  d <- data.frame(date = as.Date(rownames(tci)), tci, check.names = FALSE)
  nb <- ncol(tci) - 1
  names(d) <- c("date", "Total", if (nb == 2) c("Short", "Long") else paste0("Band", seq_len(nb)))
  d
}
freq_prepost <- function(d, cutoff = FREQ_CUTOFF) {
  d$post <- as.numeric(d$date >= cutoff)
  d$long_share <- if ("Long" %in% names(d)) d$Long / d$Total else NA
  per <- aggregate(. ~ post, data = d[, setdiff(names(d), "date")], FUN = mean)
  tst <- function(v) { f <- lm(d[[v]] ~ d$post); h <- hac_coefs(f, lag = 12); h[2, c("estimate", "p_value")] }
  out <- data.frame(pre_total = per$Total[per$post == 0], post_total = per$Total[per$post == 1])
  if ("Long" %in% names(d)) {
    out <- cbind(out, pre_short = per$Short[per$post == 0], post_short = per$Short[per$post == 1],
                 pre_long = per$Long[per$post == 0], post_long = per$Long[per$post == 1],
                 pre_long_share = per$long_share[per$post == 0], post_long_share = per$long_share[per$post == 1])
    tt <- tst("Total"); ts <- tst("Short"); tl <- tst("Long"); tsh <- tst("long_share")
    out <- cbind(out, p_total_change = tt$p_value, p_short_change = ts$p_value,
                 p_long_change = tl$p_value, p_long_share_change = tsh$p_value)
  }
  out
}
fdat <- xts_of(FVARS)
freq_h10    <- run_freq(fdat, H = 10)       # H = 10: frequency grid of 10 points
freq_main   <- run_freq(fdat, H = 100)      # H = 100: finer frequency grid (package default)
fl <- freq_frame(freq_h10); fm <- freq_frame(freq_main)
FIGS$fl <- fl; FIGS$fm <- fm
## Full-sample split into short-run and long-run connectedness
t5a <- do.call(rbind, lapply(list(list("H = 10", fl), list("H = 100", fm)), function(z) {
  d <- z[[2]]
  data.frame(spec = z[[1]], Total = mean(d$Total), Short = mean(d$Short), Long = mean(d$Long),
             short_share = mean(d$Short / d$Total), long_share = mean(d$Long / d$Total))
}))
save_tab(t5a, "03_frequency", "frequency_full_sample_split.csv")
note("Frequency, full sample: short-run share ", fmt(t5a$short_share[1]), " (H=10), ", fmt(t5a$short_share[2]), " (H=100).")
save_tab(fl, "03_frequency", "frequency_TCI_H10_timeseries.csv")
save_tab(fm, "03_frequency", "frequency_TCI_H100_timeseries.csv")
t3 <- rbind(cbind(spec = "H=10", freq_prepost(fl)), cbind(spec = "H=100", freq_prepost(fm)))
save_tab(t3, "03_frequency", "frequency_pre_post_June2022.csv")
note("Frequency (H=10): long-run share pre ", fmt(t3$pre_long_share[1]), " post ", fmt(t3$post_long_share[1]),
     " (HAC p of change ", fmt(t3$p_long_share_change[1]), "); H=100: pre ", fmt(t3$pre_long_share[2]),
     " post ", fmt(t3$post_long_share[2]), " (p ", fmt(t3$p_long_share_change[2]), ").")
alt_cut <- do.call(rbind, lapply(as.Date(c("2022-06-01", "2022-10-01", "2023-01-01")), function(cd)
  cbind(cutoff = as.character(cd), freq_prepost(fm, cd))))
save_tab(alt_cut, "03_frequency", "frequency_alternative_cutoffs.csv")
plot_freq <- function(d, title) {
  l <- rbind(data.frame(date = d$date, band = "Short run (up to 8 months)", v = d$Short),
             data.frame(date = d$date, band = "Long run (longer than 8 months)", v = d$Long))
  ggplot(l, aes(date, v, fill = band)) + geom_area(alpha = 0.8) +
    geom_vline(xintercept = FREQ_CUTOFF, linetype = "dashed") +
    labs(x = NULL, y = "Connectedness", fill = NULL, title = title) + theme_minimal() + theme(legend.position = "bottom")
}
save_fig(plot_freq(fl, "Frequency connectedness, H = 10") /
           plot_freq(fm, "Frequency connectedness, H = 100"), "03_frequency", "frequency_connectedness.png", 12, 9)

## -------------------------------------------------------------------------
## 6. ROLLING SENSITIVITY AND STRUCTURAL BREAKS
## -------------------------------------------------------------------------
header("6. STRUCTURAL BREAKS")
roll_beta <- function(y, x, window) {
  n <- length(y); out <- rep(NA_real_, n)
  for (i in window:n) { idx <- (i - window + 1):i; out[i] <- coef(lm(y[idx] ~ x[idx]))[2] }
  out
}
PAIRS <- expand.grid(y = c("r_AI_index", "r_Clean_index"), x = c("cpi_tech_g", "ppi_broad_g"), stringsAsFactors = FALSE)
PAIRS$name <- paste0(ifelse(PAIRS$y == "r_AI_index", "AI", "Clean"), "_", ifelse(PAIRS$x == "cpi_tech_g", "CPI-tech", "PPI-tech"))

make_roll <- function(window) {
  d <- data.frame(date = master$date)
  for (k in seq_len(nrow(PAIRS))) d[[PAIRS$name[k]]] <- roll_beta(master[[PAIRS$y[k]]], master[[PAIRS$x[k]]], window)
  d
}
roll36 <- make_roll(ROLL_WINDOW)
save_tab(roll36, "04_breaks", "rolling_slope_36m.csv")

## (a) Rolling-slope t-tests: mean of the 12 rolling slopes before vs after each
## event. Consecutive 36-month slopes share 35 of 36 observations, so these
## p-values overstate significance; reported for comparison only.
slope_ttest <- function(rb, window_lbl) do.call(rbind, lapply(seq_along(EVENT_DATES), function(e) {
  do.call(rbind, lapply(PAIRS$name, function(s) {
    ev <- EVENT_DATES[e]
    b <- rb[[s]][rb$date >= seq(ev, by = "-12 months", length.out = 2)[2] & rb$date < ev]
    a <- rb[[s]][rb$date >= ev & rb$date < seq(ev, by = "12 months", length.out = 2)[2]]
    tt <- tryCatch(t.test(b, a), error = function(err) NULL)
    data.frame(window = window_lbl, series = s, event = as.character(ev), event_label = EVENT_LABELS[e],
               mean_before = mean(b, na.rm = TRUE), mean_after = mean(a, na.rm = TRUE),
               p_naive = if (is.null(tt)) NA else tt$p.value)
  }))
}))
leg <- slope_ttest(roll36, "36m")
leg$p_holm <- p.adjust(leg$p_naive, "holm"); leg$p_BH <- p.adjust(leg$p_naive, "BH")
save_tab(leg, "04_breaks", "rolling_slope_t_tests_36m.csv")
leg_all <- do.call(rbind, lapply(c(24, 36, 48, 60), function(w) slope_ttest(make_roll(w), paste0(w, "m"))))
save_tab(leg_all, "04_breaks", "rolling_slope_t_tests_by_window.csv")

## (b) EVENT-WINDOW REGRESSIONS on monthly data.
## y_t = a + b x_t + c D_t + d (D_t * x_t) [+ controls] + e_t, within +/- W months of
## the event; d is the change in sensitivity; Newey-West standard errors.
CONTROLS <- intersect(c("r_GSPC", "d_gs2", "d_vix", "epu", "gpr"), names(master))
CONTROLS <- CONTROLS[sapply(CONTROLS, function(v) mean(!is.na(master[[v]])) > 0.9)]
event_reg <- function(y, x, ev, W, controls = character(0), data = master) {
  lo <- seq(ev, by = paste0("-", W, " months"), length.out = 2)[2]
  hi <- seq(ev, by = paste0(W, " months"), length.out = 2)[2]
  d <- data[data$date >= lo & data$date < hi, ]
  d$D <- as.numeric(d$date >= ev); d$y <- d[[y]]; d$x <- d[[x]]
  f <- as.formula(paste("y ~ x * D", if (length(controls)) paste("+", paste(controls, collapse = " + ")) else ""))
  d <- d[complete.cases(d[, c("y", "x", controls)]), ]
  if (nrow(d) < (2 * W - 6) || sum(d$D) < 6 || sum(1 - d$D) < 6) return(NULL)
  fit <- lm(f, data = d)
  h <- hac_coefs(fit)
  data.frame(beta_before = coef(fit)["x"], change = h$estimate[h$term == "x:D"],
             hac_se = h$hac_se[h$term == "x:D"], t_stat = h$t_stat[h$term == "x:D"],
             p_value = h$p_value[h$term == "x:D"], n = nrow(d), row.names = NULL)
}
ev_specs <- expand.grid(k = seq_len(nrow(PAIRS)), e = seq_along(EVENT_DATES), W = c(24, 36),
                        model = c("A: no controls", "B: with controls"), stringsAsFactors = FALSE)
ev_res <- do.call(rbind, lapply(seq_len(nrow(ev_specs)), function(i) {
  s <- ev_specs[i, ]
  ctrl <- if (s$model == "B: with controls") CONTROLS else character(0)
  r <- event_reg(PAIRS$y[s$k], PAIRS$x[s$k], EVENT_DATES[s$e], s$W, ctrl)
  if (is.null(r)) return(NULL)
  cbind(series = PAIRS$name[s$k], event = as.character(EVENT_DATES[s$e]), event_label = EVENT_LABELS[s$e],
        window_months = s$W, model = s$model, r)
}))
ev_res$family <- paste(ev_res$window_months, ev_res$model)
ev_res$p_holm <- ave(ev_res$p_value, ev_res$family, FUN = function(p) p.adjust(p, "holm"))
ev_res$p_BH   <- ave(ev_res$p_value, ev_res$family, FUN = function(p) p.adjust(p, "BH"))
ev_res <- ev_res[order(ev_res$window_months, ev_res$model, ev_res$event, ev_res$series), ]
save_tab(ev_res, "04_breaks", "event_window_regressions_HAC.csv")
note("Controls used in model B: ", paste(CONTROLS, collapse = ", "))
mainB <- ev_res[ev_res$window_months == 24 & ev_res$model == "B: with controls", ]
note("Event regressions (+/-24m, with controls): significant at 5% raw = ", sum(mainB$p_value < 0.05),
     "/", nrow(mainB), "; after Holm = ", sum(mainB$p_holm < 0.05), "; after BH = ", sum(mainB$p_BH < 0.05))

## (c) PLACEBO-DATE TEST: how unusual is each event's |t| among all other months?
placebo <- do.call(rbind, lapply(seq_len(nrow(PAIRS)), function(k) {
  cand <- master$date[master$date >= seq(min(master$date), by = "24 months", length.out = 2)[2] &
                        master$date <= seq(max(master$date), by = "-24 months", length.out = 2)[2]]
  far <- sapply(cand, function(cd) all(abs(as.numeric(cd - EVENT_DATES)) > 365))
  tt <- sapply(cand, function(cd) { r <- event_reg(PAIRS$y[k], PAIRS$x[k], cd, 24, CONTROLS); if (is.null(r)) NA else r$t_stat })
  data.frame(series = PAIRS$name[k], date = cand, t_stat = tt, placebo = far)
}))
save_tab(placebo, "04_breaks", "placebo_t_all_dates.csv")
plc <- do.call(rbind, lapply(seq_len(nrow(mainB)), function(i) {
  s <- mainB$series[i]; tv <- mainB$t_stat[i]
  pool <- placebo$t_stat[placebo$series == s & placebo$placebo & !is.na(placebo$t_stat)]
  data.frame(series = s, event = mainB$event[i], event_label = mainB$event_label[i], t_event = tv,
             placebo_p = mean(abs(pool) >= abs(tv)), n_placebo = length(pool))
}))
save_tab(plc, "04_breaks", "placebo_date_test.csv")
pp_df <- placebo[!is.na(placebo$t_stat), ]
p_pl <- ggplot(pp_df, aes(date, t_stat)) + geom_line(colour = "grey40") +
  geom_hline(yintercept = c(-1.96, 1.96), linetype = "dotted") +
  geom_vline(xintercept = EVENT_DATES, colour = "firebrick", linetype = "dashed") +
  facet_wrap(~series, ncol = 2) + theme_minimal() +
  labs(x = "Hypothetical break month", y = "HAC t-stat of change in sensitivity",
       title = "Change in techflation sensitivity at every candidate month (+/-24m, with controls)")
save_fig(p_pl, "04_breaks", "placebo_t_by_month.png", 12, 7)

## (d) BAI-PERRON breaks estimated from the data (no dates imposed)
bp_rows <- list(); bp_dates_plot <- list()
for (k in seq_len(nrow(PAIRS))) for (spec in c("no controls", "with controls")) {
  ctrl <- if (spec == "with controls") CONTROLS else character(0)
  d <- master[, c("date", PAIRS$y[k], PAIRS$x[k], ctrl)]
  d <- d[complete.cases(d), ]
  names(d)[2:3] <- c("y", "x")
  f <- as.formula(paste("y ~ x", if (length(ctrl)) paste("+", paste(ctrl, collapse = " + ")) else ""))
  bp <- quiet(breakpoints(f, data = d, h = 0.15))
  nb <- length(na.omit(bp$breakpoints))
  ci <- if (nb > 0) tryCatch(confint(bp)$confint, error = function(e) NULL) else NULL
  supf <- quiet(sctest(Fstats(f, data = d, from = 0.15), type = "supF"))
  bp_rows[[length(bp_rows) + 1]] <- data.frame(
    series = PAIRS$name[k], spec = spec, n_breaks_BIC = nb,
    break_dates = if (nb) paste(format(d$date[bp$breakpoints], "%Y-%m"), collapse = "; ") else "none",
    ci95 = if (!is.null(ci)) paste(apply(ci, 1, function(r) paste0("[", format(d$date[r[1]], "%Y-%m"), ", ",
                                                                   format(d$date[r[3]], "%Y-%m"), "]")), collapse = "; ") else "",
    supF = unname(supf$statistic), supF_p = supf$p.value)
  if (spec == "no controls" && nb) bp_dates_plot[[PAIRS$name[k]]] <- d$date[bp$breakpoints]
}
bp_tab <- do.call(rbind, bp_rows)
save_tab(bp_tab, "04_breaks", "Bai_Perron_breaks.csv")
note("Bai-Perron (no controls): ", paste0(bp_tab$series[bp_tab$spec == "no controls"], " -> ",
                                          bp_tab$break_dates[bp_tab$spec == "no controls"], collapse = " | "))

## Figure 6: rolling betas, events (dashed), estimated Bai-Perron dates (dotted)
rl <- do.call(rbind, lapply(PAIRS$name, function(s) data.frame(date = roll36$date, series = s, beta = roll36[[s]])))
bpd <- if (length(bp_dates_plot)) do.call(rbind, lapply(names(bp_dates_plot), function(s) data.frame(date = bp_dates_plot[[s]], series = s))) else NULL
p6 <- ggplot(rl[!is.na(rl$beta), ], aes(date, beta, colour = series)) + geom_line() +
  geom_vline(xintercept = EVENT_DATES, linetype = "dashed", colour = "grey40") +
  annotate("text", x = EVENT_DATES, y = Inf, label = EVENT_LABELS, angle = 90, vjust = 1.2, hjust = 1.05, size = 3) +
  labs(x = NULL, y = "Rolling OLS slope (36 months)", colour = NULL,
       title = "Rolling sensitivity to techflation", subtitle = "Dashed: candidate events; coloured dotted: Bai-Perron estimated breaks") +
  theme_minimal() + theme(legend.position = "bottom")
if (!is.null(bpd)) p6 <- p6 + geom_vline(data = bpd, aes(xintercept = date, colour = series), linetype = "dotted", linewidth = 0.8)
save_fig(p6, "04_breaks", "rolling_slope_events_and_BP.png", 12, 6)
FIGS$p6 <- p6
rw <- do.call(rbind, lapply(c(24, 36, 48, 60), function(w) { r <- make_roll(w)
do.call(rbind, lapply(PAIRS$name, function(s) data.frame(date = r$date, series = s, beta = r[[s]], window = paste0(w, " months")))) }))
save_fig(ggplot(rw[!is.na(rw$beta), ], aes(date, beta, colour = window)) + geom_line() + facet_wrap(~series, scales = "free_y") +
           geom_vline(xintercept = EVENT_DATES, linetype = "dashed", colour = "grey50") + theme_minimal() +
           labs(x = NULL, y = "Rolling slope", colour = "Window"), "04_breaks", "rolling_slope_by_window.png", 12, 7)

## -------------------------------------------------------------------------
## 7. DEPENDENCE WITH TRADITIONAL ASSETS
## -------------------------------------------------------------------------
header("7. DEPENDENCE")
roll_tau <- function(x, y, window = ROLL_WINDOW) {
  n <- length(x); out <- rep(NA_real_, n)
  for (i in window:n) { idx <- (i - window + 1):i; out[i] <- cor(x[idx], y[idx], method = "kendall") }
  out
}
ASSETS <- c("r_GSPC", "r_IEF", "r_GLD", "r_USO")
dep <- data.frame(date = master$date)
for (a in ASSETS) for (s in c("r_AI_index", "r_Clean_index"))
  dep[[paste0(lab(s), "|", lab(a))]] <- roll_tau(master[[s]], master[[a]])
save_tab(dep, "05_dependence", "rolling_kendall_tau.csv")
dl <- do.call(rbind, lapply(names(dep)[-1], function(n) data.frame(date = dep$date, sector = sub("\\|.*", "", n),
                                                                   asset = sub(".*\\|", "", n), tau = dep[[n]])))
t5 <- aggregate(tau ~ sector + asset, dl, function(v) c(mean = mean(v), sd = sd(v)))
t5 <- data.frame(sector = t5$sector, asset = t5$asset, mean_tau = t5$tau[, "mean"], sd_tau = t5$tau[, "sd"])
save_tab(t5, "05_dependence", "dependence_summary.csv")
save_fig(ggplot(dl[!is.na(dl$tau), ], aes(date, tau, colour = sector)) + geom_line() + facet_wrap(~asset) + theme_minimal() +
           labs(x = NULL, y = "Kendall's tau (36 months)", colour = NULL), "05_dependence", "rolling_dependence.png", 12, 7)

hx <- data.frame(date = master$date,
                 AI_cpi = roll_tau(master$r_AI_index, master$cpi_tech_g), Clean_cpi = roll_tau(master$r_Clean_index, master$cpi_tech_g),
                 AI_ppi = roll_tau(master$r_AI_index, master$ppi_broad_g), Clean_ppi = roll_tau(master$r_Clean_index, master$ppi_broad_g))
t6 <- rbind(
  cbind(comparison = "AI - Clean, dependence on CPI-tech", lag = "NW rule of thumb", hac_mean_test(hx$AI_cpi - hx$Clean_cpi)),
  cbind(comparison = "AI - Clean, dependence on PPI-tech", lag = "NW rule of thumb", hac_mean_test(hx$AI_ppi - hx$Clean_ppi)),
  cbind(comparison = "AI - Clean, dependence on CPI-tech", lag = "35 (window-1)", hac_mean_test(hx$AI_cpi - hx$Clean_cpi, lag = ROLL_WINDOW - 1)),
  cbind(comparison = "AI - Clean, dependence on PPI-tech", lag = "35 (window-1)", hac_mean_test(hx$AI_ppi - hx$Clean_ppi, lag = ROLL_WINDOW - 1)))
save_tab(t6, "05_dependence", "dependence_asymmetry_HAC.csv")
nonover <- function(a, b, lbl) {
  idx <- seq(ROLL_WINDOW, length(a), by = ROLL_WINDOW)
  tt <- t.test(a[idx], b[idx], paired = TRUE)
  data.frame(comparison = lbl, n_blocks = length(idx), mean_diff = unname(tt$estimate), t_stat = unname(tt$statistic), p_value = tt$p.value)
}
save_tab(rbind(nonover(hx$AI_cpi, hx$Clean_cpi, "CPI-tech"), nonover(hx$AI_ppi, hx$Clean_ppi, "PPI-tech")),
         "05_dependence", "dependence_nonoverlapping_blocks.csv")
st <- data.frame(pair = c("AI vs CPI-tech", "AI vs PPI-tech", "Clean vs CPI-tech", "Clean vs PPI-tech"),
                 pearson = c(cor(master$r_AI_index, master$cpi_tech_g), cor(master$r_AI_index, master$ppi_broad_g),
                             cor(master$r_Clean_index, master$cpi_tech_g), cor(master$r_Clean_index, master$ppi_broad_g)))
st$p_value <- 2 * pt(-abs(st$pearson * sqrt((N - 2) / (1 - st$pearson^2))), N - 2)
save_tab(st, "05_dependence", "static_correlations.csv")
note("AI-Clean dependence gap on CPI-tech (lag 35): ", fmt(t6$mean[3]), " p = ", fmt(t6$p_value[3]),
     "; PPI-tech: ", fmt(t6$mean[4]), " p = ", fmt(t6$p_value[4]))

## -------------------------------------------------------------------------
## 8. PORTFOLIO ANALYSIS
## -------------------------------------------------------------------------
header("8. PORTFOLIO")
## simple returns in decimals; Sharpe on excess returns over the 3m T-bill
R  <- function(v) exp(master[[v]] / 100) - 1
RF <- master$rf / 100
BASES <- ASSETS; ADDONS <- c(AI = "r_AI_index", Clean = "r_Clean_index")

## Sharpe-difference tests. All differences are PORTFOLIO minus BASE.
jk_memmel <- function(rb, rp) {
  ok <- complete.cases(rb, rp); r1 <- rb[ok]; r2 <- rp[ok]; n <- length(r1)
  m1 <- mean(r1); m2 <- mean(r2); s1 <- sd(r1); s2 <- sd(r2); s12 <- cov(r1, r2)
  theta <- (1 / n) * (2 * s1^2 * s2^2 - 2 * s1 * s2 * s12 + 0.5 * m1^2 * s2^2 + 0.5 * m2^2 * s1^2 - (m1 * m2 / (s1 * s2)) * s12^2)
  z <- (s1 * m2 - s2 * m1) / sqrt(theta)
  data.frame(sharpe_base = m1 / s1, sharpe_port = m2 / s2, sharpe_diff = m2 / s2 - m1 / s1,
             JK_z = z, JK_p = 2 * pnorm(-abs(z)), n = n)
}
lw_hac <- function(rb, rp) {   # Ledoit & Wolf (2008), HAC delta method
  ok <- complete.cases(rb, rp); a <- rb[ok]; b <- rp[ok]
  Y <- cbind(a, b, a^2, b^2); mu <- colMeans(Y)
  va <- mu[3] - mu[1]^2; vb <- mu[4] - mu[2]^2
  diff <- mu[2] / sqrt(vb) - mu[1] / sqrt(va)
  grad <- c(-mu[3] / va^1.5, mu[4] / vb^1.5, mu[1] / (2 * va^1.5), -mu[2] / (2 * vb^1.5))
  V <- sandwich::lrvar(Y, type = "Andrews", prewhite = FALSE)
  se <- sqrt(as.numeric(t(grad) %*% V %*% grad))
  data.frame(LW_diff = unname(diff), LW_se = se, LW_p = 2 * pnorm(-abs(diff / se)))
}
cbb_ci <- function(rb, rp, B = N_BOOT, block = 4) {   # circular block bootstrap CI
  ok <- complete.cases(rb, rp); a <- rb[ok]; b <- rp[ok]; n <- length(a)
  stat <- function(i) mean(b[i]) / sd(b[i]) - mean(a[i]) / sd(a[i])
  nb <- ceiling(n / block)
  bs <- replicate(B, { st <- sample.int(n, nb, replace = TRUE)
  i <- as.vector(sapply(st, function(s) ((s - 1 + 0:(block - 1)) %% n) + 1))[1:n]; stat(i) })
  data.frame(boot_lo = unname(quantile(bs, 0.025)), boot_hi = unname(quantile(bs, 0.975)))
}
iid_ci <- function(rb, rp, B = N_BOOT) {   # iid bootstrap CI
  ok <- complete.cases(rb, rp); a <- rb[ok]; b <- rp[ok]; n <- length(a)
  bs <- replicate(B, { i <- sample.int(n, n, replace = TRUE); mean(b[i]) / sd(b[i]) - mean(a[i]) / sd(a[i]) })
  data.frame(iid_lo = unname(quantile(bs, 0.025)), iid_hi = unname(quantile(bs, 0.975)))
}

## Portfolio with target weight w on the add-on, monthly rebalanced, with
## proportional costs (bps per unit of turnover). w may vary over time.
port_returns <- function(rb, ra, w, cost_bps = 0) {
  n <- length(rb); w <- if (length(w) == 1) rep(w, n) else w
  rp <- w * ra + (1 - w) * rb
  wdrift <- ifelse(is.na(rp), NA, w * (1 + ra) / (1 + rp))
  prev <- c(0, wdrift[-n]); prev[is.na(prev)] <- 0
  w0 <- ifelse(is.na(w), 0, w)
  turnover <- 2 * abs(w0 - prev)
  list(ret = rp - cost_bps / 1e4 * turnover, turnover = turnover)
}
## Weight schemes
minvar_w <- function(rb, ra, win = 60) {
  n <- length(rb); w <- rep(NA_real_, n)
  for (t in (win + 1):n) { i <- (t - win):(t - 1); vb <- var(rb[i]); va <- var(ra[i]); c <- cov(rb[i], ra[i])
  w[t] <- min(1, max(0, (vb - c) / (vb + va - 2 * c))) }
  w
}
rp_w <- function(rb, ra, win = 60) {
  n <- length(rb); w <- rep(NA_real_, n)
  for (t in (win + 1):n) { i <- (t - win):(t - 1); w[t] <- (1 / sd(ra[i])) / (1 / sd(ra[i]) + 1 / sd(rb[i])) }
  w
}
## Regime definitions. "Real-time" uses only data published by month t:
## CPI and PPI for month t-1 appear mid-month t, so the signal is lagged two months
## and the thresholds are expanding-window quantiles (36-month burn-in).
rt_regime <- function(x, lag = 2, hi_p = 2 / 3, lo_p = 1 / 3, burn = 36) {
  n <- length(x); s <- c(rep(NA, lag), x[1:(n - lag)]); reg <- rep(NA_character_, n)
  for (t in seq_len(n)) {
    hist <- x[seq_len(max(0, t - lag))]
    if (length(hist) < burn || is.na(s[t])) next
    qh <- quantile(hist, hi_p); ql <- quantile(hist, lo_p)
    reg[t] <- if (s[t] > qh) "High" else if (s[t] <= ql) "Low" else "Mid"
  }
  reg
}
insample_tercile <- function(x) { q <- quantile(x, c(1 / 3, 2 / 3)); ifelse(x > q[2], "High", ifelse(x <= q[1], "Low", "Mid")) }
zs <- function(v) (v - mean(v)) / sd(v)
cpi3 <- as.numeric(stats::filter(master$cpi_tech_g, rep(1 / 3, 3), sides = 1))
REGIMES <- list(
  "R0 CPI-tech in-sample tercile, same month" = list(reg = insample_tercile(master$cpi_tech_g)),
  "R1 CPI-tech real-time tercile, lag 2"   = list(reg = rt_regime(master$cpi_tech_g)),
  "R2 PPI-tech real-time tercile, lag 2"   = list(reg = rt_regime(master$ppi_broad_g)),
  "R3 CPI-tech real-time median split, lag 2" = list(reg = rt_regime(master$cpi_tech_g, hi_p = 0.5, lo_p = 0.5)),
  "R4 CPI-tech real-time top/bottom quartile, lag 2" = list(reg = rt_regime(master$cpi_tech_g, hi_p = 0.75, lo_p = 0.25)),
  "R5 CPI+PPI composite real-time tercile, lag 2" = list(reg = rt_regime(zs(master$cpi_tech_g) + zs(master$ppi_broad_g))),
  "R6 CPI-tech 3-month average real-time tercile, lag 2" = list(reg = rt_regime(ifelse(is.na(cpi3), master$cpi_tech_g, cpi3))))
save_tab(do.call(rbind, lapply(names(REGIMES), function(r) data.frame(regime_def = r,
                                                                      n_high = sum(REGIMES[[r]]$reg == "High", na.rm = TRUE), n_low = sum(REGIMES[[r]]$reg == "Low", na.rm = TRUE),
                                                                      n_mid = sum(REGIMES[[r]]$reg == "Mid", na.rm = TRUE), n_unclassified = sum(is.na(REGIMES[[r]]$reg))))),
         "06_portfolio", "regime_counts.csv")

## (a) Simple design: raw returns (no risk-free rate), in-sample tercile regime (R0),
##     50/50, Jobson-Korkie-Memmel test and iid bootstrap CI.
reg0 <- REGIMES[[1]]$reg
rep_rows <- list()
for (b in BASES) for (a in names(ADDONS)) for (rg in c("High", "Low")) {
  rb <- master[[b]]; rp <- 0.5 * master[[b]] + 0.5 * master[[ADDONS[a]]]
  f <- which(reg0 == rg)
  rep_rows[[length(rep_rows) + 1]] <- cbind(base = lab(b), addon = a, regime = rg, jk_memmel(rb[f], rp[f]), iid_ci(rb[f], rp[f]))
}
rep_tab <- do.call(rbind, rep_rows)
rep_tab$JK_p_holm <- p.adjust(rep_tab$JK_p, "holm"); rep_tab$JK_p_BH <- p.adjust(rep_tab$JK_p, "BH")
save_tab(rep_tab, "06_portfolio", "raw_returns_insample_regime_16_tests.csv")
r_uso <- rep_tab[rep_tab$base == "Oil" & rep_tab$addon == "AI", ]
note("Raw returns, in-sample regime, Oil+AI: High diff ", fmt(r_uso$sharpe_diff[r_uso$regime == "High"]), " p ",
     fmt(r_uso$JK_p[r_uso$regime == "High"]), " (Holm p ", fmt(r_uso$JK_p_holm[r_uso$regime == "High"]),
     "); significant among 16 at 5%: raw ", sum(rep_tab$JK_p < 0.05), ", Holm ", sum(rep_tab$JK_p_holm < 0.05))

## (b) Main design: excess returns, HAC and block-bootstrap tests, all regimes
regime_test <- function(b, a, regdef, scheme = "50/50", cost = 0, boot = FALSE) {
  rb <- R(b); ra <- R(ADDONS[[a]])
  w <- switch(scheme, "50/50" = 0.5, "25/75" = 0.25, "75/25" = 0.75,
              "min-variance" = minvar_w(rb - RF, ra - RF), "risk parity" = rp_w(rb, ra))
  pr <- port_returns(rb, ra, w, cost)
  reg <- REGIMES[[regdef]]$reg
  out <- list()
  for (rg in c("High", "Low")) {
    f <- which(reg == rg & !is.na(pr$ret))
    eb <- rb[f] - RF[f]; ep <- pr$ret[f] - RF[f]
    row <- cbind(base = lab(b), addon = a, regime_def = regdef, regime = rg, weights = scheme, cost_bps = cost,
                 jk_memmel(eb, ep), lw_hac(eb, ep), avg_turnover = mean(pr$turnover[f]))
    if (boot) row <- cbind(row, cbb_ci(eb, ep))
    out[[rg]] <- row
  }
  do.call(rbind, out)
}
## Main design: R1 real-time regime, 50/50, no costs, with bootstrap
p2_main <- do.call(rbind, lapply(BASES, function(b) do.call(rbind, lapply(names(ADDONS), function(a)
  regime_test(b, a, names(REGIMES)[2], boot = TRUE)))))
p2_main$LW_p_holm <- p.adjust(p2_main$LW_p, "holm"); p2_main$LW_p_BH <- p.adjust(p2_main$LW_p, "BH")
save_tab(p2_main, "06_portfolio", "excess_returns_R1_regime_16_tests.csv")
## Oil + AI under the in-sample (R0) and real-time (R1) regimes
t7 <- rbind(
  cbind(regime_test("r_USO", "AI", names(REGIMES)[1], boot = TRUE)),
  cbind(regime_test("r_USO", "AI", names(REGIMES)[2], boot = TRUE)))
save_tab(t7, "06_portfolio", "oil_plus_AI_R0_and_R1.csv")

## Robustness grid: every regime x weight scheme x cost, all base/add-on pairs
grid <- expand.grid(regdef = names(REGIMES), scheme = c("50/50", "25/75", "75/25", "min-variance", "risk parity"),
                    cost = c(0, 10, 25, 50), b = BASES, a = names(ADDONS), stringsAsFactors = FALSE)
rob <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) { g <- grid[i, ]
regime_test(g$b, g$a, g$regdef, g$scheme, g$cost) }))
rob$family <- paste(rob$regime_def, rob$weights, rob$cost_bps)
rob$LW_p_holm <- ave(rob$LW_p, rob$family, FUN = function(p) p.adjust(p, "holm"))
save_tab(rob, "06_portfolio", "robustness_grid_all.csv")
oil_ai <- rob[rob$base == "Oil" & rob$addon == "AI" & rob$regime == "High", ]
save_tab(oil_ai, "06_portfolio", "robustness_oil_AI_high.csv")
cnt <- aggregate(cbind(sig_raw = LW_p < 0.05, sig_holm = LW_p_holm < 0.05, positive_diff = LW_diff > 0) ~ regime_def + weights + cost_bps,
                 data = rob, FUN = sum)
save_tab(cnt, "06_portfolio", "count_significant_of_16.csv")
note("Oil+AI, High regime, LW-HAC p < 0.05 in ", sum(oil_ai$LW_p < 0.05), " of ", nrow(oil_ai),
     " regime/weight/cost specifications (diff > 0 in ", sum(oil_ai$LW_diff > 0), ").")

## (c) Implementable switching strategy: hold base alone; add 50% add-on only
##     when the real-time signal (R1) says High. Compared with buy-and-hold base
##     and an always-50/50 portfolio, after costs.
perf <- function(r, rf) { e <- r - rf; ok <- !is.na(e)
cum <- cumprod(1 + r[ok]); dd <- min(cum / cummax(cum) - 1)
data.frame(ann_mean = 12 * mean(r[ok]), ann_vol = sqrt(12) * sd(r[ok]), ann_sharpe = sqrt(12) * mean(e[ok]) / sd(e[ok]), max_drawdown = dd) }
sw_rows <- list(); sw_paths <- list()
regS <- REGIMES[[2]]$reg; live <- !is.na(regS)
for (b in BASES) for (a in names(ADDONS)) for (cst in c(0, 10, 25, 50)) {
  rb <- R(b); ra <- R(ADDONS[[a]])
  w_sw <- ifelse(regS == "High", 0.5, 0)
  sw <- port_returns(rb, ra, w_sw, cst); al <- port_returns(rb, ra, 0.5, cst)
  f <- which(live)
  t_bh <- lw_hac(rb[f] - RF[f], sw$ret[f] - RF[f]); t_al <- lw_hac(al$ret[f] - RF[f], sw$ret[f] - RF[f])
  sw_rows[[length(sw_rows) + 1]] <- rbind(
    cbind(base = lab(b), addon = a, cost_bps = cst, strategy = "Base buy-and-hold", perf(rb[f], RF[f]), avg_turnover = 0, test_vs = "", LW_diff = NA, LW_p = NA),
    cbind(base = lab(b), addon = a, cost_bps = cst, strategy = "Always 50/50", perf(al$ret[f], RF[f]), avg_turnover = mean(al$turnover[f]), test_vs = "", LW_diff = NA, LW_p = NA),
    cbind(base = lab(b), addon = a, cost_bps = cst, strategy = "Switch (R1 signal)", perf(sw$ret[f], RF[f]), avg_turnover = mean(sw$turnover[f]), test_vs = "vs base", LW_diff = t_bh$LW_diff, LW_p = t_bh$LW_p),
    cbind(base = lab(b), addon = a, cost_bps = cst, strategy = "Switch (R1 signal)", perf(sw$ret[f], RF[f]), avg_turnover = mean(sw$turnover[f]), test_vs = "vs always 50/50", LW_diff = t_al$LW_diff, LW_p = t_al$LW_p))
  if (b == "r_USO" && a == "AI") sw_paths[[as.character(cst)]] <- data.frame(date = master$date[f], cost = paste0(cst, " bps"),
                                                                             `Oil buy-and-hold` = cumprod(1 + rb[f]), `Always 50/50` = cumprod(1 + al$ret[f]), `Switch` = cumprod(1 + sw$ret[f]), check.names = FALSE)
}
sw_tab <- do.call(rbind, sw_rows)
save_tab(sw_tab, "06_portfolio", "switching_strategy.csv")
sp <- do.call(rbind, lapply(sw_paths, function(d) do.call(rbind, lapply(names(d)[3:5], function(s) data.frame(date = d$date, cost = d$cost, strategy = s, value = d[[s]])))))
save_fig(ggplot(sp, aes(date, value, colour = strategy)) + geom_line() + facet_wrap(~cost) + scale_y_log10() + theme_minimal() +
           labs(x = NULL, y = "Growth of $1 (log scale)", colour = NULL, title = "Oil + AI: real-time switching strategy after costs") +
           theme(legend.position = "bottom"), "06_portfolio", "switching_strategy.png", 12, 7)

## Portfolio descriptive statistics under R1 (excess-return Sharpe, VaR/CVaR)
a4 <- list()
for (b in BASES) for (rg in c("High", "Low")) {
  f <- which(REGIMES[[2]]$reg == rg)
  for (nm in c("alone", names(ADDONS))) {
    r <- if (nm == "alone") R(b) else port_returns(R(b), R(ADDONS[[nm]]), 0.5)$ret
    x <- 100 * r[f]; e <- x - master$rf[f]
    a4[[length(a4) + 1]] <- data.frame(portfolio = paste(lab(b), if (nm == "alone") "alone" else paste("+", nm)), regime = rg,
                                       mean_return = mean(x), sd = sd(x), sharpe_excess = mean(e) / sd(e),
                                       VaR95 = unname(quantile(x, 0.05)), CVaR95 = mean(x[x <= quantile(x, 0.05)]), n = length(x))
  }
}
save_tab(do.call(rbind, a4), "06_portfolio", "portfolio_descriptives_R1.csv")

## -------------------------------------------------------------------------
## 9. COST-PUSH CHANNEL
## -------------------------------------------------------------------------
header("9. GRANGER")
gdat <- master[, c("ppi_broad_g", "cpi_tech_g")]
sel <- vars::VARselect(gdat, lag.max = 6, type = "const")$selection
lag_aic <- as.integer(sel["AIC(n)"])
gr <- do.call(rbind, lapply(sort(unique(c(lag_aic, 1, 2, 3, 6))), function(p) {
  a <- lmtest::grangertest(cpi_tech_g ~ ppi_broad_g, order = p, data = gdat)
  b <- lmtest::grangertest(ppi_broad_g ~ cpi_tech_g, order = p, data = gdat)
  rbind(data.frame(direction = "PPI-tech -> CPI-tech", lags = p, aic_choice = p == lag_aic, F = a$F[2], p_value = a$`Pr(>F)`[2]),
        data.frame(direction = "CPI-tech -> PPI-tech", lags = p, aic_choice = p == lag_aic, F = b$F[2], p_value = b$`Pr(>F)`[2]))
}))
save_tab(gr, "07_granger", "granger_both_directions.csv")
cc <- ccf(master$ppi_broad_g, master$cpi_tech_g, lag.max = 12, plot = FALSE)
ccd <- data.frame(lag = as.numeric(cc$lag), ccf = as.numeric(cc$acf))
save_tab(ccd, "07_granger", "ccf_values.csv")
save_fig(ggplot(ccd, aes(lag, ccf)) + geom_col(fill = "steelblue") + geom_hline(yintercept = c(-1, 1) * 1.96 / sqrt(N), linetype = "dashed") +
           theme_minimal() + labs(x = "Lag k: corr(PPI-tech[t+k], CPI-tech[t])", y = "Cross-correlation"),
         "07_granger", "ccf.png", 9, 5)
gm <- gr[gr$aic_choice, ]
note("Granger (AIC lag ", lag_aic, "): PPI->CPI p = ", fmt(gm$p_value[1]), "; CPI->PPI p = ", fmt(gm$p_value[2]))

## -------------------------------------------------------------------------
## 10. WHAT DOES TECHFLATION ADD BEYOND HEADLINE INFLATION?
## -------------------------------------------------------------------------
header("10. HEADLINE INFLATION")
have_head <- all(c("cpi_head_g", "ppi_head_g") %in% names(master)) &&
  sum(complete.cases(master[, c("cpi_head_g", "ppi_head_g")])) > 100
if (have_head) {
  master$cpi_tech_orth  <- NA; master$ppi_broad_orth <- NA
  ok <- complete.cases(master[, c("cpi_tech_g", "cpi_head_g")])
  master$cpi_tech_orth[ok] <- resid(lm(cpi_tech_g ~ cpi_head_g, data = master[ok, ]))
  ok <- complete.cases(master[, c("ppi_broad_g", "ppi_head_g")])
  master$ppi_broad_orth[ok] <- resid(lm(ppi_broad_g ~ ppi_head_g, data = master[ok, ]))
  SETS <- list(
    "Techflation (baseline)" = QVARS,
    "Headline inflation"     = c("r_AI_index", "r_Clean_index", "cpi_head_g", "ppi_head_g", "epu", "gpr"),
    "Techflation orthogonal to headline" = c("r_AI_index", "r_Clean_index", "cpi_tech_orth", "ppi_broad_orth", "epu", "gpr"))
  hl <- lapply(names(SETS), function(s) {
    res <- if (s == "Techflation (baseline)") qvar_base else qvar_runs(xts_of(SETS[[s]]))
    if (is.null(res)) NULL else summarise_qvar(res, QVAR_TAUS)
  }); names(hl) <- names(SETS)
  hl <- hl[!vapply(hl, is.null, logical(1))]
  hl_tci <- do.call(rbind, lapply(names(hl), function(s) cbind(set = s, hl[[s]]$tci)))
  save_tab(hl_tci, "08_headline_inflation", "headline_TCI_by_quantile_three_systems.csv")
  ## Inflation -> equity net transmission (sum over the two inflation variables)
  hl_ie <- do.call(rbind, lapply(names(hl), function(s) {
    infl <- SETS[[s]][3:4]; d <- hl[[s]]$npdc
    d <- d[d$transmitter %in% infl & d$receiver %in% c("r_AI_index", "r_Clean_index"), ]
    cbind(set = s, aggregate(net_to ~ tau + receiver, d, sum))
  }))
  hl_ie$receiver <- lab(hl_ie$receiver)
  save_tab(hl_ie, "08_headline_inflation", "headline_net_transmission_inflation_to_equities.csv")
  save_tab(do.call(rbind, lapply(names(hl), function(s) cbind(set = s, hl[[s]]$npdc))), "08_headline_inflation", "headline_all_pairwise.csv")
  save_fig(ggplot(hl_tci, aes(tau, TCI, colour = set)) + geom_line() + geom_point() + theme_minimal() +
             labs(x = "Quantile", y = "Average TCI", colour = NULL, title = "Tail connectedness: techflation vs headline inflation") +
             theme(legend.position = "bottom"), "08_headline_inflation", "headline_TCI_three_systems.png", 9, 5)
  FIGS$hl_tci <- hl_tci
  ## Horse race: one static 8-variable QVAR with both tech and headline inflation
  HR <- c("r_AI_index", "r_Clean_index", "cpi_tech_g", "ppi_broad_g", "cpi_head_g", "ppi_head_g", "epu", "gpr")
  hr <- do.call(rbind, lapply(QVAR_TAUS, function(tau) {
    r <- run_qvar(xts_of(HR), tau, window = NULL)
    if (is.null(r)) return(NULL)
    ct <- apply(r$CT, 1:2, mean) * 100   # ct[i, j]: share of i's FEV due to j
    do.call(rbind, lapply(c("r_AI_index", "r_Clean_index"), function(i) data.frame(tau = tau, receiver = lab(i),
                                                                                   from_tech = ct[i, "cpi_tech_g"] + ct[i, "ppi_broad_g"], from_headline = ct[i, "cpi_head_g"] + ct[i, "ppi_head_g"],
                                                                                   from_uncertainty = ct[i, "epu"] + ct[i, "gpr"])))
  }))
  save_tab(hr, "08_headline_inflation", "headline_horse_race_FEVD_shares_8var_static.csv")
  note("TCI q0.05/q0.5/q0.95 by system: ", paste0(names(hl), ": ", sapply(hl, function(z) paste(fmt(z$tci$TCI[c(1, 3, 5)], 1), collapse = "/")), collapse = " | "))
  note("Horse race (static 8-var): share of AI FEV from tech vs headline at q0.05: ",
       fmt(hr$from_tech[hr$tau == 0.05 & hr$receiver == "AI"], 2), " vs ", fmt(hr$from_headline[hr$tau == 0.05 & hr$receiver == "AI"], 2))
} else note("Headline comparison skipped: headline CPI/PPI unavailable.")

## -------------------------------------------------------------------------
## 11. ALTERNATIVE COST-PRESSURE PROXIES
## -------------------------------------------------------------------------
header("11. PROXIES")
PROX <- intersect(c("ppi_broad_g", "ppi_infra_g", "ppi_semi_g", "ppi_comp_g", "ppi_elec_g", "ppi_metal_g"), names(master))
PROX <- PROX[sapply(PROX, function(v) sum(!is.na(master[[v]])) > 120)]
pc_vars <- PROX
okpc <- complete.cases(master[, pc_vars])
master$ppi_composite <- NA
pc <- prcomp(master[okpc, pc_vars], scale. = TRUE)
pc1 <- pc$x[, 1]; if (cor(pc1, master$ppi_broad_g[okpc]) < 0) pc1 <- -pc1
master$ppi_composite[okpc] <- pc1
save_tab(data.frame(variable = lab(pc_vars), loading_PC1 = pc$rotation[, 1] * sign(cor(pc$x[, 1], master$ppi_broad_g[okpc])),
                    var_explained_PC1 = summary(pc)$importance[2, 1]), "09_proxies", "proxies_PC1_loadings.csv")
allp <- c("cpi_tech_g", PROX, "ppi_composite")
cm <- cor(master[, allp], use = "pairwise.complete.obs")
dimnames(cm) <- list(lab(allp), lab(allp))
save_tab(data.frame(variable = rownames(cm), cm, check.names = FALSE), "09_proxies", "proxies_correlations.csv")
## Validation 1: pass-through of each producer-side proxy into CPI-tech
val1 <- do.call(rbind, lapply(c(PROX, "ppi_composite"), function(p) {
  d <- master[complete.cases(master[, c(p, "cpi_tech_g")]), ]
  gd <- data.frame(y = d$cpi_tech_g, x = d[[p]])
  g <- lmtest::grangertest(y ~ x, order = 2, data = gd)
  data.frame(proxy = lab(p), n = nrow(d), granger_to_CPI_tech_F = g$F[2], granger_p = g$`Pr(>F)`[2])
}))
## Validation 2: exposure of each sector's returns to each proxy, net of the market
val2 <- do.call(rbind, lapply(c("cpi_tech_g", PROX, "ppi_composite"), function(p) do.call(rbind, lapply(c("r_AI_index", "r_Clean_index"), function(y) {
  d <- master[complete.cases(master[, c(y, p, "r_GSPC")]), ]
  d$x <- as.numeric(scale(d[[p]])); d$yy <- d[[y]]
  h <- hac_coefs(lm(yy ~ x + r_GSPC, data = d))
  data.frame(proxy = lab(p), sector = lab(y), beta_per_1sd = h$estimate[2], hac_p = h$p_value[2], n = nrow(d))
}))))
save_tab(val1, "09_proxies", "proxies_passthrough_to_CPI_tech.csv")
save_tab(val2, "09_proxies", "proxies_sector_exposure_net_of_market.csv")
## QVAR with each alternative producer-side proxy in place of PPI-tech
px <- do.call(rbind, lapply(setdiff(c(PROX, "ppi_composite"), "ppi_broad_g"), function(p) {
  vv <- c("r_AI_index", "r_Clean_index", "cpi_tech_g", p, "epu", "gpr")
  if (sum(complete.cases(master[, vv])) < QVAR_WINDOW + 40) return(NULL)
  rr <- qvar_runs(xts_of(vv)); if (is.null(rr)) return(NULL)
  s <- summarise_qvar(rr, QVAR_TAUS)
  nt <- s$net[s$net$variable %in% c("r_AI_index", "r_Clean_index"), ]
  cbind(proxy = lab(p), merge(s$tci, reshape(nt[, c("tau", "variable", "NET")], idvar = "tau", timevar = "variable", direction = "wide"), by = "tau"))
}))
base_row <- cbind(proxy = "PPI-tech (baseline)", merge(qsum$tci, reshape(qsum$net[qsum$net$variable %in% c("r_AI_index", "r_Clean_index"), c("tau", "variable", "NET")],
                                                                         idvar = "tau", timevar = "variable", direction = "wide"), by = "tau"))
px <- rbind(base_row, px)
save_tab(px, "09_proxies", "proxies_QVAR.csv")
save_fig(ggplot(px, aes(tau, TCI, colour = proxy)) + geom_line() + geom_point() + theme_minimal() +
           labs(x = "Quantile", y = "Average TCI", colour = NULL, title = "Tail connectedness with alternative producer-side proxies") +
           theme(legend.position = "right"), "09_proxies", "proxies_TCI.png", 11, 5)
## Event-window regressions repeated with each proxy (model B, +/-24m)
px_ev <- do.call(rbind, lapply(c(PROX, "ppi_composite"), function(p) do.call(rbind, lapply(c("r_AI_index", "r_Clean_index"), function(y)
  do.call(rbind, lapply(seq_along(EVENT_DATES), function(e) { r <- event_reg(y, p, EVENT_DATES[e], 24, CONTROLS)
  if (is.null(r)) NULL else cbind(proxy = lab(p), sector = lab(y), event_label = EVENT_LABELS[e], r) }))))))
px_ev$p_holm <- ave(px_ev$p_value, px_ev$proxy, FUN = function(p) p.adjust(p, "holm"))
save_tab(px_ev, "09_proxies", "proxies_event_regressions.csv")
pl <- do.call(rbind, lapply(c("ppi_broad_g", setdiff(PROX, "ppi_broad_g")), function(p) data.frame(date = master$date, proxy = lab(p), v = master[[p]])))
save_fig(ggplot(pl[!is.na(pl$v), ], aes(date, v)) + geom_line(colour = "grey30") + facet_wrap(~proxy, scales = "free_y", ncol = 2) +
           theme_minimal() + labs(x = NULL, y = "% m/m"), "09_proxies", "proxies_series.png", 11, 8)
note("Proxies used: ", paste(lab(PROX), collapse = ", "), "; PC1 explains ", fmt(100 * summary(pc)$importance[2, 1], 1), "% of variance.")

## -------------------------------------------------------------------------
## 12. SENSITIVITY ANALYSIS
## -------------------------------------------------------------------------
header("12. SENSITIVITY")
lsel <- vars::VARselect(master[, QVARS], lag.max = 6, type = "const")
save_tab(data.frame(criterion = names(lsel$selection), lag = as.integer(lsel$selection)), "10_sensitivity", "sensitivity_lag_selection.csv")
note("Lag selection for 6-var system: ", paste(names(lsel$selection), lsel$selection, collapse = ", "))
alt_lags <- setdiff(1:3, QVAR_NLAG)
variants <- data.frame(name = c(paste0("Baseline (p=", QVAR_NLAG, ", W=60, H=10)"), paste0("p=", alt_lags),
                                "W=48", "W=84", "W=120", "H=5", "H=20"),
                       nlag = c(QVAR_NLAG, alt_lags, rep(QVAR_NLAG, 5)), window = c(60, 60, 60, 48, 84, 120, 60, 60),
                       H = c(10, 10, 10, 10, 10, 10, 5, 20), stringsAsFactors = FALSE)
base_sign <- sign(qsum$npdc$net_to)
sens <- do.call(rbind, lapply(seq_len(nrow(variants)), function(i) {
  v <- variants[i, ]
  res <- if (i == 1) qvar_base else qvar_runs(qdat, v$nlag, v$H, v$window)
  if (is.null(res)) return(NULL)
  s <- summarise_qvar(res, QVAR_TAUS)
  same <- tapply(sign(s$npdc$net_to) == base_sign, s$npdc$tau, mean)
  nt <- s$net[s$net$variable %in% c("r_AI_index", "r_Clean_index"), ]
  data.frame(variant = v$name, tau = s$tci$tau, TCI = s$tci$TCI, ratio_to_median = s$tci$TCI / s$tci$TCI[s$tci$tau == 0.5],
             NET_AI = nt$NET[nt$variable == "r_AI_index"], NET_Clean = nt$NET[nt$variable == "r_Clean_index"],
             share_pair_signs_as_baseline = as.numeric(same[as.character(s$tci$tau)]))
}))
save_tab(sens, "10_sensitivity", "sensitivity_QVAR.csv")
save_fig(ggplot(sens, aes(tau, TCI, colour = variant)) + geom_line() + geom_point() + theme_minimal() +
           labs(x = "Quantile", y = "Average TCI", colour = NULL, title = "QVAR connectedness: lag, window and horizon sensitivity"),
         "10_sensitivity", "sensitivity_QVAR.png", 10, 6)
note("Tail/median ratio range across QVAR variants: q0.05 ", fmt(min(sens$ratio_to_median[sens$tau == 0.05]), 2), "-",
     fmt(max(sens$ratio_to_median[sens$tau == 0.05]), 2), "; q0.95 ", fmt(min(sens$ratio_to_median[sens$tau == 0.95]), 2), "-",
     fmt(max(sens$ratio_to_median[sens$tau == 0.95]), 2))

fvariants <- list(
  list(name = "H=10, 8m cut", H = 10, cut = pi / 4),
  list(name = "H=100, 8m cut", H = 100, cut = pi / 4),
  list(name = "H=50, 8m cut", H = 50, cut = pi / 4),
  list(name = "H=100, 6m cut", H = 100, cut = pi / 3),
  list(name = "H=100, 12m cut", H = 100, cut = pi / 6),
  list(name = "H=100, 24m cut", H = 100, cut = pi / 12),
  list(name = "H=100, kappa 0.99/0.96", H = 100, cut = pi / 4, kappa = c(0.99, 0.96)),
  list(name = "H=100, kappa 0.98/0.96", H = 100, cut = pi / 4, kappa = c(0.98, 0.96)),
  list(name = "H=100, Minnesota prior", H = 100, cut = pi / 4, prior = "MinnesotaPrior"),
  list(name = paste0("H=100, p=", if (QVAR_NLAG == 1) 2 else 1), H = 100, cut = pi / 4, nlag = if (QVAR_NLAG == 1) 2 else 1),
  list(name = "H=100, six variables (+EPU, GPR)", H = 100, cut = pi / 4, six = TRUE))
fsens <- do.call(rbind, lapply(fvariants, function(v) {
  dat <- if (isTRUE(v$six)) qdat else fdat
  r <- tryCatch(run_freq(dat, nlag = if (is.null(v$nlag)) QVAR_NLAG else v$nlag, H = v$H, cut = v$cut,
                         kappa = if (is.null(v$kappa)) c(0.99, 0.99) else v$kappa,
                         prior = if (is.null(v$prior)) "BayesPrior" else v$prior), error = function(e) e)
  if (inherits(r, "error")) { message("  frequency variant failed: ", v$name, " - ", conditionMessage(r)); return(NULL) }
  cbind(variant = v$name, freq_prepost(freq_frame(r)))
}))
save_tab(fsens, "10_sensitivity", "sensitivity_frequency.csv")
note("Frequency: long-run share falls after June 2022 in ", sum(fsens$post_long_share < fsens$pre_long_share), " of ", nrow(fsens), " variants.")
note("Rolling-slope t-tests: naive p < 0.05 in ", sum(leg$p_naive < 0.05), "/16; after Holm ", sum(leg$p_holm < 0.05), "/16.")

## -------------------------------------------------------------------------
## 13. DOES TECHFLATION PREDICT TAIL CONNECTEDNESS?
## -------------------------------------------------------------------------
header("13. PREDICTIVE REGRESSIONS")
## Time-domain TVP-VAR connectedness of the six-variable system (no rolling window)
tvp6 <- quiet(ConnectednessApproach(qdat, model = "TVP-VAR", connectedness = "Time", nlag = QVAR_NLAG, nfore = QVAR_H,
                                    VAR_config = list(TVPVAR = list(kappa1 = 0.99, kappa2 = 0.99, prior = "BayesPrior", gamma = 0.1))))
pol <- data.frame(date = as.Date(rownames(tvp6$TCI)), TCI_tvp = as.numeric(tvp6$TCI))
for (tau in c(0.05, 0.5, 0.95)) pol <- merge(pol, setNames(tci_ts[tci_ts$tau == tau, c("date", "TCI")], c("date", paste0("TCI_q", tau))), by = "date", all.x = TRUE)
pol <- merge(pol, master[, c("date", "cpi_tech_g", "ppi_broad_g", "epu", "gpr", intersect("d_vix", names(master)))], by = "date")
pol$tail_premium <- (pol$TCI_q0.05 + pol$TCI_q0.95) / 2 - pol$TCI_q0.5
save_tab(pol, "11_predictive", "predictive_series.csv")
pred <- do.call(rbind, lapply(c("TCI_tvp", "tail_premium"), function(dv) do.call(rbind, lapply(c(1, 3, 6), function(h) {
  d <- pol[!is.na(pol[[dv]]), ]
  n <- nrow(d); d$fut <- c(d[[dv]][-(1:h)], rep(NA, h)) - d[[dv]]
  ctrl <- intersect(c("epu", "gpr", "d_vix"), CONTROLS)
  f <- as.formula(paste("fut ~ ppi_broad_g + cpi_tech_g +", paste(ctrl, collapse = " + ")))
  hh <- hac_coefs(lm(f, data = d), lag = max(h, 4))
  cbind(dependent = paste0("change in ", dv, " over next ", h, "m"), hh[hh$term %in% c("ppi_broad_g", "cpi_tech_g"), ])
}))))
save_tab(pred, "11_predictive", "predictive_regressions.csv")
regp <- REGIMES[[2]]$reg[match(pol$date, master$date)]
pr_b <- do.call(rbind, lapply(c("TCI_tvp", "TCI_q0.05", "TCI_q0.95", "tail_premium"), function(v) {
  d <- data.frame(y = pol[[v]], hi = as.numeric(regp == "High"))[!is.na(regp) & regp != "Mid" & !is.na(pol[[v]]), ]
  h <- hac_coefs(lm(y ~ hi, data = d), lag = 12)
  data.frame(measure = v, mean_low = mean(d$y[d$hi == 0]), mean_high = mean(d$y[d$hi == 1]), diff = h$estimate[2], hac_p = h$p_value[2])
}))
save_tab(pr_b, "11_predictive", "connectedness_by_techflation_regime.csv")
save_fig(ggplot(pol, aes(date, TCI_tvp)) + geom_line() + theme_minimal() + labs(x = NULL, y = "TVP-VAR TCI (six variables)"),
         "11_predictive", "TVP_TCI.png", 10, 4)
note("Predictive: PPI-tech predicting 1m-ahead change in TVP TCI: coef ", fmt(pred$estimate[pred$term == "ppi_broad_g"][1]),
     " p ", fmt(pred$p_value[pred$term == "ppi_broad_g"][1]))

## -------------------------------------------------------------------------
## END OF PART I: save the monthly dataset; Part II reads it back from this CSV
## (15 significant digits).
## -------------------------------------------------------------------------
DIR_FD <- file.path(OUTROOT, "data"); dir.create(DIR_FD, showWarnings = FALSE)
master_file <- file.path(DIR_FD, "master_monthly_dataset_with_derived.csv")
write.csv(master, master_file, row.names = FALSE)
note("\nPart I finished: ", format(Sys.time()))

## =========================================================================
## PART II. PORTFOLIO REGIME TESTS, SLOPE-BREAK TESTS, BROAD TECH ETFS, LAG
## CHOICE, PLACEBO DATES. Outputs: detailed_output/additional/<section>
## =========================================================================
master <- read.csv(master_file, stringsAsFactors = FALSE)
master$date <- as.Date(master$date)
N <- nrow(master)
RUN_A1 <- TRUE; RUN_A2 <- TRUE; RUN_A3 <- TRUE; RUN_A4 <- TRUE
N_PERM <- 2000          # permutations for the regime-difference test
N_SIM  <- 20000         # simulations for sup-Wald p-values
for (s in c("A1_portfolio_regime_test", "A2_slope_break_test", "A3_alternative_AI_index", "A4_lag_choice")) {
  dir.create(file.path(DET, "additional", s, "tables"),  recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(DET, "additional", s, "figures"), recursive = TRUE, showWarnings = FALSE)
}
save_tab_a <- function(df, sec, name) {
  df <- as.data.frame(df); num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], function(v) signif(v, 6))
  write.csv(df, file.path(DET, "additional", sec, "tables", name), row.names = FALSE)
}
save_fig_a <- function(p, sec, name, w = 10, h = 6)
  ggsave(file.path(DET, "additional", sec, "figures", name), p, width = w, height = h, dpi = 200, bg = "white")

## -------------------------------------------------------------------------
## 0. ETF DATA (Yahoo Finance; cached in data/raw)
## -------------------------------------------------------------------------
header("0. ETF DATA")
ETFS <- c(QQQ = "QQQ", XLK = "XLK", SOXX = "SOXX")
get_etf <- function(tk) {
  path <- file.path(DIR_RAW, paste0("yahoo_", tk, ".csv"))
  if (!FORCE_DOWNLOAD && file.exists(path)) { d <- read.csv(path); d$date <- as.Date(d$date); return(d) }
  for (i in 1:3) {
    d <- tryCatch({
      x <- quantmod::getSymbols(tk, src = "yahoo", from = "1999-01-01", to = Sys.Date() + 1, auto.assign = FALSE, warnings = FALSE)
      data.frame(date = as.Date(index(x)), value = as.numeric(quantmod::Ad(x)))
    }, error = function(e) { message("  attempt ", i, " failed for ", tk, ": ", conditionMessage(e)); NULL })
    if (!is.null(d)) { write.csv(d, path, row.names = FALSE); return(d) }
    Sys.sleep(2 * i)
  }
  NULL
}
current_month <- month_floor(Sys.Date())
etf_have <- character(0)
for (nm in names(ETFS)) {
  d <- get_etf(ETFS[[nm]])
  if (is.null(d)) { note("WARNING: ", nm, " could not be downloaded; analyses with it are skipped."); next }
  d <- d[!is.na(d$value) & d$value > 0, ]
  d$month <- month_floor(d$date); d <- d[order(d$date), ]
  m <- d[!duplicated(d$month, fromLast = TRUE), c("month", "value")]
  m <- m[m$month < current_month, ]
  m$r <- c(NA, 100 * diff(log(m$value)))
  col <- paste0("r_", nm)
  master[[col]] <- m$r[match(master$date, m$month)]
  if (sum(!is.na(master[[col]])) >= N - 1) etf_have <- c(etf_have, col)
  else note("WARNING: ", nm, " does not cover the full sample; skipped.")
}
ETF_COLS <- etf_have
note("ETFs available for the full sample: ", paste(lab(ETF_COLS), collapse = ", "))

CONTROLS <- intersect(c("r_GSPC", "d_gs2", "d_vix", "epu", "gpr"), names(master))
CONTROLS <- CONTROLS[sapply(CONTROLS, function(v) mean(!is.na(master[[v]])) > 0.9)]
Y2 <- c("r_AI_index", "r_Clean_index", ETF_COLS); X2 <- c("cpi_tech_g", "ppi_broad_g")

## -------------------------------------------------------------------------
## Helpers for Part II
## -------------------------------------------------------------------------
R  <- function(v) exp(master[[v]] / 100) - 1
RF <- master$rf / 100
lw_hac2 <- function(rb, rp) {
  ok <- complete.cases(rb, rp); a <- rb[ok]; b <- rp[ok]
  Y <- cbind(a, b, a^2, b^2); mu <- colMeans(Y)
  va <- mu[3] - mu[1]^2; vb <- mu[4] - mu[2]^2
  diff <- mu[2] / sqrt(vb) - mu[1] / sqrt(va)
  grad <- c(-mu[3] / va^1.5, mu[4] / vb^1.5, mu[1] / (2 * va^1.5), -mu[2] / (2 * vb^1.5))
  V <- sandwich::lrvar(Y, type = "Andrews", prewhite = FALSE)
  se <- sqrt(as.numeric(t(grad) %*% V %*% grad))
  data.frame(sharpe_a = unname(mu[1] / sqrt(va)), sharpe_b = unname(mu[2] / sqrt(vb)),
             diff = unname(diff), se = se, p = 2 * pnorm(-abs(diff / se)), n = length(a))
}
port_ret <- function(rb, ra, w = 0.5) w * ra + (1 - w) * rb
rt_regime <- function(x, lag = 2, hi_p = 2 / 3, lo_p = 1 / 3, burn = 36) {
  n <- length(x); s <- c(rep(NA, lag), x[1:(n - lag)]); reg <- rep(NA_character_, n)
  for (t in seq_len(n)) {
    hist <- x[seq_len(max(0, t - lag))]
    if (length(hist) < burn || is.na(s[t])) next
    qh <- quantile(hist, hi_p); ql <- quantile(hist, lo_p)
    reg[t] <- if (s[t] > qh) "High" else if (s[t] <= ql) "Low" else "Mid"
  }
  reg
}
insample_tercile <- function(x) { q <- quantile(x, c(1 / 3, 2 / 3)); ifelse(x > q[2], "High", ifelse(x <= q[1], "Low", "Mid")) }
REGIMES_A <- list(
  "R0 CPI-tech in-sample tercile, same month" = insample_tercile(master$cpi_tech_g),
  "R1 CPI-tech real-time tercile, lag 2" = rt_regime(master$cpi_tech_g),
  "R2 PPI-tech real-time tercile, lag 2" = rt_regime(master$ppi_broad_g))
qvar_set <- function(vars, nlag = 2, H = QVAR_H, window = QVAR_WINDOW) {
  dat <- xts_of(vars)
  res <- lapply(QVAR_TAUS, function(tau) run_qvar(dat, tau, nlag, H, window))
  if (any(vapply(res, is.null, logical(1)))) return(NULL)
  summarise_qvar(res, QVAR_TAUS)
}

event_reg2 <- function(y, x, ev, W, controls = character(0)) {
  lo <- seq(ev, by = paste0("-", W, " months"), length.out = 2)[2]
  hi <- seq(ev, by = paste0(W, " months"), length.out = 2)[2]
  d <- master[master$date >= lo & master$date < hi, ]
  d$D <- as.numeric(d$date >= ev); d$y <- d[[y]]; d$x <- d[[x]]
  d <- d[complete.cases(d[, c("y", "x", controls)]), ]
  if (nrow(d) < (2 * W - 6)) return(NULL)
  f <- as.formula(paste("y ~ x * D", if (length(controls)) paste("+", paste(controls, collapse = " + ")) else ""))
  h <- hac_coefs(lm(f, data = d))
  data.frame(change = h$estimate[h$term == "x:D"], hac_se = h$hac_se[h$term == "x:D"],
             t_stat = h$t_stat[h$term == "x:D"], p_value = h$p_value[h$term == "x:D"], n = nrow(d))
}

set.seed(20261216)   # seed for Part II (permutations and simulations)

## -------------------------------------------------------------------------
## A1. PORTFOLIO: IS THE GAIN TECHFLATION-SPECIFIC? IS AI SPECIAL?
## -------------------------------------------------------------------------
if (RUN_A1) {
  header("A1. PORTFOLIO REGIME TEST")
  SEC <- "A1_portfolio_regime_test"
  BASES_A  <- c("r_GSPC", "r_IEF", "r_GLD", "r_USO")
  ADDONS_A <- c("r_AI_index", "r_Clean_index", ETF_COLS)
  sr <- function(x) mean(x) / sd(x)
  
  ## (a) Difference-in-differences of Sharpe gains: [SR(port)-SR(base)]_High - [..]_Low
  a1 <- list()
  for (rd in names(REGIMES_A)) {
    reg <- REGIMES_A[[rd]]
    for (b in BASES_A) for (a in ADDONS_A) {
      eb <- R(b) - RF; ep <- port_ret(R(b), R(a)) - RF
      iH <- which(reg == "High"); iL <- which(reg == "Low")
      tH <- lw_hac2(eb[iH], ep[iH]); tL <- lw_hac2(eb[iL], ep[iL])
      D <- tH$diff - tL$diff; se <- sqrt(tH$se^2 + tL$se^2)
      ## permutation test: reshuffle High/Low labels across the pooled months
      pool <- c(iH, iL); nH <- length(iH)
      perm <- replicate(N_PERM, { s <- sample(pool); h <- s[1:nH]; l <- s[-(1:nH)]
      (sr(ep[h]) - sr(eb[h])) - (sr(ep[l]) - sr(eb[l])) })
      a1[[length(a1) + 1]] <- data.frame(regime_def = rd, base = lab(b), addon = lab(a),
                                         gain_high = tH$diff, se_high = tH$se, p_high = tH$p, n_high = tH$n,
                                         gain_low = tL$diff, se_low = tL$se, p_low = tL$p, n_low = tL$n,
                                         high_minus_low = D, se_diff = se, p_diff_HAC = 2 * pnorm(-abs(D / se)),
                                         p_diff_permutation = mean(abs(perm) >= abs(D)))
    }
  }
  a1 <- do.call(rbind, a1)
  a1$p_diff_HAC_holm <- ave(a1$p_diff_HAC, a1$regime_def, a1$addon, FUN = function(p) p.adjust(p, "holm"))
  save_tab_a(a1, SEC, "A1a_sharpe_gain_high_vs_low_regime.csv")
  ai1 <- a1[a1$addon == "AI" & grepl("^R1", a1$regime_def), ]
  note("AI add-on, R1 regime: gain High minus Low = ", paste0(ai1$base, " ", fmt(ai1$high_minus_low), " (p ", fmt(ai1$p_diff_HAC), ")", collapse = "; "))
  note("Regime differences significant at 5% (HAC) for any add-on/base, by definition: ",
       paste0(names(REGIMES_A), ": ", sapply(names(REGIMES_A), function(r) sum(a1$p_diff_HAC[a1$regime_def == r] < 0.05)),
              "/", sapply(names(REGIMES_A), function(r) sum(a1$regime_def == r)), collapse = "; "))
  
  ## (b) Is the AI basket better than generic tech? SR(base+AI) vs SR(base+ETF)
  a1b <- list()
  for (rd in c("Full sample", names(REGIMES_A))) for (rg in c("All", "High", "Low")) {
    if (rd == "Full sample" && rg != "All") next
    if (rd != "Full sample" && rg == "All") next
    idx <- if (rd == "Full sample") seq_len(N) else which(REGIMES_A[[rd]] == rg)
    for (b in BASES_A) for (e in ETF_COLS) {
      pa <- port_ret(R(b), R("r_AI_index")) - RF; pe <- port_ret(R(b), R(e)) - RF
      t <- lw_hac2(pe[idx], pa[idx])
      a1b[[length(a1b) + 1]] <- data.frame(sample = rd, regime = rg, base = lab(b), benchmark_addon = lab(e),
                                           sharpe_base_plus_ETF = t$sharpe_a, sharpe_base_plus_AI = t$sharpe_b, AI_minus_ETF = t$diff, p = t$p, n = t$n)
    }
  }
  a1b <- do.call(rbind, a1b)
  save_tab_a(a1b, SEC, "A1b_AI_basket_vs_generic_tech_addon.csv")
  fs <- a1b[a1b$sample == "Full sample", ]
  note("Full sample, 50/50 with each base: AI basket beats ", paste(unique(fs$benchmark_addon), collapse = "/"),
       " at 5% in ", sum(fs$p < 0.05 & fs$AI_minus_ETF > 0), " of ", nrow(fs), " comparisons.")
  
  ## (c) Unconditional gains (all months) for every add-on
  a1c <- do.call(rbind, lapply(BASES_A, function(b) do.call(rbind, lapply(ADDONS_A, function(a) {
    if (a == b) return(NULL)
    t <- lw_hac2(R(b) - RF, port_ret(R(b), R(a)) - RF)
    data.frame(base = lab(b), addon = lab(a), sharpe_base = t$sharpe_a, sharpe_port = t$sharpe_b, gain = t$diff, p = t$p, n = t$n)
  }))))
  save_tab_a(a1c, SEC, "A1c_unconditional_sharpe_gain_all_addons.csv")
  
  fd <- a1[grepl("^R1", a1$regime_def), ]
  fl <- rbind(data.frame(base = fd$base, addon = fd$addon, regime = "High techflation", gain = fd$gain_high, se = fd$se_high),
              data.frame(base = fd$base, addon = fd$addon, regime = "Low techflation",  gain = fd$gain_low,  se = fd$se_low))
  p_a1 <- ggplot(fl, aes(addon, gain, fill = regime)) +
    geom_col(position = position_dodge(0.8), width = 0.75) +
    geom_errorbar(aes(ymin = gain - 1.96 * se, ymax = gain + 1.96 * se), position = position_dodge(0.8), width = 0.25) +
    geom_hline(yintercept = 0) + facet_wrap(~base, ncol = 2) +
    labs(x = "Add-on (50/50 with base asset)", y = "Sharpe-ratio gain (monthly, excess returns)", fill = NULL,
         title = "Sharpe gain from adding each asset, by real-time techflation regime (R1)",
         subtitle = "Error bars: 95% intervals from Ledoit-Wolf HAC standard errors") +
    theme_minimal() + theme(legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))
  save_fig_a(p_a1, SEC, "FigA1_sharpe_gain_by_regime_and_addon.png", 12, 8)
}

## -------------------------------------------------------------------------
## A2. SUP-WALD TEST FOR A BREAK IN THE TECHFLATION SLOPE ONLY
## -------------------------------------------------------------------------
if (RUN_A2) {
  header("A2. SLOPE-ONLY BREAK TEST")
  SEC <- "A2_slope_break_test"
  TRIM <- 0.15
  ## Asymptotic null distribution of sup_{pi in [TRIM, 1-TRIM]} of a 1-restriction
  ## Wald process: sup (W(pi) - pi W(1))^2 / (pi (1 - pi)), simulated.
  sim_supW <- function(nsim = N_SIM, m = 1000, trim = TRIM, chunk = 2000) {
    pis <- (1:m) / m; keep <- pis >= trim & pis <= 1 - trim; out <- numeric(0)
    while (length(out) < nsim) {
      k <- min(chunk, nsim - length(out))
      W <- t(apply(matrix(rnorm(k * m, sd = sqrt(1 / m)), k, m), 1, cumsum))
      BB <- W - outer(W[, m], pis)
      stat <- sweep(BB[, keep, drop = FALSE]^2, 2, pis[keep] * (1 - pis[keep]), "/")
      out <- c(out, apply(stat, 1, max))
    }
    out
  }
  null_supW <- sim_supW()
  cv <- quantile(null_supW, c(0.90, 0.95, 0.99))
  save_tab_a(data.frame(level = c("10%", "5%", "1%"), critical_value = as.numeric(cv), trimming = TRIM, n_sim = N_SIM),
             SEC, "A2a_simulated_critical_values.csv")
  note("Simulated sup-Wald critical values (1 restriction, 15% trimming): 10% ", fmt(cv[1], 2), ", 5% ", fmt(cv[2], 2), ", 1% ", fmt(cv[3], 2))
  
  slope_supwald <- function(y, x, ctrl = character(0), intercept_break = FALSE) {
    d <- master[, c("date", y, x, ctrl)]; d <- d[complete.cases(d), ]
    names(d)[2:3] <- c("y", "x"); n <- nrow(d)
    ks <- ceiling(TRIM * n):floor((1 - TRIM) * n)
    base_f <- paste("y ~ x", if (length(ctrl)) paste("+", paste(ctrl, collapse = " + ")) else "")
    W <- sapply(ks, function(k) {
      d$D <- as.numeric(seq_len(n) > k); d$xD <- d$x * d$D
      f <- as.formula(paste(base_f, "+ xD", if (intercept_break) "+ D" else ""))
      fit <- lm(f, data = d); V <- hac_vcov(fit)
      unname(coef(fit)["xD"]^2 / V["xD", "xD"])
    })
    ev_W <- sapply(EVENT_DATES, function(ev) { k <- max(which(d$date < ev)); if (k %in% ks) W[ks == k] else NA })
    list(dates = d$date[ks + 1], W = W, supW = max(W), arg = d$date[ks[which.max(W)] + 1], ev_W = ev_W)
  }
  a2 <- list(); a2_paths <- list()
  for (spec in c("no controls", "with controls", "with controls + intercept break")) for (y in Y2) for (x in X2) {
    ctrl <- if (spec == "no controls") character(0) else CONTROLS
    r <- slope_supwald(y, x, ctrl, intercept_break = grepl("intercept", spec))
    a2[[length(a2) + 1]] <- data.frame(spec = spec, returns = lab(y), techflation = lab(x),
                                       supWald = r$supW, p_value = mean(null_supW >= r$supW), break_month = format(r$arg, "%Y-%m"),
                                       W_at_Mar2020 = r$ev_W[1], W_at_Jan2022 = r$ev_W[2], W_at_Oct2022 = r$ev_W[3], W_at_Jan2023 = r$ev_W[4])
    if (spec == "with controls") a2_paths[[length(a2_paths) + 1]] <- data.frame(date = r$dates, W = r$W, series = paste(lab(y), "on", lab(x)))
  }
  a2 <- do.call(rbind, a2)
  a2$p_holm <- ave(a2$p_value, a2$spec, FUN = function(p) p.adjust(p, "holm"))
  save_tab_a(a2, SEC, "A2b_supWald_slope_break_tests.csv")
  sw <- a2[a2$spec == "with controls", ]
  note("Slope-only sup-Wald (with controls): ", paste0(sw$returns, "~", sw$techflation, " supW=", fmt(sw$supWald, 2),
                                                       " p=", fmt(sw$p_value), " [", sw$break_month, "]", collapse = "; "))
  pw <- do.call(rbind, a2_paths)
  save_tab_a(pw, SEC, "A2c_wald_sequence_with_controls.csv")
  p_a2 <- ggplot(pw, aes(date, W)) + geom_line() +
    geom_hline(yintercept = cv[2], linetype = "dashed", colour = "firebrick") +
    geom_vline(xintercept = EVENT_DATES, linetype = "dotted", colour = "grey40") +
    facet_wrap(~series, ncol = 2) + theme_minimal() +
    labs(x = "Candidate break month", y = "HAC Wald statistic (slope break only)",
         title = "Sequence of Wald statistics for a break in techflation sensitivity (with controls)",
         subtitle = "Dashed red: simulated 5% critical value of the sup-Wald test; dotted: candidate events")
  save_fig_a(p_a2, SEC, "FigA2_wald_sequence_slope_break.png", 12, 2.6 * ceiling(length(unique(pw$series)) / 2))
}

## -------------------------------------------------------------------------
## A3. ALTERNATIVE AI INDEX (QQQ, XLK, SOXX)
## -------------------------------------------------------------------------
if (RUN_A3) {
  header("A3. ALTERNATIVE AI INDEX")
  SEC <- "A3_alternative_AI_index"
  eqs <- c("r_AI_index", ETF_COLS, "r_Clean_index")
  a3a <- do.call(rbind, lapply(eqs, function(v) {
    x <- master[[v]]; e <- 100 * (R(v) - RF)
    b <- coef(lm(x ~ master$r_GSPC))[2]
    data.frame(series = lab(v), mean_monthly = mean(x), sd = sd(x), sharpe_excess = mean(e) / sd(e),
               corr_with_AI_basket = cor(x, master$r_AI_index), beta_SP500 = unname(b))
  }))
  save_tab_a(a3a, SEC, "A3a_descriptives_AI_basket_vs_ETFs.csv")
  hind <- do.call(rbind, lapply(ETF_COLS, function(e) cbind(comparison = paste("AI basket minus", lab(e)),
                                                            hac_coefs(lm(I(master$r_AI_index - master[[e]]) ~ 1))[, -1])))
  save_tab_a(hind, SEC, "A3b_AI_basket_excess_return_over_ETFs.csv")
  note("AI basket monthly return minus ETF: ", paste0(hind$comparison, " = ", fmt(hind$estimate, 2), "% (p ", fmt(hind$p_value), ")", collapse = "; "))
  
  a3q <- list(); a3pair <- list()
  for (e in c("r_AI_index", ETF_COLS)) for (p in c(1, 2)) {
    vv <- c(e, "r_Clean_index", "cpi_tech_g", "ppi_broad_g", "epu", "gpr")
    s <- qvar_set(vv, nlag = p)
    if (is.null(s)) next
    nt <- s$net[s$net$variable %in% c(e, "r_Clean_index"), ]
    a3q[[length(a3q) + 1]] <- data.frame(tech_series = lab(e), lags = p, tau = s$tci$tau, TCI = s$tci$TCI,
                                         ratio_to_median = s$tci$TCI / s$tci$TCI[s$tci$tau == 0.5],
                                         NET_tech = nt$NET[nt$variable == e], NET_Clean = nt$NET[nt$variable == "r_Clean_index"])
    pr <- s$npdc[s$npdc$transmitter %in% c("cpi_tech_g", "ppi_broad_g") & s$npdc$receiver == e, ]
    a3pair[[length(a3pair) + 1]] <- data.frame(tech_series = lab(e), lags = p, tau = pr$tau,
                                               transmitter = lab(pr$transmitter), net_to_tech_series = pr$net_to)
  }
  if (length(a3q)) {
    a3q <- do.call(rbind, a3q); a3pair <- do.call(rbind, a3pair)
    save_tab_a(a3q, SEC, "A3c_QVAR_TCI_and_NET_with_alternative_AI_series.csv")
    save_tab_a(a3pair, SEC, "A3d_net_transmission_techflation_to_AI_series.csv")
    p_a3 <- ggplot(a3q, aes(tau, NET_tech, colour = tech_series)) + geom_hline(yintercept = 0) + geom_line() + geom_point() +
      facet_wrap(~paste0("p = ", lags)) + theme_minimal() +
      labs(x = "Quantile", y = "NET connectedness of the AI/tech series (>0 = net transmitter)", colour = NULL,
           title = "Is the AI basket's tail role shared by broad tech ETFs?") + theme(legend.position = "bottom")
    save_fig_a(p_a3, SEC, "FigA3_NET_AI_vs_ETFs_by_quantile.png", 11, 5)
  } else note("A3: all QVAR runs failed or were stopped; see messages above.")
  a3e <- list()
  for (e in c("r_AI_index", ETF_COLS)) for (x in X2) for (W in c(24, 36)) for (k in seq_along(EVENT_DATES)) {
    r <- event_reg2(e, x, EVENT_DATES[k], W, CONTROLS)
    if (!is.null(r)) a3e[[length(a3e) + 1]] <- cbind(series = lab(e), techflation = lab(x), window_months = W, event_label = EVENT_LABELS[k], r)
  }
  a3e <- do.call(rbind, a3e)
  a3e$p_holm <- ave(a3e$p_value, a3e$series, a3e$window_months, FUN = function(p) p.adjust(p, "holm"))
  save_tab_a(a3e, SEC, "A3e_event_regressions_AI_vs_ETFs_with_controls.csv")
  note("Event regressions with controls (all windows): Holm-significant ",
       paste0(unique(a3e$series), " ", sapply(unique(a3e$series), function(s) sum(a3e$p_holm[a3e$series == s] < 0.05)), "/",
              sapply(unique(a3e$series), function(s) sum(a3e$series == s)), collapse = "; "))
}

## -------------------------------------------------------------------------
## A4. LAG CHOICE: p = 1 (information criteria) vs p = 2
## -------------------------------------------------------------------------
if (RUN_A4) {
  header("A4. LAG CHOICE")
  SEC <- "A4_lag_choice"
  QVARS <- c("r_AI_index", "r_Clean_index", "cpi_tech_g", "ppi_broad_g", "epu", "gpr")
  ## lag selection by information criteria, full sample and by sub-period
  ls_tab <- do.call(rbind, lapply(list(c("Full sample", NA), c("2007-2016", "2016-12-01"), c("2017-2026", "2017-01-01")), function(s) {
    d <- master[, QVARS]
    if (s[1] == "2007-2016") d <- master[master$date <= as.Date(s[2]), QVARS]
    if (s[1] == "2017-2026") d <- master[master$date >= as.Date(s[2]), QVARS]
    sel <- vars::VARselect(d, lag.max = 6, type = "const")$selection
    data.frame(sample = s[1], criterion = names(sel), lag = as.integer(sel))
  }))
  save_tab_a(ls_tab, SEC, "A4a_lag_selection_full_and_subsamples.csv")
  base <- list(`p=1` = qvar_set(QVARS, nlag = 1), `p=2` = qvar_set(QVARS, nlag = 2))
  if (is.null(base[["p=1"]]) || is.null(base[["p=2"]])) stop("Baseline QVAR runs for A4 failed; see KEY_RESULTS.txt")
  a4tci <- do.call(rbind, lapply(names(base), function(k) data.frame(lags = k, base[[k]]$tci,
                                                                     ratio_to_median = base[[k]]$tci$TCI / base[[k]]$tci$TCI[base[[k]]$tci$tau == 0.5])))
  save_tab_a(a4tci, SEC, "A4b_TCI_by_quantile_p1_vs_p2.csv")
  a4net <- merge(setNames(base[["p=1"]]$net, c("tau", "variable", "NET_p1", "TO_p1", "FROM_p1")),
                 setNames(base[["p=2"]]$net, c("tau", "variable", "NET_p2", "TO_p2", "FROM_p2")), by = c("tau", "variable"))
  a4net$variable <- lab(a4net$variable); a4net$same_sign <- sign(a4net$NET_p1) == sign(a4net$NET_p2)
  save_tab_a(a4net, SEC, "A4c_NET_TO_FROM_p1_vs_p2.csv")
  pw1 <- merge(setNames(base[["p=1"]]$npdc, c("tau", "transmitter", "receiver", "net_to_p1")),
               setNames(base[["p=2"]]$npdc, c("tau", "transmitter", "receiver", "net_to_p2")), by = c("tau", "transmitter", "receiver"))
  pw1 <- pw1[pw1$net_to_p1 > 0 | pw1$net_to_p2 > 0, ]   # one row per pair: keep the direction with positive value
  pw1$same_direction <- sign(pw1$net_to_p1) == sign(pw1$net_to_p2)
  pw1$transmitter <- lab(pw1$transmitter); pw1$receiver <- lab(pw1$receiver)
  save_tab_a(pw1, SEC, "A4d_pairwise_p1_vs_p2.csv")
  note("p=1 TCI by quantile: ", paste0("q", a4tci$tau[a4tci$lags == "p=1"], "=", fmt(a4tci$TCI[a4tci$lags == "p=1"], 1), collapse = ", "),
       "; ratios ", fmt(a4tci$ratio_to_median[a4tci$lags == "p=1"][1], 2), " / ", fmt(a4tci$ratio_to_median[a4tci$lags == "p=1"][5], 2))
  note("NET sign agreement p1 vs p2: ", sum(a4net$same_sign), "/", nrow(a4net),
       "; AI NET p1: ", paste0("q", a4net$tau[a4net$variable == "AI"], "=", fmt(a4net$NET_p1[a4net$variable == "AI"], 2), collapse = ", "))
  ## sensitivity around p = 1
  v1 <- data.frame(name = c("p=1, W=60, H=10", "p=1, W=48", "p=1, W=84", "p=1, W=120", "p=1, H=5", "p=1, H=20"),
                   window = c(60, 48, 84, 120, 60, 60), H = c(10, 10, 10, 10, 5, 20), stringsAsFactors = FALSE)
  a4s <- do.call(rbind, lapply(seq_len(nrow(v1)), function(i) {
    s <- if (i == 1) base[["p=1"]] else qvar_set(QVARS, nlag = 1, H = v1$H[i], window = v1$window[i])
    if (is.null(s)) return(NULL)
    nt <- s$net[s$net$variable %in% c("r_AI_index", "r_Clean_index"), ]
    data.frame(variant = v1$name[i], tau = s$tci$tau, TCI = s$tci$TCI, ratio_to_median = s$tci$TCI / s$tci$TCI[s$tci$tau == 0.5],
               NET_AI = nt$NET[nt$variable == "r_AI_index"], NET_Clean = nt$NET[nt$variable == "r_Clean_index"])
  }))
  save_tab_a(a4s, SEC, "A4e_sensitivity_around_p1.csv")
  ## techflation vs headline inflation at p = 1
  if (all(c("cpi_head_g", "ppi_head_g", "cpi_tech_orth", "ppi_broad_orth") %in% names(master))) {
    sets <- list("Techflation (baseline)" = QVARS,
                 "Headline inflation" = c("r_AI_index", "r_Clean_index", "cpi_head_g", "ppi_head_g", "epu", "gpr"),
                 "Techflation orthogonal to headline" = c("r_AI_index", "r_Clean_index", "cpi_tech_orth", "ppi_broad_orth", "epu", "gpr"))
    a4hl <- do.call(rbind, lapply(names(sets), function(k) {
      s <- if (k == "Techflation (baseline)") base[["p=1"]] else qvar_set(sets[[k]], nlag = 1)
      if (is.null(s)) return(NULL)
      data.frame(set = k, s$tci, ratio_to_median = s$tci$TCI / s$tci$TCI[s$tci$tau == 0.5])
    }))
    save_tab_a(a4hl, SEC, "A4f_headline_three_systems_p1.csv")
  }
  ## figures: network and NPDC heatmap at p = 1
  GROUP <- c(r_AI_index = "Equities", r_Clean_index = "Equities", cpi_tech_g = "Techflation",
             ppi_broad_g = "Techflation", epu = "Macro risk", gpr = "Macro risk")
  GCOL <- c(Equities = "#2E8B57", Techflation = "#D2691E", `Macro risk` = "#B22222")
  plot_network <- function(npdc, tau, thr = 0.25) {
    nodes <- data.frame(name = QVARS, ang = pi / 2 - 2 * pi * (seq_along(QVARS) - 1) / length(QVARS))
    nodes$x <- cos(nodes$ang); nodes$y <- sin(nodes$ang); nodes$group <- GROUP[nodes$name]
    e <- npdc[npdc$tau == tau & npdc$net_to > thr, ]
    e$x0 <- nodes$x[match(e$transmitter, nodes$name)]; e$y0 <- nodes$y[match(e$transmitter, nodes$name)]
    e$x1 <- nodes$x[match(e$receiver, nodes$name)];    e$y1 <- nodes$y[match(e$receiver, nodes$name)]
    sh <- 0.17
    e$xs <- e$x0 + sh * (e$x1 - e$x0); e$ys <- e$y0 + sh * (e$y1 - e$y0)
    e$xe <- e$x1 - sh * (e$x1 - e$x0); e$ye <- e$y1 - sh * (e$y1 - e$y0); e$group <- GROUP[e$transmitter]
    ggplot() +
      geom_curve(data = e, aes(x = xs, y = ys, xend = xe, yend = ye, linewidth = net_to, colour = group),
                 curvature = 0.15, alpha = 0.75, arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
      geom_point(data = nodes, aes(x, y, colour = group), size = 15) +
      geom_text(data = nodes, aes(x, y, label = lab(name)), colour = "white", size = 2.6, fontface = "bold") +
      scale_colour_manual(values = GCOL, name = NULL) + scale_linewidth(range = c(0.3, 2.5), guide = "none") +
      coord_equal(xlim = c(-1.3, 1.3), ylim = c(-1.3, 1.3)) + labs(title = paste0("q = ", tau)) +
      theme_void() + theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "bottom")
  }
  p4 <- wrap_plots(lapply(QVAR_TAUS, function(t) plot_network(base[["p=1"]]$npdc, t)), ncol = 3) +
    plot_layout(guides = "collect") + plot_annotation(title = "Net pairwise directional connectedness, p = 1 (arrow: transmitter -> receiver)")
  p4 <- p4 & theme(legend.position = "bottom")
  save_fig_a(p4, SEC, "FigA4a_network_p1.png", 15, 10)
  p_a4 <- ggplot(a4tci, aes(tau, TCI, colour = lags)) + geom_line() + geom_point() + theme_minimal() +
    labs(x = "Quantile", y = "Average TCI", colour = "VAR lags", title = "Total connectedness by quantile: p = 1 vs p = 2")
  save_fig_a(p_a4, SEC, "FigA4b_TCI_p1_vs_p2.png", 8, 5)
}

## -------------------------------------------------------------------------
## A5. PLACEBO-DATE TEST FOR THE AI BASKET AND THE TECH ETFS
## For every return series, techflation measure and event window, the change
## in sensitivity at each event is compared with the changes estimated at all
## months more than 12 months away from any candidate event.
## -------------------------------------------------------------------------
header("A5. PLACEBO DATES FOR AI AND TECH ETFS")
SEC <- "A3_alternative_AI_index"
a5_ev <- list(); a5_all <- list()
for (e in c("r_AI_index", ETF_COLS)) for (x in X2) for (W in c(24, 36)) {
  first_ok <- seq(min(master$date), by = paste0(W, " months"), length.out = 2)[2]
  last_ok  <- seq(max(master$date), by = paste0("-", W - 1, " months"), length.out = 2)[2]
  cand <- master$date[master$date >= first_ok & master$date <= last_ok]
  far <- sapply(cand, function(cd) all(abs(as.numeric(cd - EVENT_DATES)) > 365))
  tt <- sapply(cand, function(cd) { r <- event_reg2(e, x, cd, W, CONTROLS); if (is.null(r)) NA else r$t_stat })
  pool <- tt[far & !is.na(tt)]
  a5_all[[length(a5_all) + 1]] <- data.frame(series = lab(e), techflation = lab(x), window_months = W,
                                             date = cand, t_stat = tt, placebo = far)
  for (k in seq_along(EVENT_DATES)) {
    r <- event_reg2(e, x, EVENT_DATES[k], W, CONTROLS)
    if (is.null(r)) next
    a5_ev[[length(a5_ev) + 1]] <- data.frame(series = lab(e), techflation = lab(x), window_months = W,
                                             event_label = EVENT_LABELS[k], change = r$change, t_stat = r$t_stat, p_value = r$p_value,
                                             placebo_p = mean(abs(pool) >= abs(r$t_stat)), n_placebo = length(pool))
  }
}
a5_ev <- do.call(rbind, a5_ev)
save_tab_a(a5_ev, SEC, "A3f_placebo_date_test_AI_and_ETFs.csv")
save_tab_a(do.call(rbind, a5_all), SEC, "A3g_placebo_t_all_dates_AI_and_ETFs.csv")
sx <- a5_ev[a5_ev$series == lab("r_SOXX") & a5_ev$techflation == "CPI-tech" &
              a5_ev$event_label %in% c("Export controls", "AI capex surge"), ]
if (nrow(sx)) note("SOXX on CPI-tech, placebo p-values: ",
                   paste0(sx$event_label, " (+/-", sx$window_months, "m) p=", fmt(sx$p_value), ", placebo p=", fmt(sx$placebo_p), collapse = "; "))

## -------------------------------------------------------------------------
## DATA FOR SUBMISSION: the monthly dataset used in every estimate + codebook
## -------------------------------------------------------------------------
header("DATA FOR SUBMISSION")
SUBDIR <- file.path(OUTROOT, "data_for_submission")
dir.create(SUBDIR, recursive = TRUE, showWarnings = FALSE)
CODEBOOK <- data.frame(
  variable = c("date", "r_AI_index", "r_Clean_index", "n_AI", "n_Clean", "r_AI_normprice", "r_Clean_normprice",
               "r_GSPC", "r_IEF", "r_GLD", "r_USO", "r_QQQ", "r_XLK", "r_SOXX",
               "cpi_tech_g", "ppi_broad_g", "ppi_infra_g", "cpi_head_g", "ppi_head_g", "ppi_semi_g",
               "ppi_comp_g", "ppi_elec_g", "ppi_metal_g", "cpi_tech_orth", "ppi_broad_orth", "ppi_composite",
               "epu", "gpr", "fedfunds", "gs2", "tb3ms", "rf", "vix", "d_gs2", "d_vix"),
  description = c("Month (first day of the month)",
                  "AI index: equal-weighted average of NVDA, MSFT, GOOGL, AMZN, META, AVGO monthly returns (names enter when listed)",
                  "Clean-energy index: equal-weighted average of ICLN, TAN, FSLR, ENPH, NEE monthly returns (names enter when listed)",
                  "Number of AI constituents in the month", "Number of clean-energy constituents in the month",
                  "AI index from the average of prices normalised to 100 at each stock's first date (robustness, Appendix Table A2)",
                  "Clean-energy index from the average of prices normalised to 100 at each stock's first date (robustness, Appendix Table A2)",
                  "S&P 500 index", "iShares 7-10 Year Treasury Bond ETF", "SPDR Gold Shares ETF", "United States Oil Fund ETF",
                  "Invesco QQQ (Nasdaq-100) ETF", "Technology Select Sector SPDR ETF", "iShares Semiconductor ETF",
                  "CPI: information technology, hardware and services (CUSR0000SEEE, SA)",
                  "PPI: data processing and related services (PCU51825182)",
                  "PPI: IT infrastructure provisioning (PCU5182105182105)",
                  "CPI: all items (CPIAUCSL, SA)", "PPI: all commodities (PPIACO)",
                  "PPI: semiconductor and related devices (PCU334413334413)",
                  "PPI: electronic computers (PCU334111334111)", "PPI: industrial electric power (WPU0543)",
                  "PPI: primary nonferrous metals (WPU1022)",
                  "Residual of cpi_tech_g regressed on cpi_head_g", "Residual of ppi_broad_g regressed on ppi_head_g",
                  "First principal component of the six producer-side proxies (sign aligned with ppi_broad_g)",
                  "Economic policy uncertainty, news-based index (Baker, Bloom and Davis)",
                  "Geopolitical risk, historical index GPRH (Caldara and Iacoviello)",
                  "Effective federal funds rate (FEDFUNDS)", "2-year Treasury yield (GS2)", "3-month Treasury bill rate (TB3MS)",
                  "Monthly risk-free rate = tb3ms / 12", "CBOE VIX, monthly average of daily closes (VIXCLS)",
                  "Monthly change in gs2", "Monthly log change in vix"),
  unit = c("date", rep("monthly log return, %", 2), rep("count", 2), rep("monthly log return, %", 9),
           rep("monthly log growth, %", 9), rep("residual, %", 2), "standardised score",
           "index level", "index level", "% per year", "% per year", "% per year", "% per month", "index level",
           "percentage points", "log change, %"),
  source = c("", rep("Yahoo Finance adjusted closes; authors' calculation", 6), rep("Yahoo Finance adjusted closes", 7),
             rep("FRED, Federal Reserve Bank of St. Louis", 9), rep("authors' calculation", 3),
             "policyuncertainty.com", "matteoiacoviello.com", rep("FRED", 3), "authors' calculation", "FRED",
             rep("authors' calculation", 2)),
  stringsAsFactors = FALSE)
CODEBOOK <- CODEBOOK[CODEBOOK$variable %in% names(master), ]
sub_data <- master[, CODEBOOK$variable]
sub_data$date <- format(as.Date(sub_data$date), "%Y-%m-%d")
write.csv(sub_data, file.path(SUBDIR, "techflation_monthly_dataset.csv"), row.names = FALSE)
write.csv(CODEBOOK, file.path(SUBDIR, "codebook.csv"), row.names = FALSE)
note("Submission dataset: ", nrow(sub_data), " months x ", ncol(sub_data) - 1, " variables.")

## =========================================================================
## PART III. NUMBERED TABLES, FIGURES, APPENDIX AND WORD FILES
## Everything below reads the detailed outputs written above; no estimate is
## recomputed here.
## =========================================================================
header("PART III. FINAL TABLES, FIGURES AND WORD FILES")
DIR_MT <- file.path(OUTROOT, "main_tables")
DIR_MF <- file.path(OUTROOT, "main_figures")
DIR_AP <- file.path(OUTROOT, "appendix")
DIR_WR <- file.path(OUTROOT, "Word_ready")
for (d in c(DIR_MT, DIR_MF, DIR_AP, DIR_WR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

rd  <- function(sec, name) read.csv(file.path(DET, "tables", sec, name), stringsAsFactors = FALSE, check.names = FALSE)
rda <- function(sec, name) read.csv(file.path(DET, "additional", sec, "tables", name), stringsAsFactors = FALSE, check.names = FALSE)
fig_det  <- function(sec, name) file.path(DET, "figures", sec, name)
fig_deta <- function(sec, name) file.path(DET, "additional", sec, "figures", name)
num  <- function(x, d = 3) ifelse(is.na(x), "", formatC(as.numeric(x), format = "f", digits = d))
pval <- function(p) ifelse(is.na(p), "", ifelse(as.numeric(p) < 0.001, "<0.001", formatC(as.numeric(p), format = "f", digits = 3)))
with_p <- function(x, p, d = 3) ifelse(is.na(x), "", paste0(num(x, d), " (", pval(p), ")"))
stat_star <- function(x, p, d = 3) ifelse(is.na(x), "", paste0(num(x, d), stars(p)))
## tseries::adf.test and pp.test interpolate p-values from tables that stop at 0.01 and
## return 0.01 when the statistic lies beyond the 1% critical value; such cases are p < 0.01.
ur_p <- function(p) ifelse(!is.na(p) & p <= 0.01, 0.001, p)
qlab <- function(t) paste0("q = ", formatC(as.numeric(t), format = "f", digits = 2))
near <- function(a, b) abs(as.numeric(a) - as.numeric(b)) < 1e-9
ser_lab <- function(s) sub("_", " on ", s)          # "AI_CPI-tech" -> "AI on CPI-tech"
dfr <- function(...) data.frame(..., check.names = FALSE, stringsAsFactors = FALSE)
SAMPLE_TXT <- paste0(format(min(master$date), "%B %Y"), " to ", format(max(master$date), "%B %Y"), " (", N, " months)")

## Registry of numbered items --------------------------------------------------
T_ITEMS <- list(); F_ITEMS <- list(); A_ITEMS <- list()
add_table <- function(store, label, title, panels, notes) {
  item <- list(type = "table", label = label, title = title, panels = panels, notes = notes)
  dir <- if (store == "main") DIR_MT else DIR_AP
  stem <- gsub("[^A-Za-z0-9]+", "_", label)
  for (i in seq_along(panels)) {
    suffix <- if (length(panels) > 1) paste0("_Panel", LETTERS[i]) else ""
    write.csv(panels[[i]]$df, file.path(dir, paste0(stem, suffix, ".csv")), row.names = FALSE)
  }
  if (store == "main") T_ITEMS[[length(T_ITEMS) + 1]] <<- item else A_ITEMS[[length(A_ITEMS) + 1]] <<- item
}
add_figure <- function(store, label, title, file, notes) {
  item <- list(type = "figure", label = label, title = title, file = file, notes = notes)
  if (store == "main") F_ITEMS[[length(F_ITEMS) + 1]] <<- item else A_ITEMS[[length(A_ITEMS) + 1]] <<- item
}
panel <- function(name, d, widths = NULL) list(name = name, df = d, widths = widths)   # widths: column widths in inches (optional)
copy_fig <- function(src, label) {
  if (!file.exists(src)) { note("Missing figure for ", label, ": ", src); return(NA) }
  dst <- file.path(DIR_AP, paste0(gsub("[^A-Za-z0-9]+", "_", label), ".png"))
  file.copy(src, dst, overwrite = TRUE); dst
}
save_main_fig <- function(p, n, w, h) {
  f <- file.path(DIR_MF, paste0("Figure_", n, ".png"))
  ggsave(f, p, width = w, height = h, dpi = 300, bg = "white"); f
}
THEME_PAPER <- theme_minimal(base_size = 11) + theme(legend.position = "bottom", plot.title = element_text(size = 11))
NOTE_QVAR <- paste0("Quantile VAR with one lag, 60-month rolling window and 10-month forecast horizon (generalized forecast-error ",
                    "variance decomposition). Values are averages over the rolling windows. Sample: ", SAMPLE_TXT, ".")

## ============================== MAIN TABLES ==============================
## Table 1
t1 <- rd("01_descriptives", "descriptives_unitroot.csv")
tab1_df <- function(d) dfr(Variable = d$label, Mean = num(d$mean), Median = num(d$median), SD = num(d$sd),
                           Min = num(d$min), Max = num(d$max), Skewness = num(d$skewness),
                           `Excess kurtosis` = num(d$excess_kurtosis), JB = stat_star(d$JB, d$JB_p, 2),
                           ADF = stat_star(d$ADF, ur_p(d$ADF_p)), PP = stat_star(d$PP_Zalpha, ur_p(d$PP_p), 2))
add_table("main", "Table 1", "Descriptive statistics and unit-root tests",
          list(panel(NULL, tab1_df(t1[t1$variable %in% CORE, ]))),
          paste0("Sample: ", SAMPLE_TXT, ". AI, Clean, S&P 500, Treasuries, Gold and Oil are monthly log returns in percent; ",
                 "CPI-tech and PPI-tech are monthly log growth rates in percent; EPU and GPR are index levels. Kurtosis is excess ",
                 "kurtosis (zero for a normal distribution). JB is the Jarque-Bera normality statistic. ADF (augmented Dickey-Fuller) ",
                 "and PP (Phillips-Perron Z-alpha) test the null of a unit root in a regression with constant and linear trend. ",
                 "***, ** and * denote significance at the 1%, 5% and 10% levels."))

## Table 2
t2d <- rd("02_qvar", "qvar_tail_to_median_ratio_and_HAC_test.csv")
t2b <- rd("02_qvar", "qvar_NET_TO_FROM_by_quantile.csv")
net_wide <- function(d, vars, valcol = "NET", d2 = 2) {
  out <- dfr(Variable = lab(vars))
  for (t in QVAR_TAUS) out[[qlab(t)]] <- num(sapply(vars, function(v) d[[valcol]][d$variable == v & near(d$tau, t)]), d2)
  out
}
add_table("main", "Table 2", "Quantile connectedness: total connectedness and net position of each variable",
          list(panel("Panel A. Total connectedness index (TCI) by quantile",
                     dfr(Quantile = qlab(t2d$tau), `TCI (%)` = num(t2d$TCI, 2), `Ratio to median TCI` = num(t2d$ratio_to_median, 2),
                         `Gap to median TCI` = num(t2d$mean, 2), `HAC t-statistic` = ifelse(is.na(t2d$t_stat), "", stat_star(t2d$t_stat, t2d$p_value, 2)))),
               panel("Panel B. Net total directional connectedness (TO minus FROM)", net_wide(t2b, QVARS))),
          paste0(NOTE_QVAR, " Panel A: the gap is the average difference between the TCI at the given quantile and at the median; ",
                 "its t-statistic uses Newey-West standard errors with 60 lags. Panel B: positive values mark net transmitters of shocks ",
                 "and negative values net receivers. ***, ** and * denote significance at the 1%, 5% and 10% levels."))

## Table 3
hl_a <- rd("08_headline_inflation", "headline_TCI_by_quantile_three_systems.csv")
hl_d <- rd("08_headline_inflation", "headline_horse_race_FEVD_shares_8var_static.csv")
sets3 <- c("Techflation (baseline)", "Headline inflation", "Techflation orthogonal to headline")
short3 <- c("Techflation", "Headline inflation", "Orthogonalised techflation")
pA3 <- dfr(Quantile = qlab(QVAR_TAUS))
for (i in seq_along(sets3)) {
  s <- hl_a[hl_a$set == sets3[i], ]; med3 <- s$TCI[near(s$tau, 0.5)]
  v <- sapply(QVAR_TAUS, function(t) s$TCI[near(s$tau, t)])
  pA3[[paste0(short3[i], ": TCI")]] <- num(v, 2); pA3[[paste0(short3[i], ": ratio")]] <- num(v / med3, 2)
}
add_table("main", "Table 3", "Techflation versus headline inflation",
          list(panel("Panel A. TCI by quantile and ratio to the median TCI", pA3),
               panel("Panel B. Share of forecast-error variance from each group of variables (%), eight-variable system",
                     dfr(Receiver = hl_d$receiver, Quantile = qlab(hl_d$tau), `Techflation (CPI-tech + PPI-tech)` = num(hl_d$from_tech, 2),
                         `Headline inflation (CPI + PPI)` = num(hl_d$from_headline, 2), `Uncertainty (EPU + GPR)` = num(hl_d$from_uncertainty, 2)))),
          paste0("Panel A estimates the six-variable quantile VAR three times: with CPI-tech and PPI-tech (baseline); with headline CPI ",
                 "(CPIAUCSL) and the all-commodities PPI (PPIACO) in their place; and with CPI-tech and PPI-tech replaced by their residuals ",
                 "from regressions on headline CPI and headline PPI. ", NOTE_QVAR, " Panel B estimates one full-sample quantile VAR with all eight ",
                 "variables and reports the share of AI and Clean forecast-error variance due to each group."))

## Table 4
a3c <- rda("A3_alternative_AI_index", "A3c_QVAR_TCI_and_NET_with_alternative_AI_series.csv")
a3c1 <- a3c[a3c$lags == 1, ]
series4 <- unique(a3c1$tech_series)
wide4 <- function(col, d2 = 2) {
  out <- dfr(Series = ifelse(series4 == "AI", "AI basket", series4))
  for (t in QVAR_TAUS) out[[qlab(t)]] <- num(sapply(series4, function(s) a3c1[[col]][a3c1$tech_series == s & near(a3c1$tau, t)]), d2)
  out
}
add_table("main", "Table 4", "AI basket versus broad technology ETFs",
          list(panel("Panel A. TCI by quantile", wide4("TCI")),
               panel("Panel B. Net connectedness of the technology series", wide4("NET_tech")),
               panel("Panel C. Net connectedness of Clean in the same system", wide4("NET_Clean"))),
          paste0("Each row re-estimates the six-variable quantile VAR with the named series in place of the AI basket. ", NOTE_QVAR,
                 " Positive net connectedness marks a net transmitter. QQQ tracks the Nasdaq-100, XLK the S&P 500 technology sector and SOXX ",
                 "the semiconductor sector."))

## Table 5
t5a <- rd("03_frequency", "frequency_full_sample_split.csv")
t5b <- rd("03_frequency", "frequency_pre_post_June2022.csv")
pb5 <- function(i) c(t5b$pre_total[i], t5b$pre_short[i], t5b$pre_long[i], t5b$pre_long_share[i])
pa5 <- function(i) c(t5b$post_total[i], t5b$post_short[i], t5b$post_long[i], t5b$post_long_share[i])
pp5 <- function(i) c(t5b$p_total_change[i], t5b$p_short_change[i], t5b$p_long_change[i], t5b$p_long_share_change[i])
dg5 <- c(2, 2, 2, 3)
add_table("main", "Table 5", "Frequency connectedness: short-run and long-run spillovers",
          list(panel("Panel A. Full-sample averages",
                     dfr(Horizon = t5a$spec, `Total (%)` = num(t5a$Total, 2), `Short run (%)` = num(t5a$Short, 2), `Long run (%)` = num(t5a$Long, 2),
                         `Short-run share` = num(t5a$short_share, 3), `Long-run share` = num(t5a$long_share, 3))),
               panel("Panel B. Before and after June 2022",
                     dfr(Measure = c("Total connectedness (%)", "Short run (%)", "Long run (%)", "Long-run share"),
                         `H = 10: before` = mapply(num, pb5(1), dg5), `H = 10: after` = mapply(num, pa5(1), dg5), `H = 10: p-value` = pval(pp5(1)),
                         `H = 100: before` = mapply(num, pb5(2), dg5), `H = 100: after` = mapply(num, pa5(2), dg5), `H = 100: p-value` = pval(pp5(2))))),
          paste0("Time-varying parameter VAR with one lag (decay factors 0.99) and frequency decomposition of the generalized forecast-error ",
                 "variance (Barunik and Krehlik, 2018) for AI, Clean, CPI-tech and PPI-tech. Short run: frequencies (pi/4, pi], cycles of up to 8 months; long run: ",
                 "frequencies (0, pi/4], cycles longer than 8 months. H is the approximation horizon of the decomposition. Panel B: 'after' ",
                 "starts in June 2022; p-values test the difference in means using a regression on a post-June-2022 dummy with Newey-West ",
                 "standard errors (12 lags). Sample: ", SAMPLE_TXT, "."))

## Table 6
ev6 <- rd("04_breaks", "event_window_regressions_HAC.csv")
ev6 <- ev6[ev6$model == "B: with controls", ]
pl6 <- rd("04_breaks", "placebo_date_test.csv")
keys6 <- unique(ev6[, c("event", "event_label", "series")]); keys6 <- keys6[order(keys6$event, match(keys6$series, PAIRS$name)), ]
g6 <- function(k, W, col) { r <- ev6[ev6$event == keys6$event[k] & ev6$series == keys6$series[k] & ev6$window_months == W, ]; if (nrow(r)) r[[col]][1] else NA }
pA6 <- dfr(Event = keys6$event_label, Regression = ser_lab(keys6$series),
           `+/-24m: change` = num(sapply(seq_len(nrow(keys6)), g6, W = 24, col = "change"), 2),
           `+/-24m: p` = pval(sapply(seq_len(nrow(keys6)), g6, W = 24, col = "p_value")),
           `+/-24m: Holm p` = pval(sapply(seq_len(nrow(keys6)), g6, W = 24, col = "p_holm")),
           `+/-36m: change` = num(sapply(seq_len(nrow(keys6)), g6, W = 36, col = "change"), 2),
           `+/-36m: p` = pval(sapply(seq_len(nrow(keys6)), g6, W = 36, col = "p_value")),
           `+/-36m: Holm p` = pval(sapply(seq_len(nrow(keys6)), g6, W = 36, col = "p_holm")),
           `Placebo p (+/-24m)` = pval(sapply(seq_len(nrow(keys6)), function(k) pl6$placebo_p[pl6$event == keys6$event[k] & pl6$series == keys6$series[k]][1])))
a2b <- rda("A2_slope_break_test", "A2b_supWald_slope_break_tests.csv")
b6 <- a2b[a2b$spec == "with controls" & a2b$returns %in% c("AI", "Clean"), ]
add_table("main", "Table 6", "Changes in sensitivity to techflation around candidate events",
          list(panel("Panel A. Event-window regressions with controls", pA6),
               panel("Panel B. Sup-Wald test for a break in the techflation slope, full sample",
                     dfr(Returns = b6$returns, Techflation = b6$techflation, `Sup-Wald` = num(b6$supWald, 2), `p-value` = pval(b6$p_value),
                         `Holm p` = pval(b6$p_holm), `Most likely break` = b6$break_month))),
          paste0("Panel A: within a window of 24 or 36 months on each side of the event, returns are regressed on techflation, an ",
                 "after-event dummy, their interaction and controls (S&P 500 return, change in the 2-year Treasury yield, log change in the VIX, ",
                 "EPU and GPR). 'Change' is the interaction coefficient, the change in the techflation slope after the event; p-values use ",
                 "Newey-West standard errors. Holm p-values adjust for the 16 tests in each window. The placebo p-value is the share of all ",
                 "months more than 12 months from any event whose |t| is at least as large as at the event. Panel B: Andrews (1993) sup-Wald ",
                 "test of a single break in the techflation slope only (other coefficients constant), 15% trimming, HAC Wald statistics, p-values ",
                 "from 20,000 simulations of the asymptotic distribution; Holm p-values adjust across the ten return-techflation pairs, ",
                 "including the three ETFs in Appendix A13."))

## Table 7
a1a <- rda("A1_portfolio_regime_test", "A1a_sharpe_gain_high_vs_low_regime.csv")
a1b <- rda("A1_portfolio_regime_test", "A1b_AI_basket_vs_generic_tech_addon.csv")
r1 <- a1a[grepl("^R1", a1a$regime_def), ]; r2 <- a1a[grepl("^R2", a1a$regime_def) & a1a$addon %in% c("AI", "Clean"), ]
p7 <- function(d, holm = FALSE) {
  out <- dfr(Base = d$base, `Add-on` = d$addon, `Gain, high (p)` = with_p(d$gain_high, d$p_high),
             `Gain, low (p)` = with_p(d$gain_low, d$p_low), `High minus low` = num(d$high_minus_low),
             `p (HAC)` = pval(d$p_diff_HAC), `p (permutation)` = pval(d$p_diff_permutation))
  if (holm) out$`Holm p` <- pval(d$p_diff_HAC_holm)
  out
}
fs7 <- a1b[a1b$sample == "Full sample", ]
add_table("main", "Table 7", "Sharpe-ratio gains from adding AI, clean-energy and technology assets, by techflation regime",
          list(panel("Panel A. Real-time CPI-tech regime", p7(r1)),
               panel("Panel B. Real-time PPI-tech regime, AI and Clean", p7(r2, holm = TRUE)),
               panel("Panel C. AI basket versus broad technology ETFs as the add-on, full sample",
                     dfr(Base = fs7$base, `Benchmark add-on` = fs7$benchmark_addon, `Sharpe, base + ETF` = num(fs7$sharpe_base_plus_ETF),
                         `Sharpe, base + AI` = num(fs7$sharpe_base_plus_AI), `AI minus ETF` = num(fs7$AI_minus_ETF), `p-value` = pval(fs7$p)))),
          paste0("Portfolios hold 50% in the base asset and 50% in the add-on, rebalanced monthly. Sharpe ratios are monthly, on returns in excess ",
                 "of the 3-month Treasury bill rate. 'Gain' is the Sharpe ratio of the portfolio minus that of the base asset alone (positive = ",
                 "improvement); p-values in parentheses are from the Ledoit and Wolf (2008) HAC test. A month is high (low) techflation when the ",
                 "latest published reading (two-month lag) is above the upper (below the lower) tercile of all readings published so far; the first 36 ",
                 "months are used to start the thresholds. 'High minus low' tests whether the gain differs between regimes: HAC p from the two ",
                 "independent Ledoit-Wolf standard errors, permutation p from 2,000 random reassignments of regime labels. Panel B Holm p adjusts ",
                 "across the four base assets. Panel C compares the Sharpe ratio of the base plus the AI basket with that of the base plus each ETF."))

## ============================== MAIN FIGURES ==============================
f1 <- (FIGS$p1a + labs(title = "(a) Techflation growth (% per month)")) /
  (FIGS$p1b + labs(title = "(b) Uncertainty indices")) /
  (FIGS$p1c + labs(title = "(c) AI and Clean returns (% log, monthly)"))
add_figure("main", "Figure 1", "Techflation, uncertainty and equity series", save_main_fig(f1, 1, 10, 10),
           paste0("Monthly data, ", SAMPLE_TXT, ". CPI-tech: CPI for information technology hardware and services; PPI-tech: PPI for data ",
                  "processing and related services. EPU: news-based economic policy uncertainty; GPR: geopolitical risk index."))
f2 <- ggplot(FIGS$heat, aes(date, factor(tau), fill = TCI)) + geom_tile(width = 31, height = 1) +
  scale_fill_viridis_c(name = "TCI (%)") + labs(x = NULL, y = "Quantile") + THEME_PAPER + theme(legend.position = "right")
add_figure("main", "Figure 2", "Total connectedness index over time and across quantiles", save_main_fig(f2, 2, 11, 5),
           paste0("Each cell is the total connectedness index (%) of the rolling 60-month quantile VAR ending in that month, for quantiles 0.05 ",
                  "to 0.95 in steps of 0.05. Brighter colours mark higher connectedness. ", NOTE_QVAR))
f3 <- wrap_plots(lapply(QVAR_TAUS, function(t) plot_network(FIGS$npdc, t)), ncol = 3) + plot_layout(guides = "collect")
f3 <- f3 & theme(legend.position = "bottom")
add_figure("main", "Figure 3", "Net pairwise spillover network by quantile", save_main_fig(f3, 3, 12, 8),
           paste0("Arrows point from net transmitter to net receiver; arrow width is proportional to the average net pairwise directional ",
                  "connectedness. Pairs below 0.25 are not drawn. Green: equities; orange: techflation; red: uncertainty. ", NOTE_QVAR))
f4 <- ggplot(FIGS$hl_tci, aes(tau, TCI, colour = set, shape = set)) + geom_line() + geom_point(size = 2) +
  labs(x = "Quantile", y = "Average TCI (%)", colour = NULL, shape = NULL) + THEME_PAPER
add_figure("main", "Figure 4", "Total connectedness by quantile: techflation versus headline inflation", save_main_fig(f4, 4, 8, 5),
           "Average total connectedness index of the six-variable quantile VAR with techflation, with headline inflation, and with techflation orthogonalised to headline inflation (see Table 3).")
pf <- function(d, ttl) {
  l <- rbind(data.frame(date = d$date, band = "Short run (up to 8 months)", v = d$Short),
             data.frame(date = d$date, band = "Long run (longer than 8 months)", v = d$Long))
  ggplot(l, aes(date, v, fill = band)) + geom_area(alpha = 0.85) + geom_vline(xintercept = FREQ_CUTOFF, linetype = "dashed") +
    scale_fill_grey(start = 0.35, end = 0.75) + labs(x = NULL, y = "Connectedness (%)", fill = NULL, title = ttl) + THEME_PAPER
}
f5 <- pf(FIGS$fl, "(a) H = 10") / pf(FIGS$fm, "(b) H = 100") + plot_layout(guides = "collect") & theme(legend.position = "bottom")
add_figure("main", "Figure 5", "Short-run and long-run frequency connectedness", save_main_fig(f5, 5, 10, 8),
           "Stacked short-run (cycles of up to 8 months) and long-run (cycles longer than 8 months) connectedness of AI, Clean, CPI-tech and PPI-tech from the TVP-VAR frequency decomposition (Table 5). The dashed line marks June 2022.")
pw6 <- rda("A2_slope_break_test", "A2c_wald_sequence_with_controls.csv"); pw6$date <- as.Date(pw6$date)
pw6 <- pw6[pw6$series %in% c("AI on CPI-tech", "AI on PPI-tech", "Clean on CPI-tech", "Clean on PPI-tech"), ]
cv6 <- rda("A2_slope_break_test", "A2a_simulated_critical_values.csv")
f6a <- FIGS$p6 + labs(title = "(a) Rolling 36-month slope of returns on techflation", subtitle = NULL) + THEME_PAPER
f6b <- ggplot(pw6, aes(date, W)) + geom_line() + geom_hline(yintercept = cv6$critical_value[cv6$level == "5%"], linetype = "dashed") +
  geom_vline(xintercept = EVENT_DATES, linetype = "dotted", colour = "grey40") + facet_wrap(~series, ncol = 2) +
  labs(x = "Candidate break month", y = "HAC Wald statistic", title = "(b) Wald statistic for a break in the techflation slope") + THEME_PAPER
add_figure("main", "Figure 6", "Sensitivity of AI and Clean returns to techflation and tests for a break",
           save_main_fig(f6a / f6b + plot_layout(heights = c(1, 1.2)), 6, 11, 11),
           paste0("Panel (a): slope from rolling 36-month regressions of returns on techflation; vertical dashed lines mark the candidate events ",
                  "(March 2020, January 2022, October 2022, January 2023). Panel (b): HAC Wald statistic for a break in the techflation slope at each ",
                  "month, with controls; the dashed horizontal line is the simulated 5% critical value of the sup-Wald test (Table 6, Panel B)."))
fd7 <- a1a[grepl("^R1", a1a$regime_def), ]
fl7 <- rbind(data.frame(base = fd7$base, addon = fd7$addon, regime = "High techflation", gain = fd7$gain_high, se = fd7$se_high),
             data.frame(base = fd7$base, addon = fd7$addon, regime = "Low techflation", gain = fd7$gain_low, se = fd7$se_low))
f7 <- ggplot(fl7, aes(addon, gain, fill = regime)) + geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_errorbar(aes(ymin = gain - 1.96 * se, ymax = gain + 1.96 * se), position = position_dodge(0.8), width = 0.25) +
  geom_hline(yintercept = 0) + facet_wrap(~base, ncol = 2) + scale_fill_grey(start = 0.3, end = 0.7) +
  labs(x = "Add-on (50/50 with the base asset)", y = "Sharpe-ratio gain", fill = NULL) + THEME_PAPER +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
add_figure("main", "Figure 7", "Sharpe-ratio gain from each add-on in high and low techflation months", save_main_fig(f7, 7, 10, 8),
           "Gain in the monthly Sharpe ratio (excess returns) from holding 50% of the base asset and 50% of the add-on, in high and low real-time CPI-tech regimes (Table 7, Panel A). Error bars are 95% intervals from Ledoit-Wolf HAC standard errors.")

## ============================== APPENDIX ==============================
## A1
VARDEF <- dfr(
  Variable = c("AI", "Clean", "S&P 500", "Treasuries", "Gold", "Oil", "QQQ (Nasdaq-100)", "XLK (tech sector)", "SOXX (semiconductors)",
               "CPI-tech", "PPI-tech", "CPI-headline", "PPI-headline", "CPI-tech (orth.)", "PPI-tech (orth.)",
               "PPI-IT infrastructure", "PPI-semiconductors", "PPI-computers", "PPI-industrial electricity", "PPI-nonferrous metals",
               "PPI composite (PC1)", "EPU", "GPR", "Risk-free rate", "Change in 2-year yield", "Change in VIX"),
  Definition = c(
    "Equal-weighted average of the monthly returns of NVDA, MSFT, GOOGL, AMZN, META and AVGO; each stock enters from its first full month of trading",
    "Equal-weighted average of the monthly returns of ICLN, TAN, FSLR, ENPH and NEE; each stock enters from its first full month of trading",
    "S&P 500 index (^GSPC)", "iShares 7-10 Year Treasury Bond ETF (IEF)", "SPDR Gold Shares (GLD)", "United States Oil Fund (USO)",
    "Invesco QQQ Trust, tracking the Nasdaq-100 (QQQ)", "Technology Select Sector SPDR Fund (XLK)", "iShares Semiconductor ETF (SOXX)",
    "Consumer price index: information technology, hardware and services, seasonally adjusted (CUSR0000SEEE); consumer-side techflation",
    "Producer price index: data processing and related services (PCU51825182); producer-side techflation",
    "Consumer price index: all items, seasonally adjusted (CPIAUCSL)", "Producer price index: all commodities (PPIACO)",
    "Residual from a regression of CPI-tech on CPI-headline", "Residual from a regression of PPI-tech on PPI-headline",
    "Producer price index: IT infrastructure provisioning (PCU5182105182105)", "Producer price index: semiconductors and related devices (PCU334413334413)",
    "Producer price index: electronic computers (PCU334111334111)", "Producer price index: industrial electric power (WPU0543)",
    "Producer price index: primary nonferrous metals (WPU1022)",
    "First principal component of PPI-tech and the five alternative producer-price proxies (sign aligned with PPI-tech)",
    "US economic policy uncertainty index, news-based (Baker, Bloom and Davis, 2016)",
    "Geopolitical risk index, historical series GPRH (Caldara and Iacoviello, 2022)",
    "3-month Treasury bill rate (TB3MS) divided by 12", "Monthly change in the 2-year Treasury yield (GS2)",
    "Monthly log change in the monthly average of the CBOE VIX (VIXCLS)"),
  Unit = c(rep("Monthly log return, %", 9), rep("Monthly log growth, %", 4), rep("Residual, %", 2), rep("Monthly log growth, %", 5),
           "Standardised score", "Index level", "Index level", "% per month", "Percentage points", "Log change, %"),
  Source = c(rep("Yahoo Finance (adjusted closes); authors' calculation", 2), rep("Yahoo Finance (adjusted closes)", 7),
             rep("FRED", 4), rep("Authors' calculation from FRED data", 2), rep("FRED", 5), "Authors' calculation from FRED data",
             "policyuncertainty.com", "matteoiacoviello.com", rep("FRED", 3)))
add_table("app", "Table A1", "Variable definitions", list(panel(NULL, VARDEF, widths = c(1.3, 2.8, 0.95, 1.45))),
          paste0("All series are monthly, ", SAMPLE_TXT, ". Returns are monthly log returns in percent, computed from month-end adjusted ",
                 "closing prices (for AI and Clean, 100 times the log of one plus the equal-weighted simple return); price-index growth rates are ",
                 "100 times the log change of the index level. FRED: Federal Reserve Economic Data, Federal Reserve ",
                 "Bank of St. Louis. The baseline system contains AI, Clean, CPI-tech, PPI-tech, EPU and GPR; the controls in the event-window ",
                 "and sup-Wald regressions are the S&P 500 return, the change in the 2-year yield, the change in the VIX, EPU and GPR."))
## A2
d5 <- rd("00_data", "D5_index_constructions_summary.csv"); d4 <- rd("00_data", "D4_index_largest_differences.csv")
add_table("app", "Table A2", "Index construction: equal-weighted returns versus the average of normalised prices",
          list(panel("Panel A. Summary", dfr(Index = d5$index, Correlation = num(d5$corr_EW_normprice), `Mean, EW returns` = num(d5$mean_EW),
                                             `Mean, normalised prices` = num(d5$mean_normprice), `SD, EW returns` = num(d5$sd_EW), `SD, normalised prices` = num(d5$sd_normprice),
                                             `Largest monthly gap` = num(d5$max_abs_monthly_diff, 2))),
               panel("Panel B. Months with the largest differences (monthly log returns, %)",
                     dfr(Month = format(as.Date(d4$date), "%Y-%m"), `AI, EW returns` = num(d4$r_AI_index, 2), `AI, normalised prices` = num(d4$r_AI_normprice, 2),
                         `Clean, EW returns` = num(d4$r_Clean_index, 2), `Clean, normalised prices` = num(d4$r_Clean_normprice, 2)))),
          "EW returns: equal-weighted average of constituent monthly returns, with each stock included from its first full month of trading (the construction used throughout the paper). Normalised prices: average of prices normalised to 100 at each stock's own first date; this alternative creates artificial jumps when a stock enters the index (e.g., TAN in April 2008, META in May 2012).")
add_figure("app", "Figure A2a", "Cumulative returns of the AI and Clean indices under the two constructions", copy_fig(fig_det("00_data", "FigD1_index_constructions.png"), "Figure A2a"), "Cumulative monthly log returns (%).")
add_figure("app", "Figure A2b", "Number of index constituents", copy_fig(fig_det("00_data", "FigD2_constituent_count.png"), "Figure A2b"),
           "AI: NVDA, MSFT, GOOGL, AMZN, META, AVGO. Clean: ICLN, TAN, FSLR, ENPH, NEE.")
## A3
d2 <- rd("00_data", "D2_series_coverage.csv")
keep2 <- intersect(c(CORE, "ppi_infra_g", "cpi_head_g", "ppi_head_g", "ppi_semi_g", "ppi_comp_g", "ppi_elec_g", "ppi_metal_g",
                     "fedfunds", "gs2", "tb3ms", "vix", "gscpi"), d2$variable)
a2p <- list(panel("Panel A. Coverage of each series within the sample", dfr(Variable = lab(keep2), Coverage = d2$coverage[match(keep2, d2$variable)])))
if (file.exists(file.path(DET, "tables", "00_data", "D1_interpolated_missing_values.csv"))) {
  d1 <- rd("00_data", "D1_interpolated_missing_values.csv")
  a2p[[2]] <- panel("Panel B. Missing price-index values filled by log-linear interpolation", dfr(Series = d1$series, Month = format(as.Date(d1$date), "%Y-%m")))
}
add_table("app", "Table A3", "Data coverage and interpolated values", a2p,
          "The Bureau of Labor Statistics did not publish October 2025 CPI data because of the federal government shutdown; those index levels are interpolated log-linearly between the adjacent months before growth rates are computed.")
## A4
add_table("app", "Table A4", "Descriptive statistics of headline inflation and the alternative producer-price proxies",
          list(panel(NULL, tab1_df(t1[!(t1$variable %in% CORE), ]))), "Monthly log growth rates in percent. Columns as in Table 1.")
## A5
c2 <- rd("02_qvar", "qvar_net_pairwise_transmitter_to_receiver.csv")
c2 <- c2[match(c2$transmitter, QVARS) < match(c2$receiver, QVARS), ]
ncols <- grep("^net_to", names(c2), value = TRUE)
pA4 <- dfr(Pair = paste(c2$transmitter_label, "->", c2$receiver_label))
for (cc in ncols) pA4[[qlab(sub("net_to.", "", cc))]] <- num(c2[[cc]], 2)
add_table("app", "Table A5", "Net pairwise directional connectedness by quantile", list(panel(NULL, pA4)),
          paste0("Average net pairwise directional connectedness for each pair 'i -> j'. A positive value means i is a net transmitter to j; ",
                 "a negative value means j is a net transmitter to i. ", NOTE_QVAR))
add_figure("app", "Figure A5", "Net pairwise directional connectedness by quantile (heatmap)", copy_fig(fig_det("02_qvar", "qvar_NPDC_heatmap.png"), "Figure A5"),
           "Rows are transmitters and columns receivers; red cells are positive (row variable transmits to column variable).")
## A6
s5 <- rd("02_qvar", "qvar_TCI_static_vs_rolling.csv")
add_table("app", "Table A6", "Total connectedness: full-sample versus rolling-window estimates",
          list(panel(NULL, dfr(Quantile = qlab(s5$tau), `Full-sample TCI` = num(s5$TCI_static, 2), `Rolling-window average TCI` = num(s5$TCI_rolling_avg, 2)))),
          "Full-sample: one quantile VAR(1) over the whole sample. Rolling: average over 60-month windows (Table 2).")
## A7
a4a <- rda("A4_lag_choice", "A4a_lag_selection_full_and_subsamples.csv")
pA6a <- dfr(Criterion = unique(a4a$criterion))
for (s in unique(a4a$sample)) pA6a[[s]] <- a4a$lag[a4a$sample == s][match(pA6a$Criterion, a4a$criterion[a4a$sample == s])]
a4b <- rda("A4_lag_choice", "A4b_TCI_by_quantile_p1_vs_p2.csv")
a4c <- rda("A4_lag_choice", "A4c_NET_TO_FROM_p1_vs_p2.csv")
add_table("app", "Table A7", "Lag length: selection criteria and one lag versus two lags",
          list(panel("Panel A. Lag order chosen by each criterion (maximum 6)", pA6a),
               panel("Panel B. TCI by quantile", dfr(Quantile = qlab(a4b$tau[a4b$lags == "p=1"]),
                                                     `One lag: TCI` = num(a4b$TCI[a4b$lags == "p=1"], 2), `One lag: ratio` = num(a4b$ratio_to_median[a4b$lags == "p=1"], 2),
                                                     `Two lags: TCI` = num(a4b$TCI[a4b$lags == "p=2"], 2), `Two lags: ratio` = num(a4b$ratio_to_median[a4b$lags == "p=2"], 2))),
               panel("Panel C. Net connectedness of each variable", dfr(Variable = a4c$variable, Quantile = qlab(a4c$tau),
                                                                        `One lag` = num(a4c$NET_p1, 2), `Two lags` = num(a4c$NET_p2, 2), `Same sign` = ifelse(a4c$same_sign, "yes", "no")))),
          "Panel A: VAR lag selection for the six variables (AI, Clean, CPI-tech, PPI-tech, EPU, GPR). Panels B and C: quantile VAR with a 60-month window and 10-month horizon; 'ratio' is the TCI relative to the median-quantile TCI.")
add_figure("app", "Figure A7", "Total connectedness by quantile with one and two lags", copy_fig(fig_deta("A4_lag_choice", "FigA4b_TCI_p1_vs_p2.png"), "Figure A7"), "See Table A7, Panel B.")
## A8
se_b <- rd("10_sensitivity", "sensitivity_QVAR.csv")
add_table("app", "Table A8", "Quantile connectedness: sensitivity to lag length, window and horizon",
          list(panel(NULL, dfr(Specification = se_b$variant, Quantile = qlab(se_b$tau), TCI = num(se_b$TCI, 2), `Ratio to median` = num(se_b$ratio_to_median, 2),
                               `NET, AI` = num(se_b$NET_AI, 2), `NET, Clean` = num(se_b$NET_Clean, 2), `Pairs with baseline sign` = num(se_b$share_pair_signs_as_baseline, 2)))),
          "p: VAR lags; W: rolling window (months); H: forecast horizon (months). The baseline is p = 1, W = 60, H = 10. The last column is the share of the 30 net pairwise values whose sign matches the baseline.")
add_figure("app", "Figure A8", "Total connectedness by quantile under alternative specifications", copy_fig(fig_det("10_sensitivity", "sensitivity_QVAR.png"), "Figure A8"), "See Table A8.")
## A10
px_a <- rd("09_proxies", "proxies_PC1_loadings.csv"); px_b <- rd("09_proxies", "proxies_correlations.csv")
px_c <- rd("09_proxies", "proxies_passthrough_to_CPI_tech.csv"); px_d <- rd("09_proxies", "proxies_sector_exposure_net_of_market.csv")
px_e <- rd("09_proxies", "proxies_QVAR.csv"); px_f <- rd("09_proxies", "proxies_event_regressions.csv")
cm9 <- px_b; cm9[-1] <- lapply(cm9[-1], num, d = 2); names(cm9)[1] <- "Variable"
add_table("app", "Table A9", "Alternative producer-side cost proxies",
          list(panel("Panel A. Loadings on the first principal component", dfr(Proxy = px_a$variable, Loading = num(px_a$loading_PC1))),
               panel("Panel B. Correlations", cm9),
               panel("Panel C. Granger causality from each proxy to CPI-tech (2 lags)", dfr(Proxy = px_c$proxy, Months = px_c$n, `F-statistic` = num(px_c$granger_to_CPI_tech_F, 2), `p-value` = pval(px_c$granger_p))),
               panel("Panel D. Exposure of returns to each proxy, controlling for the S&P 500", dfr(Proxy = px_d$proxy, Sector = px_d$sector, `Beta per 1 SD` = num(px_d$beta_per_1sd), `HAC p` = pval(px_d$hac_p), Months = px_d$n)),
               panel("Panel E. Quantile connectedness with each proxy in place of PPI-tech", dfr(Proxy = px_e$proxy, Quantile = qlab(px_e$tau), TCI = num(px_e$TCI, 2), `NET, AI` = num(px_e$NET.r_AI_index, 2), `NET, Clean` = num(px_e$NET.r_Clean_index, 2))),
               panel("Panel F. Event-window regressions (+/-24 months, with controls) with each proxy", dfr(Proxy = px_f$proxy, Sector = px_f$sector, Event = px_f$event_label, Change = num(px_f$change, 2), `p-value` = pval(px_f$p_value), `Holm p` = pval(px_f$p_holm)))),
          paste0("PPI series from FRED: IT infrastructure provisioning (PCU5182105182105), semiconductors (PCU334413334413), electronic computers ",
                 "(PCU334111334111), industrial electric power (WPU0543), primary nonferrous metals (WPU1022). The composite is their first principal ",
                 "component with PPI-tech (", num(100 * px_a$var_explained_PC1[1], 1), "% of variance). Panel E: the PPI-IT infrastructure system is omitted ",
                 "because the quantile regression at q = 0.10 did not converge with either algorithm (the series has many months of zero change). ",
                 "Panel F: Holm p adjusts across the eight tests for each proxy."))
add_figure("app", "Figure A9a", "Total connectedness by quantile with alternative proxies", copy_fig(fig_det("09_proxies", "proxies_TCI.png"), "Figure A9a"), "See Table A9, Panel E.")
add_figure("app", "Figure A9b", "Alternative producer-side proxies", copy_fig(fig_det("09_proxies", "proxies_series.png"), "Figure A9b"), "Monthly log growth rates (%).")
## A13
a3a <- rda("A3_alternative_AI_index", "A3a_descriptives_AI_basket_vs_ETFs.csv"); a3b <- rda("A3_alternative_AI_index", "A3b_AI_basket_excess_return_over_ETFs.csv")
a3d <- rda("A3_alternative_AI_index", "A3d_net_transmission_techflation_to_AI_series.csv"); a3d <- a3d[a3d$lags == 1, ]
keys12 <- unique(a3d[, c("tech_series", "transmitter")])
pC12 <- dfr(Series = ifelse(keys12$tech_series == "AI", "AI basket", keys12$tech_series), Transmitter = keys12$transmitter)
for (t in QVAR_TAUS) pC12[[qlab(t)]] <- num(sapply(seq_len(nrow(keys12)), function(k)
  a3d$net_to_tech_series[a3d$tech_series == keys12$tech_series[k] & a3d$transmitter == keys12$transmitter[k] & near(a3d$tau, t)]), 2)
add_table("app", "Table A10", "AI basket and technology ETFs: returns and spillovers from techflation",
          list(panel("Panel A. Descriptive statistics (monthly)", dfr(Series = a3a$series, `Mean (%)` = num(a3a$mean_monthly), `SD (%)` = num(a3a$sd),
                                                                      `Sharpe (excess)` = num(a3a$sharpe_excess), `Correlation with AI basket` = num(a3a$corr_with_AI_basket), `Beta to S&P 500` = num(a3a$beta_SP500))),
               panel("Panel B. Average monthly return of the AI basket minus each ETF", dfr(Comparison = a3b$comparison, `Difference (%)` = num(a3b$estimate),
                                                                                            `HAC SE` = num(a3b$hac_se), `p-value` = pval(a3b$p_value))),
               panel("Panel C. Net pairwise spillover from techflation to each technology series (one lag)", pC12)),
          "Panel B uses Newey-West standard errors. Panel C: positive values mean the techflation measure is a net transmitter to the technology series; system and estimation as in Table 4. The XLK system with two lags is not reported because the quantile regression at the median did not converge with either algorithm.")
add_figure("app", "Figure A10", "Net connectedness of the AI basket and the technology ETFs by quantile", copy_fig(fig_deta("A3_alternative_AI_index", "FigA3_NET_AI_vs_ETFs_by_quantile.png"), "Figure A10"), "One and two VAR lags. Positive values mark net transmitters.")
## A9
se_c <- rd("10_sensitivity", "sensitivity_frequency.csv")
alt8 <- rd("03_frequency", "frequency_alternative_cutoffs.csv")
f8 <- function(d, first) dfr(first = first, `Total: before` = num(d$pre_total, 2), `Total: after` = num(d$post_total, 2), `Total: p` = pval(d$p_total_change),
                             `Long-run share: before` = num(d$pre_long_share), `Long-run share: after` = num(d$post_long_share), `Long-run share: p` = pval(d$p_long_share_change))
p8a <- f8(se_c, se_c$variant); names(p8a)[1] <- "Specification"
p8b <- f8(alt8, alt8$cutoff); names(p8b)[1] <- "Cut-off month"
add_table("app", "Table A11", "Frequency connectedness: sensitivity analysis",
          list(panel("Panel A. Alternative specifications, before and after June 2022", p8a), panel("Panel B. Alternative cut-off months, H = 100", p8b)),
          "Baseline: TVP-VAR with one lag, decay factors 0.99, Bayesian prior, cut between short run and long run at frequency pi/4 (an 8-month cycle). 'm cut' gives the cycle length at the cut-off frequency (6, 12 and 24 months correspond to pi/3, pi/6 and pi/12); kappa: decay factors; p: VAR lags; six variables adds EPU and GPR. p-values from Newey-West (12 lags) tests of the difference in means.")
## A11
lg10 <- rd("04_breaks", "rolling_slope_t_tests_36m.csv")
evA <- rd("04_breaks", "event_window_regressions_HAC.csv"); evA <- evA[evA$model == "A: no controls", ]
bp10 <- rd("04_breaks", "Bai_Perron_breaks.csv")
add_table("app", "Table A12", "Break tests: rolling-slope t-tests, regressions without controls and Bai-Perron",
          list(panel("Panel A. t-tests on the 12 rolling 36-month slopes before and after each event",
                     dfr(Event = lg10$event_label, Regression = ser_lab(lg10$series), `Mean slope before` = num(lg10$mean_before, 2), `Mean slope after` = num(lg10$mean_after, 2),
                         `Naive p` = pval(lg10$p_naive), `Holm p` = pval(lg10$p_holm), `BH p` = pval(lg10$p_BH))),
               panel("Panel B. Event-window regressions without controls",
                     dfr(Window = paste0("+/-", evA$window_months, "m"), Event = evA$event_label, Regression = ser_lab(evA$series), Change = num(evA$change, 2), `p-value` = pval(evA$p_value), `Holm p` = pval(evA$p_holm))),
               panel("Panel C. Bai-Perron breaks estimated from the data",
                     dfr(Regression = ser_lab(bp10$series), Controls = bp10$spec, `Breaks (BIC)` = bp10$n_breaks_BIC, `Break dates` = bp10$break_dates, `95% interval` = ifelse(is.na(bp10$ci95), "", bp10$ci95), `Sup-F` = num(bp10$supF, 2), `Sup-F p` = pval(bp10$supF_p)))),
          "Panel A: consecutive 36-month slopes share 35 of 36 observations, so these p-values overstate significance; they are shown for comparison with the regression-based tests. BH: Benjamini-Hochberg. Panel C: Bai and Perron (2003) with 15% trimming; the sup-F test lets every coefficient break, including those on the controls.")
add_figure("app", "Figure A12a", "Change in techflation sensitivity at every candidate month", copy_fig(fig_det("04_breaks", "placebo_t_by_month.png"), "Figure A12a"),
           "HAC t-statistic of the change in slope for an event placed at each month (+/-24-month window, with controls); dashed lines: candidate events; dotted lines: +/-1.96.")
add_figure("app", "Figure A12b", "Rolling slopes with 24-, 36-, 48- and 60-month windows", copy_fig(fig_det("04_breaks", "rolling_slope_by_window.png"), "Figure A12b"), "Dashed lines: candidate events.")
## A12
a3e <- rda("A3_alternative_AI_index", "A3e_event_regressions_AI_vs_ETFs_with_controls.csv"); a3e <- a3e[a3e$series != "AI", ]
add_table("app", "Table A13", "Event-window regressions and placebo dates for the AI basket and technology ETFs",
          list(panel("Panel A. Event-window regressions for the ETFs, with controls",
                     dfr(Series = a3e$series, Techflation = a3e$techflation, Window = paste0("+/-", a3e$window_months, "m"), Event = a3e$event_label,
                         Change = num(a3e$change, 2), `p-value` = pval(a3e$p_value), `Holm p` = pval(a3e$p_holm))),
               panel("Panel B. Placebo-date test",
                     dfr(Series = ifelse(a5_ev$series == "AI", "AI basket", a5_ev$series), Techflation = a5_ev$techflation, Window = paste0("+/-", a5_ev$window_months, "m"),
                         Event = a5_ev$event_label, Change = num(a5_ev$change, 2), `t-statistic` = num(a5_ev$t_stat, 2), `p-value` = pval(a5_ev$p_value), `Placebo p` = pval(a5_ev$placebo_p)))),
          "Regressions as in Table 6, Panel A. Panel A: Holm p adjusts across the 8 tests for each series and window. Panel B: the placebo p-value is the share of months more than 12 months from any candidate event whose |t| is at least as large as at the event.")
## A14
p13a <- rd("06_portfolio", "raw_returns_insample_regime_16_tests.csv")
p13c <- rd("06_portfolio", "regime_counts.csv")
p13d <- rd("06_portfolio", "count_significant_of_16.csv"); p13d <- p13d[p13d$cost_bps == 0, ]
p13e <- rd("06_portfolio", "switching_strategy.csv"); p13e <- p13e[p13e$cost_bps == 0, ]
p13f <- rd("06_portfolio", "portfolio_descriptives_R1.csv")
add_table("app", "Table A14", "Portfolio analysis: alternative designs and robustness",
          list(panel("Panel A. Raw returns, in-sample CPI-tech tercile regime, 50/50; differences are portfolio minus base",
                     dfr(Base = p13a$base, `Add-on` = p13a$addon, Regime = p13a$regime, `Sharpe, base` = num(p13a$sharpe_base), `Sharpe, portfolio` = num(p13a$sharpe_port),
                         Difference = num(p13a$sharpe_diff), `JK-M p` = pval(p13a$JK_p), `Holm p` = pval(p13a$JK_p_holm), `Bootstrap 95% CI` = paste0("[", num(p13a$iid_lo), ", ", num(p13a$iid_hi), "]"))),
               panel("Panel B. Number of months in each regime", dfr(Definition = p13c$regime_def, High = p13c$n_high, Low = p13c$n_low, Middle = p13c$n_mid, Unclassified = p13c$n_unclassified)),
               panel("Panel C. Significant Sharpe gains out of 16 tests (4 bases x 2 add-ons x 2 regimes), no transaction costs",
                     dfr(Definition = p13d$regime_def, Weights = p13d$weights, `p < 0.05` = p13d$sig_raw, `Holm p < 0.05` = p13d$sig_holm, `Positive gain` = p13d$positive_diff)),
               panel("Panel D. Switching strategy using the real-time CPI-tech signal, no transaction costs",
                     dfr(Base = p13e$base, `Add-on` = p13e$addon, Strategy = p13e$strategy, `Compared with` = ifelse(is.na(p13e$test_vs), "", p13e$test_vs), `Mean (annual)` = num(p13e$ann_mean),
                         `Volatility (annual)` = num(p13e$ann_vol), `Sharpe (annual)` = num(p13e$ann_sharpe), `Max drawdown` = num(p13e$max_drawdown), Turnover = num(p13e$avg_turnover),
                         `Sharpe difference` = num(p13e$LW_diff), `LW p` = pval(p13e$LW_p))),
               panel("Panel E. Portfolio statistics by real-time CPI-tech regime (monthly, %)",
                     dfr(Portfolio = p13f$portfolio, Regime = p13f$regime, Mean = num(p13f$mean_return), SD = num(p13f$sd), `Sharpe (excess)` = num(p13f$sharpe_excess),
                         `VaR 95%` = num(p13f$VaR95), `CVaR 95%` = num(p13f$CVaR95), Months = p13f$n))),
          paste0("JK-M: Jobson-Korkie test with Memmel's correction; LW: Ledoit-Wolf (2008) HAC test; bootstrap CI from 2,000 iid resamples. Regime definitions: R0 in-sample tercile of same-month ",
                 "CPI-tech; R1-R6 real-time, two-month publication lag, expanding thresholds (R1 CPI-tech tercile, R2 PPI-tech tercile, R3 median split, ",
                 "R4 top/bottom quartile, R5 CPI-tech and PPI-tech composite, R6 three-month average). Weights: fixed 50/50, 25/75 and 75/25 (add-on/base), ",
                 "minimum variance and risk parity from rolling 60-month estimates. Results with transaction costs of 10, 25 and 50 basis points are in the ",
                 "replication files (detailed_output/tables/06_portfolio). Switching strategy: 50% add-on in high-techflation months, base only otherwise."))
add_figure("app", "Figure A14", "Oil plus AI: real-time switching strategy after transaction costs", copy_fig(fig_det("06_portfolio", "switching_strategy.png"), "Figure A14"), "Growth of one dollar, log scale.")
## A15
a1c <- rda("A1_portfolio_regime_test", "A1c_unconditional_sharpe_gain_all_addons.csv")
r0 <- a1a[grepl("^R0", a1a$regime_def), ]; r2e <- a1a[grepl("^R2", a1a$regime_def) & !(a1a$addon %in% c("AI", "Clean")), ]
add_table("app", "Table A15", "Sharpe-ratio gains: full sample and other regime definitions",
          list(panel("Panel A. Full sample", dfr(Base = a1c$base, `Add-on` = a1c$addon, `Sharpe, base` = num(a1c$sharpe_base), `Sharpe, portfolio` = num(a1c$sharpe_port),
                                                 Gain = num(a1c$gain), `p-value` = pval(a1c$p))),
               panel("Panel B. In-sample CPI-tech tercile regime (same month)", p7(r0)),
               panel("Panel C. Real-time PPI-tech regime, technology ETFs", p7(r2e, holm = TRUE))),
          "Definitions and tests as in Table 7.")
## A16
t5d <- rd("05_dependence", "dependence_summary.csv"); t6d <- rd("05_dependence", "dependence_asymmetry_HAC.csv")
a2d <- rd("05_dependence", "dependence_nonoverlapping_blocks.csv"); a3s <- rd("05_dependence", "static_correlations.csv")
add_table("app", "Table A16", "Dependence of AI and Clean returns on traditional assets and on techflation",
          list(panel("Panel A. Rolling 36-month Kendall's tau with traditional assets", dfr(Sector = t5d$sector, Asset = t5d$asset, Mean = num(t5d$mean_tau), SD = num(t5d$sd_tau))),
               panel("Panel B. Difference between AI and Clean in rolling dependence on techflation", dfr(Comparison = t6d$comparison, `HAC lag` = t6d$lag,
                                                                                                          `Mean difference` = num(t6d$mean), `HAC SE` = num(t6d$hac_se), `t-statistic` = num(t6d$t_stat, 2), `p-value` = pval(t6d$p_value))),
               panel("Panel C. Non-overlapping 36-month blocks", dfr(Techflation = a2d$comparison, Blocks = a2d$n_blocks, `Mean difference` = num(a2d$mean_diff),
                                                                     `t-statistic` = num(a2d$t_stat, 2), `p-value` = pval(a2d$p_value))),
               panel("Panel D. Full-sample correlations", dfr(Pair = a3s$pair, Correlation = num(a3s$pearson), `p-value` = pval(a3s$p_value)))),
          "Panel B: AI minus Clean Kendall's tau with each techflation measure; Newey-West standard errors with the rule-of-thumb lag or with 35 lags (window length minus one, for the overlap of rolling windows).")
add_figure("app", "Figure A16", "Rolling dependence of AI and Clean returns with traditional assets", copy_fig(fig_det("05_dependence", "rolling_dependence.png"), "Figure A16"), "Kendall's tau over rolling 36-month windows.")
## A17
gr16 <- rd("07_granger", "granger_both_directions.csv")
add_table("app", "Table A17", "Granger causality between PPI-tech and CPI-tech",
          list(panel(NULL, dfr(Direction = gr16$direction, Lags = gr16$lags, `Chosen by AIC` = ifelse(gr16$aic_choice, "yes", ""), `F-statistic` = num(gr16$F, 2), `p-value` = pval(gr16$p_value)))),
          "Bivariate Granger causality tests at several lag lengths.")
add_figure("app", "Figure A17", "Cross-correlations between PPI-tech and CPI-tech", copy_fig(fig_det("07_granger", "ccf.png"), "Figure A17"),
           "Correlation of PPI-tech at t+k with CPI-tech at t; dashed lines are approximate 95% bounds.")
## A18
pr_a <- rd("11_predictive", "predictive_regressions.csv"); pr_b <- rd("11_predictive", "connectedness_by_techflation_regime.csv")
add_table("app", "Table A18", "Does techflation predict connectedness?",
          list(panel("Panel A. Predictive regressions", dfr(`Dependent variable` = pr_a$dependent, Regressor = lab(pr_a$term), Coefficient = num(pr_a$estimate),
                                                            `HAC SE` = num(pr_a$hac_se), `t-statistic` = num(pr_a$t_stat, 2), `p-value` = pval(pr_a$p_value))),
               panel("Panel B. Connectedness in high and low real-time CPI-tech regimes", dfr(Measure = pr_b$measure, `Low regime` = num(pr_b$mean_low, 2),
                                                                                              `High regime` = num(pr_b$mean_high, 2), Difference = num(pr_b$diff, 2), `HAC p` = pval(pr_b$hac_p)))),
          "Panel A: change in the connectedness measure over the next 1, 3 or 6 months regressed on current PPI-tech and CPI-tech, controlling for EPU, GPR and the log change in the VIX; Newey-West standard errors. TCI_tvp: total connectedness of the six-variable TVP-VAR; tail_premium: average of the q = 0.05 and q = 0.95 TCI minus the median TCI. Panel B: Newey-West (12 lags) test of the difference in means.")
add_figure("app", "Figure A18", "Total connectedness of the six-variable TVP-VAR", copy_fig(fig_det("11_predictive", "TVP_TCI.png"), "Figure A18"), "Time-varying parameter VAR with one lag and 10-month horizon.")

## ============================== WORD FILES ==============================
FP_LAB <- officer::fp_text(font.family = "Times New Roman", font.size = 12, bold = TRUE)
FP_TTL <- officer::fp_text(font.family = "Times New Roman", font.size = 12)
FP_PAN <- officer::fp_text(font.family = "Times New Roman", font.size = 10, italic = TRUE)
FP_NB  <- officer::fp_text(font.family = "Times New Roman", font.size = 9, bold = TRUE)
FP_NT  <- officer::fp_text(font.family = "Times New Roman", font.size = 9)
make_ft <- function(d, widths = NULL) {
  ## typographic minus (U+2212): Word does not break a line after it, unlike "-"
  d[] <- lapply(d, function(x) if (is.character(x)) gsub("(^|[ (\\[,])-(?=[0-9.])", "\\1\u2212", x, perl = TRUE) else x)
  ft <- flextable::flextable(d)
  ft <- flextable::theme_booktabs(ft)
  ft <- flextable::font(ft, fontname = "Times New Roman", part = "all")
  ft <- flextable::fontsize(ft, size = if (ncol(d) >= 9) 8 else 9, part = "all")
  ft <- flextable::align(ft, align = "center", part = "all")
  ft <- flextable::align(ft, j = 1, align = "left", part = "all")
  ft <- flextable::padding(ft, padding.top = 1, padding.bottom = 1, padding.left = 3, padding.right = 3, part = "all")
  if (!is.null(widths)) {   # fixed column widths, text left-aligned (variable definitions)
    ft <- flextable::align(ft, align = "left", part = "all")
    ft <- flextable::width(ft, j = seq_along(widths), width = widths)
    return(flextable::set_table_properties(ft, layout = "fixed"))
  }
  ft <- flextable::autofit(ft)
  flextable::set_table_properties(ft, width = 1, layout = "autofit")   # full page width; Word wraps long headers
}
png_dims <- function(f) { im <- png::readPNG(f, native = TRUE); d <- dim(im); c(w = d[2], h = d[1]) }
write_word <- function(items, file, heading) {
  doc <- officer::read_docx()
  for (i in seq_along(items)) {
    it <- items[[i]]
    if (it$type == "table") {
      doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(paste0(it$label, ": "), FP_LAB), officer::ftext(it$title, FP_TTL)))
      for (pn in it$panels) {
        if (!is.null(pn$name)) doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(pn$name, FP_PAN)))
        doc <- flextable::body_add_flextable(doc, make_ft(pn$df, pn$widths), align = "left")
      }
    } else {
      if (is.na(it$file) || !file.exists(it$file)) next
      dm <- png_dims(it$file); w <- 6.5; h <- w * dm[["h"]] / dm[["w"]]
      if (h > 8.5) { h <- 8.5; w <- h * dm[["w"]] / dm[["h"]] }
      doc <- officer::body_add_img(doc, src = it$file, width = w, height = h)
      doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(paste0(it$label, ": "), FP_LAB), officer::ftext(it$title, FP_TTL)))
    }
    doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext("Notes: ", FP_NB), officer::ftext(it$notes, FP_NT)))
    if (i < length(items)) doc <- officer::body_add_break(doc)
  }
  print(doc, target = file)
}
write_word(T_ITEMS, file.path(DIR_WR, "Main_tables.docx"), "Tables")
write_word(F_ITEMS, file.path(DIR_WR, "Main_figures.docx"), "Figures")
write_word(A_ITEMS, file.path(DIR_WR, "Appendix.docx"), "Online appendix")
note("Word files written: Main_tables.docx (", length(T_ITEMS), " tables), Main_figures.docx (", length(F_ITEMS),
     " figures), Appendix.docx (", length(A_ITEMS), " items).")

writeLines(capture.output(sessionInfo()), file.path(OUTROOT, "sessionInfo.txt"))
note("\nRun finished: ", format(Sys.time()))