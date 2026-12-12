###############################################################################
# empirical/public/wsib/match_wsib_preqin.R
# =============================
# Find the WSIB buyout funds (vintages 1995-2015) in the licensed Preqin export
# by name. Writes wsib_preqin_map.csv to the git-ignored prepared/ folder of
# wsib_pe, for the same-fund comparison in run_wsib_benchmark.R.
#
# Run from r_project/ after prep_wsib.R.
###############################################################################

if (sys.nframe() == 0L) rm(list = ls())
suppressPackageStartupMessages({ library(data.table); library(readxl) })

PREP_DIR <- "empirical/data_in/public_datasets/wsib_pe/prepared"
export <- Sys.glob("empirical/data_in/Preqin_Cashflow_export-14_Apr_22*.xlsx")

# The two sources spell these names differently
SPELLING <- c("gtcr fund" = "golder thoma cressey rauner", "european capital" = "european cap", "^asia opportunity" = "unitas opportunity",
              "cinven second fund" = "cinven ii", "cinven third fund" = "cinven iii", "cinven fourth fund" = "cinven iv", "cinven fifth fund" = "cinven v", "europe vii-a" = "europe vii",
              "latin american" = "latin america", "fund vi-h" = "fund vi", "advent international gpe" = "advent global private equity",
              "vii-b" = "vii", "supplemental ii te" = "supplemental ii", " - annex fund" = "",
              "north america fund xi" = "north american xi fund", "cdh fund" = "cdh usd pe",
              "europe iv-a" = "europe iv", "europe v-a" = "europe v", "^twcp" = "thomas weisel", "accel-kkr company" = "accel-kkr",
              "cornerstone equity partners" = "cornerstone equity investors", "^france private" = "butler france private",
              "joseph, littlejohn & levy fund iii" = "jll partners fund iii")
name_key <- function(s) {
  s <- tolower(s)
  for (k in names(SPELLING)) s <- sub(k, SPELLING[[k]], s)
  s <- gsub("\\b(l\\.?p\\.?|llc|scsp|fund|partners|capital|the|equity|private|usd)\\b", "", s)
  gsub("[^a-z0-9]", "", s)
}

p <- as.data.table(read_excel(export, sheet = "Preqin_Export", guess_max = 100000))
setnames(p, make.names(names(p)))
p <- unique(p[, .(preqin_id = FUND.ID, preqin_name = NAME, preqin_vintage = as.numeric(VINTAGE...INCEPTION.YEAR),
                  strategy = STRATEGY, currency = FUND.CURRENCY)])
w <- fread(file.path(PREP_DIR, "wsib_funds.csv"))[group == "BO" & Vintage <= 2015, .(id, name, Vintage)]
p[, key := name_key(preqin_name)]
w[, key := name_key(name)]
m <- merge(w, p, by = "key")[abs(preqin_vintage - Vintage) <= 2]
stopifnot(!anyDuplicated(m$id), !anyDuplicated(m$preqin_id))
cat(nrow(m), "of", nrow(w), "WSIB buyout funds found; not found:", w[!id %in% m$id, name], "\n")
print(table(m$strategy, m$currency))
fwrite(m[, !"key"], file.path(PREP_DIR, "wsib_preqin_map.csv"))
