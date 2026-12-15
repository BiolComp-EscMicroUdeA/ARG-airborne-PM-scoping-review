# ==============================================================================
# Antibiotic resistance genes in airborne particulate matter - scoping review
# Complete analysis in one script.
#
# HOW TO RUN
#   1. Put this script, charted_data.xlsx and S1_Table_49_studies.xlsx in the same folder.
#   2. Open the folder as the working directory in RStudio (Session > Set Working
#      Directory > To Source File Location) and run the script from top to bottom.
#      (or, from a terminal in that folder:  Rscript analysis.R)
#   3. Packages needed (install once):
#      install.packages(c("readxl","dplyr","tidyr","stringr","forcats","ggplot2",
#                         "UpSetR","patchwork","sf","rnaturalearth","rnaturalearthdata","scales"))
#
# WHAT IT DOES
#   Part 1: cleans the charted data, prints the numbers quoted in the Results
#           and makes Figs 3, 4 and 5.
#   Part 2: makes Fig 2 (publications per year, studies per zone, map of countries).
#   Everything is saved in the "outputs" folder, including the R version used.
#   (Fig 1, the flow diagram, was drawn from the counts given in the Results.)
# ==============================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(stringr); library(forcats)
  library(ggplot2); library(UpSetR); library(patchwork); library(sf); library(rnaturalearth)
})

# ------------------------------------------------------------------------------
# 0. Settings
# ------------------------------------------------------------------------------
input_file <- "charted_data.xlsx"            # sheets "Genes" and "Clases"
s1_file    <- "S1_Table_49_studies.xlsx"     # sheet "S1 Table", header on row 3
out_dir    <- "outputs"
font_fam   <- Sys.getenv("FIG_FONT", "Arial")   # journal requires Arial

# Number of studies per sampling zone. Studies that sampled several zones are
# counted in each of them. These counts cannot be derived from the S1 Table
# (one main zone per row), so they are set here.
n_studies <- c(Z1 = 9, Z2 = 20, Z3 = 8, Z4 = 6, Z5 = 12)

# FALSE = Carbapenem stays as its own class. TRUE = merged into Beta-lactams.
MERGE_CARBAPENEM <- FALSE

dir.create(out_dir, showWarnings = FALSE)

# ##############################################################################
# PART 1. Charted data: numbers for the Results and Figs 3-5
# ##############################################################################

# ------------------------------------------------------------------------------
# 1. Read data
# ------------------------------------------------------------------------------
genes_raw <- read_excel(input_file, sheet = "Genes") |>
  setNames(c("zone", "gene_raw")) |>
  mutate(zone = str_trim(zone), gene_raw = str_trim(gene_raw))

classes_raw <- read_excel(input_file, sheet = "Clases") |>
  setNames(c("zone", "class_raw")) |>
  mutate(zone = str_trim(zone), class_raw = str_trim(class_raw))

# ------------------------------------------------------------------------------
# 2. Clean gene names
#    - same gene written differently (case, hyphens, brackets, "bla" prefix)
#    - mobile genetic elements (integrases, transposases, IS) are NOT ARGs and
#      are separated from the ARG list
# ------------------------------------------------------------------------------
make_key <- function(x) str_replace_all(str_to_lower(x), "[^a-z0-9]", "")

# Manual aliases (spelling that the automatic key cannot unify)
manual_alias <- c(intl1clinic = "inti1")     # "intl-1(clinic)" is intI1

genes <- genes_raw |>
  mutate(
    key_full = make_key(gene_raw),
    key_full = recode(key_full, !!!as.list(manual_alias)),
    is_mge   = str_detect(key_full, "^(int|tnp|iscr|is1111|tn\\d)"),
    key      = str_remove(key_full, "^bla")          # blaTEM == TEM
  )

# Display label = spelling with lowercase letters, preferring one with capitals (e.g. blaTEM);
# all-caps spellings (SUL1, ADEJ) are used only if no other spelling exists
label_map <- genes |>
  count(key, gene_raw) |>
  arrange(key, desc(str_detect(gene_raw, "[a-z]")), desc(str_detect(gene_raw, "[A-Z]")), desc(n), nchar(gene_raw), gene_raw) |>
  group_by(key) |> slice(1) |> ungroup() |>
  select(key, gene_label = gene_raw)

genes <- genes |> left_join(label_map, by = "key")

# Mapping table to review by hand
genes |>
  distinct(gene_raw, gene_label, is_mge) |>
  arrange(gene_label, gene_raw) |>
  write.csv(file.path(out_dir, "gene_name_mapping.csv"), row.names = FALSE)

args  <- genes |> filter(!is_mge)   # resistance genes only
mges  <- genes |> filter(is_mge)    # mobile genetic elements

# ------------------------------------------------------------------------------
# 3. Clean antibiotic classes
# ------------------------------------------------------------------------------
classes <- classes_raw |>
  mutate(class = recode(class_raw,
                        Multidrog       = "Multidrug",
                        Chloramphenicol = "Phenicols",
                        Phenicol        = "Phenicols",
                        `Beta-lactam`   = "Beta-lactams",
                        Colistin        = "Polymyxins",
                        Peptides        = "Polymyxins"))
if (MERGE_CARBAPENEM) classes <- classes |> mutate(class = recode(class, Carbapenem = "Beta-lactams"))

# ------------------------------------------------------------------------------
# 4. Check: no gene/class has more reports than studies in the zone (a warning means
#    that some study listed the same gene or class more than once)
# ------------------------------------------------------------------------------
check_dup <- function(d, col, label) {
  bad <- d |> count(zone, .data[[col]], name = "n") |>
    mutate(max_n = n_studies[zone]) |> filter(n > max_n)
  if (nrow(bad) > 0) { warning(label, ": entries exceed number of studies"); print(bad) }
  else message("OK - ", label, ": no entry exceeds the number of studies in its zone")
}
check_dup(args,    "key",   "genes")
check_dup(classes, "class", "classes")

# ------------------------------------------------------------------------------
# 5. Tables by zone
#    n_reports = number of reports (rows in the charted sheet) of the gene or class in the zone
#    share     = n_reports / total reports of genes (or classes) in the zone
#    Study identifiers are not stored in the charting sheets, so reports cannot be
#    traced back to individual studies.
# ------------------------------------------------------------------------------
tab_genes <- args |>
  count(zone, gene_label, name = "n_reports") |>
  group_by(zone) |>
  mutate(share = n_reports / sum(n_reports)) |>
  ungroup() |>
  arrange(zone, desc(n_reports), gene_label)
write.csv(tab_genes, file.path(out_dir, "table_genes_by_zone.csv"), row.names = FALSE)

tab_classes <- classes |>
  count(zone, class, name = "n_reports") |>
  group_by(zone) |>
  mutate(share = n_reports / sum(n_reports)) |>
  ungroup() |>
  arrange(zone, desc(n_reports), class)
write.csv(tab_classes, file.path(out_dir, "table_classes_by_zone.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. Numbers for the text
# ------------------------------------------------------------------------------
presence <- classes |> distinct(zone, class) |> mutate(v = 1) |>
  pivot_wider(names_from = zone, values_from = v, values_fill = 0) |>
  as.data.frame()
rownames(presence) <- presence$class
presence <- presence |> select(-class)
n_zones_per_class <- rowSums(presence)

cat("\n===== NUMBERS FOR THE TEXT =====\n")
cat("Gene entries in raw sheet:               ", nrow(genes_raw), "\n")
cat("Distinct gene names as typed:            ", n_distinct(genes_raw$gene_raw), "\n")
cat("Distinct genes after cleaning (no MGEs): ", n_distinct(args$key), "\n")
cat("Mobile genetic element entries removed:  ", nrow(mges), " (", n_distinct(mges$key), " distinct)\n", sep = "")
cat("Distinct antibiotic classes (cleaned):   ", n_distinct(classes$class), "\n")
cat("Classes per zone:\n"); print(colSums(presence))
cat("Classes present in all five zones:       ", sum(n_zones_per_class == 5), "\n")
print(sort(rownames(presence)[n_zones_per_class == 5]))
cat("\nMobile genetic elements reported (entries per zone):\n")
print(mges |> mutate(element = case_when(key_full == "inti1"           ~ "intI1",
                                          str_detect(key_full, "^tnp") ~ "tnpA (all variants)",
                                          TRUE ~ gene_label)) |>
        count(element, zone) |> pivot_wider(names_from = zone, values_from = n, values_fill = 0))
cat("\nTop 5 genes per zone (n studies):\n")
print(tab_genes |> group_by(zone) |> slice_head(n = 5) |>
        select(zone, gene_label, n_reports, share) |> as.data.frame())
write.csv(mges |> count(zone, gene_label), file.path(out_dir, "mge_reports.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 7. Figures (TIFF, LZW, 300 dpi, RGB, Arial)
# ------------------------------------------------------------------------------
theme_set(theme_minimal(base_size = 11, base_family = font_fam))
zone_lab <- c(Z1 = "A) Waste treatment areas (Z1)", Z2 = "B) Urban and traffic areas (Z2)",
              Z3 = "C) Livestock farms and grazing areas (Z3)", Z4 = "D) Hospitals and medical settings (Z4)",
              Z5 = "E) Educational institutions and university campuses (Z5)")

# ---- Fig 3: top 10 genes per zone -------------------------------------------
fig3_data <- tab_genes |>
  group_by(zone) |>
  filter(n_reports >= 2) |>          # only genes with 2+ reports (avoids arbitrary ties)
  arrange(desc(n_reports), gene_label, .by_group = TRUE) |>
  slice_head(n = 10) |>
  mutate(rank = row_number()) |> ungroup() |>
  mutate(x = factor(paste(zone, sprintf("%02d", rank), gene_label, sep = "|")),
         panel = zone_lab[zone])
fig3_data$x <- factor(fig3_data$x, levels = sort(unique(as.character(fig3_data$x))))

tiff(file.path(out_dir, "Fig3.tiff"), width = 7.5, height = 8, units = "in",
     res = 300, compression = "lzw", type = "cairo")
print(
  ggplot(fig3_data, aes(x = x, y = 1, fill = share)) +
    geom_tile(color = "white") +
    facet_wrap(~panel, ncol = 1, scales = "free_x") +
    scale_x_discrete(labels = function(v) sub("^[^|]*\\|[^|]*\\|", "", v)) +
    scale_fill_gradient(low = "#fee8c8", high = "#d7301f", name = "Relative\nfrequency") +
    labs(x = NULL, y = NULL) +
    theme(axis.text.y = element_blank(), panel.grid = element_blank(),
          axis.text.x = element_text(size = 9, angle = 45, hjust = 1),
          strip.text = element_text(size = 10, face = "bold", hjust = 0),
          legend.title = element_text(size = 10), legend.text = element_text(size = 9),
          plot.margin = margin(2, 2, 2, 2, "pt"))
)
invisible(dev.off())

# ---- Fig 4: relative frequency of classes by zone ----------------------------
# Palette: the classes shared by all five zones get strong, colour-blind-safe colours
# (Okabe-Ito); the zone-specific classes get muted tones so the shared ones stand out.
shared_cl <- sort(rownames(presence)[n_zones_per_class == 5])
other_cl  <- sort(setdiff(unique(as.character(tab_classes$class)), shared_cl))
okabe <- c("#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#999999")
pal_named <- c(setNames(okabe[seq_along(shared_cl)], shared_cl),
               setNames(grDevices::hcl.colors(length(other_cl), "Pastel 1"), other_cl))
tab_classes$class <- factor(as.character(tab_classes$class), levels = c(shared_cl, other_cl))

tiff(file.path(out_dir, "Fig4.tiff"), width = 7.5, height = 7.2, units = "in",
     res = 300, compression = "lzw", type = "cairo")
print(
  ggplot(tab_classes, aes(x = zone, y = share, fill = class)) +
    geom_col(position = "fill") +
    scale_fill_manual(values = pal_named) +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "Sampling area", y = "Relative frequency (%)", fill = "Antibiotic class") +
    theme(legend.position = "bottom", legend.key.size = unit(0.4, "cm"),
          axis.title = element_text(size = 11), axis.text = element_text(size = 9),
          legend.title = element_text(size = 10, face = "bold"), legend.text = element_text(size = 8.5),
          plot.margin = margin(2, 2, 2, 2, "pt")) +
    guides(fill = guide_legend(nrow = 5, title.position = "top", title.hjust = 0.5))
)
invisible(dev.off())

# ---- Fig 5: UpSet plot of classes shared between zones -----------------------
tiff(file.path(out_dir, "Fig5.tiff"), width = 7.5, height = 5, units = "in",
     res = 300, compression = "lzw", type = "cairo")
print(
  upset(presence, sets = colnames(presence), order.by = "freq",
        main.bar.color = "#2171b5", sets.bar.color = "#6baed6",
        text.scale = c(1.1, 1.1, 1.0, 1.0, 1.0, 1.0), point.size = 3, line.size = 0.8,
        mb.ratio = c(0.55, 0.45),
        mainbar.y.label = "Shared classes",
        sets.x.label = "Number of unique\nclasses per area")
)
invisible(dev.off())

# ##############################################################################
# PART 2. Fig 2: general characteristics of the included studies (n = 49)
#   A: publications per year   B: studies per sampling zone   C: map of countries
# ##############################################################################

# ---- 2.1 Read S1 table (header is on row 3) ---------------------------
s1 <- read_excel(s1_file, sheet = "S1 Table", skip = 2)
names(s1) <- trimws(names(s1))
s1 <- s1 |> filter(!is.na(ID), grepl("^[0-9]+$", as.character(ID)))
stopifnot(nrow(s1) == 49)

# ---- 2. Panel A: studies per year ------------------------------------
s1$year <- as.integer(str_extract(s1$Reference, "(19|20)\\d{2}"))
by_year <- s1 |> count(year) |>
  right_join(tibble(year = min(s1$year):max(s1$year)), by = "year") |>
  mutate(n = ifelse(is.na(n), 0L, n)) |> arrange(year)

# ---- 3. Panel B: studies per zone ------------------------------------
# Counts: n_studies, defined in the settings at the top
zone_names <- c(Z1 = "Waste treatment areas",
                Z2 = "Urban and traffic areas",
                Z3 = "Livestock farms and grazing areas",
                Z4 = "Hospitals and medical settings",
                Z5 = "Educational institutions and university campuses")
by_zone <- tibble(zone = names(n_studies), n = as.integer(n_studies),
                  label = str_wrap(zone_names[names(n_studies)], 26))

# ---- 4. Panel C: studies per country ---------------------------------
# A study in several countries counts once in each. Hong Kong is not drawn
# separately on the map, so it is dropped (China keeps its own studies).
by_country <- s1 |>
  transmute(country = str_split(Country, ",\\s*(?![^()]*\\))")) |>
  tidyr::unnest(country) |>
  mutate(country = str_trim(country)) |>
  filter(!str_detect(country, "Hong Kong")) |>
  mutate(admin = recode(country, "United States" = "United States of America")) |>
  count(admin, name = "n")

world <- ne_countries(scale = "medium", returnclass = "sf") |> filter(admin != "Antarctica")
missing <- setdiff(by_country$admin, world$admin)
if (length(missing)) warning("Country names not found in the map: ", paste(missing, collapse = ", "))
world <- world |> left_join(by_country, by = "admin") |>
  mutate(bin = cut(n, breaks = c(0, 1, 3, 10, Inf), labels = c("1", "2–3", "4–10", "> 10")))

# ---- 5. Common theme -------------------------------------------------
blue <- "#2F5C9E"; orange <- "#D9703C"
base <- theme_minimal(base_size = 9, base_family = font_fam) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
        axis.title = element_text(size = 9), axis.text = element_text(colour = "grey20"))

pA <- ggplot(by_year, aes(year, n)) +
  geom_line(colour = blue, linewidth = 0.7) +
  geom_point(colour = orange, size = 2.2) +
  geom_text(aes(label = n), vjust = -1, size = 2.9, family = font_fam) +
  scale_x_continuous(breaks = by_year$year) +
  scale_y_continuous(breaks = seq(0, 15, 3), limits = c(0, max(by_year$n) + 2), expand = c(0, 0)) +
  labs(x = "Publication year", y = "Number of studies") +
  base + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank())

pB <- ggplot(by_zone, aes(x = n, y = reorder(label, n))) +
  geom_col(fill = blue, width = 0.65) +
  geom_text(aes(label = n), hjust = -0.3, size = 2.9, family = font_fam) +
  scale_x_continuous(limits = c(0, max(by_zone$n) + 3), expand = c(0, 0)) +
  labs(x = "Number of studies", y = NULL) +
  base + theme(panel.grid.major.y = element_blank())

# Labels: number of studies on the countries with 2 or more studies (1-study countries are read from the legend)
polys <- suppressWarnings(st_cast(filter(world, !is.na(n), n >= 2), "POLYGON"))
polys$area <- as.numeric(st_area(polys))
polys <- polys |> group_by(admin) |> slice_max(area, n = 1) |> ungroup()   # main landmass (e.g. contiguous US)
lab_pts <- suppressWarnings(st_point_on_surface(polys))
lab_pts$txt <- ifelse(lab_pts$n > 10, "white", "grey10")

pC <- ggplot() +
  geom_sf(data = world, fill = "grey85", colour = "white", linewidth = 0.1) +      # all countries in grey
  geom_sf(data = filter(world, !is.na(bin)), aes(fill = bin), colour = "white", linewidth = 0.1) +
  scale_fill_manual(values = c("1" = "#c6dbef", "2\u20133" = "#6baed6", "4\u201310" = "#2171b5", "> 10" = "#08306b"),
                    name = "Number of studies", drop = FALSE,
                    guide = guide_legend(nrow = 1, title.position = "left",
                                         keywidth = unit(0.9, "cm"), keyheight = unit(0.3, "cm"))) +
  geom_sf_text(data = lab_pts, aes(label = n, colour = txt), size = 3.4, fontface = "bold", family = font_fam) +
  scale_colour_identity() +
  coord_sf(crs = "+proj=robin", expand = FALSE) +
  theme_void(base_family = font_fam, base_size = 9) +
  theme(legend.position = "bottom", legend.title = element_text(size = 9), legend.text = element_text(size = 8.5))

fig <- (pA | pB) / pC + plot_layout(heights = c(1, 1.35)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 11, family = font_fam))

ggsave(file.path(out_dir, "Fig2.tiff"), fig, width = 7.5, height = 6.8, dpi = 300, device = "tiff", compression = "lzw", bg = "white")

# ---- 6. Numbers to check against the text ----------------------------
cat("\nStudies per year (total", sum(by_year$n), "):\n"); print(as.data.frame(by_year))
cat("\nStudies per zone:\n"); print(as.data.frame(by_zone[, c("zone", "n")]))
cat("\nStudies per country:\n"); print(as.data.frame(arrange(by_country, desc(n))))
write.csv(by_country, file.path(out_dir, "fig2_countries.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# R version and packages used (copy the first line into the Methods)
# ------------------------------------------------------------------------------
writeLines(c(R.version.string, "", capture.output(sessionInfo())),
           file.path(out_dir, "session_info.txt"))
message("\nDone. Tables, figures and session_info.txt saved in ./", out_dir, "/")
