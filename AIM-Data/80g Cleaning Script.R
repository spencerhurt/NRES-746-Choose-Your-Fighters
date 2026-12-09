setwd("~/Documents/Classes/NRES 746 Advanced Analysis/Final Project")
library(tidyverse)
library(sf)
library(stringr)
library(readr)

# Get the data into a single combined dataset ====
lmf_path <- "13m_13r_80g/80g_BLM_Natl_AIM_LMF_Public.gdb"
layers <- st_layers(lmf_path)
print(layers)
lmfraw <- st_read(dsn = lmf_path, layer = "_80g_BLM_Natl_AIM_LMF_Public")

tdpath <- "13m_13r_80g/80g_BLM_Natl_AIM_Terradat_Public.gdb"
layers <- st_layers(tdpath)
layers
tdraw <- st_read(dsn = tdpath, layer = "_80g_BLM_Natl_AIM_Terradat_Public")

length(unique(lmfraw$PlotID))

tdgoodcols <- tdraw %>%
  dplyr::select(PrimaryKey:Hgt_Species_Avg_n) %>%
  dplyr::select(!c(AdminState, State))

lmfgoodcols <- lmfraw %>%
  dplyr::select(PrimaryKey:Hgt_Species_Avg_n) %>%
  dplyr::select(!c(AdminState, State))

combined <- bind_rows(tdgoodcols, lmfgoodcols)

# Keep only the most recent visit to a plot
combined <- combined %>%
  mutate(DateVisited = as.Date(DateVisited)) %>%
  group_by(PlotID) %>%
  slice_max(order_by = DateVisited, n = 1, with_ties = TRUE) %>%
  ungroup()

# Some plots are the same but have different plot IDs. If there are two plots within 15m of each other, keep most recent

# 1. Get one row per plot visit
sfplots <- combined %>%
  mutate(DateVisited = as.Date(DateVisited)) %>%
  group_by(PrimaryKey) %>%
  slice(1) %>%
  ungroup()

# 2. Find plots within 15 meters of one another
nearby <- st_is_within_distance(sfplots, sfplots, dist = 15)

# 3. Work from newest to oldest
sfplots <- sfplots %>%
  arrange(desc(DateVisited))

nearby <- st_is_within_distance(sfplots, sfplots, dist = 15)

# 4. Keep the newest plot, removing nearby older plots
keep <- rep(TRUE, nrow(sfplots))

for (i in seq_len(nrow(sfplots))) {
  if (keep[i]) {
    neighbors <- nearby[[i]]
    neighbors <- neighbors[neighbors > i]
    keep[neighbors] <- FALSE
  }
}

# 5. Retain all species observations from selected visits
combined <- combined %>%
  mutate(DateVisited = as.Date(DateVisited)) %>%
  semi_join(
    sfplots %>%
      st_drop_geometry() %>%
      filter(keep) %>%
      select(PrimaryKey),
    by = "PrimaryKey"
  )


# Add nSpecies column
combined <- combined %>%
  group_by(PlotID) %>%
  mutate(
    nSpecies = n_distinct(ScientificName[AH_SpeciesCover > 0 & !is.na(AH_SpeciesCover)],
                          na.rm = TRUE)
  ) %>%
  ungroup()


  

# Step 1: Create a new taxonomic column that I will actually use for analysis ====
# Create a table of unique scientific names
taxa <- combined %>%
  filter(!is.na(ScientificName), ScientificName != "") %>%
  group_by(ScientificName) %>%
  summarise(
    n_records = n(),
    n_plot_visits = n_distinct(PlotID),
    species_codes = paste(sort(unique(na.omit(Species))), collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(ScientificName)

# Check of Taxa - is the species code one that is found in CA, OR, or NV?
# Using USDA PLANTS checklist - limitation is that it's for the whole state

ca_list <- read.csv("California_NRCS_csv.txt")
or_list <- read.csv("Oregon_NRCS_csv.txt")
nv_list <- read.csv("Nevada_NRCS_csv.txt")

# Function to extract all accepted and synonym codes
get_codes <- function(checklist) {
  checklist %>%
    dplyr::select(Symbol, Synonym.Symbol) %>%
    unlist(use.names = FALSE) %>%
    na.omit() %>%
    str_trim() %>%
    toupper() %>%
    unique()
}

# Get codes for each state
nv_codes <- get_codes(nv_list)
or_codes <- get_codes(or_list)
ca_codes <- get_codes(ca_list)

# Check each taxon against the three checklists
taxa_checked <- taxa %>%
  mutate(
    code = toupper(str_trim(species_codes)),
    Nevada = code %in% nv_codes,
    Oregon = code %in% or_codes,
    California = code %in% ca_codes
  )

# Return taxa whose codes are missing from ALL three lists
taxa_missing <- taxa_checked %>%
  filter(
    !Nevada,
    !Oregon,
    !California
  )


#write.csv(st_drop_geometry(taxa_missing), "nonrange.csv")





# Manually corrected values on that spreadsheet. Now I'm going to correct the taxa object
taxonomic_corrections <- read_csv("nonrange.csv")

taxa <- taxa %>%
  left_join(
    taxonomic_corrections %>%
      dplyr::select(Original, Corrected),
    by = c("ScientificName" = "Original")
  ) %>%
  mutate(
    OriginalScientificName = ScientificName,
    ScientificName = coalesce(Corrected, OriginalScientificName)
  ) %>%
  dplyr::select(-Corrected)

# Deal w subspecies - first two words of name
taxa <- taxa %>%
  mutate(
    StandardTaxon = ScientificName %>%
      str_trim() %>%
      str_remove("\\s*\\([^)]*\\)") %>%  # Remove parenthetical descriptions
      str_squish() %>%
      str_extract("^\\S+(?:\\s+\\S+)?")
  )

# Check subspecies deal with - looks good

subcheck <- taxa %>%
  filter(
    str_trim(ScientificName) != StandardTaxon
  ) %>%
  dplyr::select(ScientificName, StandardTaxon, n_records, n_plot_visits)


# Decide to keep genus or species
# Identify genus-only records
taxa <- taxa %>%
  mutate(
    Genus = word(StandardTaxon, 1),
    TaxonomicLevel = if_else(
      str_detect(StandardTaxon, "\\s"),
      "Species-level",
      "Genus-level"
    )
  )

# Summarize each genus
genus_summary <- taxa %>%
  group_by(Genus) %>%
  summarise(
    n_genus_only_names = sum(TaxonomicLevel == "Genus-level", na.rm = TRUE),
    n_species_level_names = sum(TaxonomicLevel == "Species-level", na.rm = TRUE),
    genus_only_records = sum(
      n_records[TaxonomicLevel == "Genus-level"],
      na.rm = TRUE
    ),
    species_level_records = sum(
      n_records[TaxonomicLevel == "Species-level"],
      na.rm = TRUE
    ),
    species_names = paste(
      StandardTaxon[TaxonomicLevel == "Species-level"],
      collapse = "; "
    ),
    .groups = "drop"
  ) %>%
  arrange(desc(genus_only_records))

# Look at proportion that are identified only to genus. 
# If >50% are only to genus, just use genus and lump all species into that category. If <50%, use species level.
genus_summary <- genus_summary %>%
  mutate(
    total_observations = genus_only_records + species_level_records,
    proportion_genus_level = genus_only_records / total_observations,
    lump_to_genus = proportion_genus_level > 0.50
  )

# Look at which genera are getting lumped, for reference
lumped <- genus_summary %>%
  filter(lump_to_genus == TRUE)

# Create FinalTaxon Column, which has the final taxonomic unit used
taxa <- taxa %>%
  left_join(
    genus_summary %>%
      sf::st_drop_geometry() %>%
      dplyr::select(Genus, lump_to_genus),
    by = "Genus"
  ) %>%
  mutate(
    FinalTaxon = case_when(
      lump_to_genus ~ Genus,
      TRUE ~ StandardTaxon
    )
  )





# Now, join the FinalTaxon assignments back into my combined data set
combined_clean <- combined %>%
  left_join(
    taxa %>%
      sf::st_drop_geometry() %>%
      dplyr::select(OriginalScientificName, FinalTaxon),
    by = c("ScientificName" = "OriginalScientificName")
  ) %>%
  mutate(
    FinalTaxon = if_else(is.na(ScientificName), "Other", FinalTaxon)
  )



# Next step: Which ones co-occur with cheatgrass in more than 30 plots?


# Assumes one row per PrimaryKey and standardized taxon
cheatgrass_visits <- combined_clean %>%
  filter(
    FinalTaxon == "Bromus tectorum",
    AH_SpeciesCover > 0
  ) %>%
  distinct(PlotID)

cooccurrence <- combined_clean %>%
  filter(
    AH_SpeciesCover > 0,
    PlotID %in% cheatgrass_visits$PlotID
  ) %>%
  distinct(PlotID, FinalTaxon) %>%
  count(FinalTaxon, name = "n_cooccurrences") %>%
  arrange(desc(n_cooccurrences))

retained_taxa <- cooccurrence %>%
  filter(n_cooccurrences >= 0.05*n_distinct(combined_clean$PlotID)) %>%
  pull(FinalTaxon)

combined_clean <- combined_clean %>%
  mutate(
    LumpedTaxon = if_else(
      FinalTaxon %in% retained_taxa |
        FinalTaxon == "Bromus tectorum",
      FinalTaxon,
      "Other"
    )
  )

# Check that the multipoint geometries contain only one point - they do!

# 1. Isolate ONLY the MULTIPOINT rows from your mixed geometry dataset
multipoints_only <- combined_clean %>% 
  filter(st_geometry_type(.) == "MULTIPOINT")

# 2. Extract coordinates and count them per feature
multipoint_audit <- multipoints_only %>% 
  st_coordinates() %>% 
  as.data.frame() %>% 
  count(L1, name = "points_inside") %>% 
  filter(points_inside > 1)

# 3. See the results
print(multipoint_audit)






# Add Lat Long
combined_clean <- combined_clean %>%
  st_cast("POINT") %>%            # Fix multipoints
  st_transform(crs = 4326) %>%    # Force WGS84 (Lat/Lon)
  mutate(
    Long = st_coordinates(.)[, "X"],
    Lat = st_coordinates(.)[, "Y"]) %>%
  st_drop_geometry()


# Pivot to wide format - 1 row per plot (Primary Key)
aim_final <- combined_clean %>%
  dplyr::select(
    PrimaryKey, PlotID, Long, Lat, DateVisited, LumpedTaxon,
    AH_SpeciesCover, Hgt_Species_Avg, nSpecies
  ) %>%
  group_by(PrimaryKey, PlotID, Long, Lat, DateVisited, LumpedTaxon, nSpecies) %>%
  summarise(
    AH_SpeciesCover = sum(AH_SpeciesCover, na.rm = TRUE),
    Hgt_Species_Avg = mean(Hgt_Species_Avg, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rename(
    cover = AH_SpeciesCover,
    height = Hgt_Species_Avg
  ) %>%
  pivot_wider(
    id_cols = c(PrimaryKey, PlotID, Long, Lat, DateVisited, nSpecies),
    names_from = LumpedTaxon,
    values_from = c(cover, height),
    values_fill = list(cover = 0),
    names_glue = "{LumpedTaxon} {.value}"
  )

# Separate DateVisted into YearVisited and DayVisited
library(lubridate)

aim_final <- aim_final %>%
  mutate(
    YearVisited = year(DateVisited),
    DayVisited = yday(DateVisited)
  ) %>%
  relocate(YearVisited, DayVisited, .before = DateVisited)

#write.csv(aim_final, "80g Cleaned.csv")


