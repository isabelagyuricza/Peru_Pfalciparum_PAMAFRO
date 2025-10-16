# This function takes a dataframe/sheet with samples as rows and one column
# for each target with CTs values to do hrp2 and hrp3 deletion calls. In order 
# to make calls this dataframe has to have 1 column for ldh, 1 column for humanbb, 
# 1 column for hrp2 and 1 column for hrp3. 

# Criteria for deletion call based on lab's protocol: 
# 1) In order for a sample to be suitable, BOTH ldh and humanbb amplification has
# to be non-NA and CTs have to be between 15 and 35. If so, sample is VALID.
# 2) If hrp2 or hrp3 amplified but Ct < 15, then we consider an artifact.
# 3) If hrp2 or hrp3 amplified but Ct > 35, then we consider "Possible hrp2 deletion 
# - manual review required." If they are positive but >3 cycles greater than LDH, 
# then we consider "Possible hrp2 deletion mixed infection - manual review required".

# Name: Isabela Gerdes Gyuricza - Parr Lab
# Date: 3/20/2025

require(dplyr)

call_hrp_deletions <- function(df, hrp2_col, hrp3_col, ldh_col, humbb_col) {
  df <- df %>%
    mutate(
      hrp2_ldh_subtraction = .data[[hrp2_col]] - .data[[ldh_col]],
      hrp3_ldh_subtraction = .data[[hrp3_col]] - .data[[ldh_col]]
    ) %>%
    mutate(
      suitability = case_when(
        is.na(.data[[ldh_col]]) | is.na(.data[[humbb_col]]) | .data[[ldh_col]] > 35 | .data[[ldh_col]] < 15 | .data[[humbb_col]] > 35 | .data[[humbb_col]] < 15 ~ "Invalid - insufficient DNA",
        TRUE ~ "Valid"
      ),
      hrp2_deleted = case_when(
        suitability != "Valid" ~ NA_character_,
        .data[[hrp2_col]] < 15 ~ "CT < 15, possible artifact",
        is.na(.data[[hrp2_col]]) ~ "hrp2 deletion",
        .data[[hrp2_col]] > 35 ~ "Possible hrp2 deletion - manual review required",
        hrp2_ldh_subtraction > 3 ~ "Possible hrp2 deletion mixed infection - manual review required",
        hrp2_ldh_subtraction < 3 ~ "No deletion",
        TRUE ~ NA_character_
      ),
      hrp3_deleted = case_when(
        suitability != "Valid" ~ NA_character_,
        .data[[hrp3_col]] < 15 ~ "CT < 15, possible artifact",
        is.na(.data[[hrp3_col]]) ~ "hrp3 deletion",
        .data[[hrp3_col]] > 35 ~ "Possible hrp3 deletion - manual review required",
        hrp3_ldh_subtraction > 3 ~ "Possible hrp3 deletion mixed infection - manual review required",
        hrp3_ldh_subtraction < 3 ~ "No deletion",
        TRUE ~ NA_character_
      ),
      Final_genotype = case_when(
        suitability != "Valid" ~ suitability,
        grepl("Possible", hrp2_deleted) | grepl("Possible", hrp3_deleted) ~ "Possible deletion - manual review required",
        grepl("CT < 15", hrp2_deleted) | grepl("CT < 15", hrp3_deleted) ~ "CT < 15, possible artifact",
        hrp2_deleted == "hrp2 deletion" & hrp3_deleted == "hrp3 deletion" ~ "Double deleted",
        hrp2_deleted == "hrp2 deletion" & hrp3_deleted == "No deletion" ~ "hrp2 deleted only",
        hrp2_deleted == "No deletion" & hrp3_deleted == "hrp3 deletion" ~ "hrp3 deleted only",
        hrp2_deleted == "No deletion" & hrp3_deleted == "No deletion" ~ "Wild-type",
        TRUE ~ NA_character_
      )
    )
  
  return(df)
}

# Example of how to run this function:
#data <- read.csv("qpcr_amplification_results.csv")
# result <- call_hrp_deletions(data, 
#                              hrp2_col = "HRP2",
#                              hrp3_col = "HRP3",
#                              ldh_col = "LDH",
#                              humbb_col = "HUMBB")
# write.csv(result, file = "deletion_calls.csv")