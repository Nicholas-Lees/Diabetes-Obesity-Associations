install.packages("haven")
library(haven)
install.packages("ggplot2")
library(ggplot2)
install.packages("tidyverse")
library(tidyverse)
install.packages("gtsummary")
library(gtsummary)
library(dplyr)
library(scales)
library(gt)

# This function accomplishes several data wrangling processes to extract id, weight, gluc, and bmi
wrangle_func <- function(DATAogtt, DATAmec, DATApfg, DATAghb, DATAdem) {
        merged <- merge(DATAogtt, DATAmec, by = "SEQN")
        merged <- merge(DATApfg, merged, by = "SEQN")
        merged <- merge(DATAghb, merged, by = "SEQN")
        merged <- merge(DATAdem, merged, by = "SEQN")
        merged <- rename(merged,
                         weight = WTSOG2YR,
                         bmi = BMXBMI,
                         gluc = GTDBL2MN,
                         plasgluc = LBXGLU,
                         ghb = LBXGH,
                         sex = RIAGENDR,
                         age = RIDAGEYR,
                         edu = DMDEDUC2,
                         marital = DMDMARTL,
                         preg = RIDEXPRG)
        merged <- select(merged, "SEQN", "weight", "gluc", "bmi", "plasgluc", 
                         "ghb", "sex", "age", "edu", "marital", "preg")
        merged <- drop_na(merged, weight)
        return(merged)
}

# This function defines stratification variables sex, age, edu, marital, pregnancy
strat <- function(DATA, sex = "sex", age = "age", edu = "edu",
                  marital = "marital", preg = "preg") {
        DATA$sex[is.na(DATA$sex)] <- "unknown"
        DATA$sex[DATA$sex == 1] <- "Male"
        DATA$sex[DATA$sex == 2] <- "Female"
        
        DATA$ageGrp[is.na(DATA$age)] <- "unknown"
        DATA$ageGrp[DATA$age < 27] <- "<27"
        DATA$ageGrp[DATA$age >= 27 & DATA$age <= 54] <- "27-54"
        DATA$ageGrp[DATA$age >= 55] <- ">54"
        
        DATA$edu[is.na(DATA$edu)] <- "unknown"
        DATA$edu[DATA$edu == 1] <- "High School Graduate or Less"
        DATA$edu[DATA$edu == 2] <- "High School Graduate or Less"
        DATA$edu[DATA$edu == 3] <- "High School Graduate or Less"
        DATA$edu[DATA$edu == 4] <- "Some College"
        DATA$edu[DATA$edu == 5] <- "College Graduate or Above"
        DATA$edu[DATA$edu == 7] <- "unknown"
        DATA$edu[DATA$edu == 9] <- "unknown"
        
        DATA$marital[is.na(DATA$marital)] <- "unknown"
        DATA$marital[DATA$marital == 1] <- "Married"
        DATA$marital[DATA$marital == 2] <- "Widowed"
        DATA$marital[DATA$marital == 3] <- "Divorced"
        DATA$marital[DATA$marital == 4] <- "Divorced"
        DATA$marital[DATA$marital == 5] <- "Never Married"
        DATA$marital[DATA$marital == 6] <- "Never Married"
        DATA$marital[DATA$marital == 77] <- "unknown"
        DATA$marital[DATA$marital == 99] <- "unknown"
        
        DATA$preg[is.na(DATA$preg)] <- "unknown"
        DATA$preg[DATA$preg == 1] <- "Pregnant"
        DATA$preg[DATA$preg == 2] <- "Not Pregnant"
        DATA$preg[DATA$preg == 3] <- "unknown"
        
        return(DATA)
}

# This function assigns positive for diabetes (>= 200) or negative for diabetes.
dmDet <- function(DATA, ColChar = "gluc", NewCol = "ogtt_result") {
        for (i in 1:nrow(DATA)) {
                if (is.na(DATA[i, ColChar]) || DATA[i, ColChar] < 200) {
                        DATA[i, NewCol] <- "dm-"
                }
                else {
                        DATA[i, NewCol] <- "dm+"
                }
        }
        return(DATA)
}

# This function assigns positive for obesity (>= 30) or negative for obesity
obDet <- function(DATA, ColChar = "bmi", NewCol = "bmi_result") {
        for (i in 1:nrow(DATA)) {
                if (is.na(DATA[i, ColChar]) || DATA[i, ColChar] < 30) {
                        DATA[i, NewCol] <- "ob-"
                }
                else {
                        DATA[i, NewCol] <- "ob+"
                }
        }
        return(DATA)
}

# This function assigns positive for diabetes (>= 30) or negative for diabetes
ghbDet <- function(DATA, ColChar = "ghb", NewCol = "ghb/HbA1c_result") {
        for (i in 1:nrow(DATA)) {
                if (is.na(DATA[i, ColChar]) || DATA[i, ColChar] < 6.5) {
                        DATA[i, NewCol] <- "dm-"
                }
                else {
                        DATA[i, NewCol] <- "dm+"
                }
        }
        return(DATA)
}

# This function assigns positive for diabetes (>= 126) or negative for diabetes
pfgDet <- function(DATA, ColChar = "plasgluc", NewCol = "pfg_result") {
        for (i in 1:nrow(DATA)) {
                if (is.na(DATA[i, ColChar]) || DATA[i, ColChar] < 126) {
                        DATA[i, NewCol] <- "dm-"
                }
                else {
                        DATA[i, NewCol] <- "dm+"
                }
        }
        return(DATA)
}

# This function finds the final result. If at least one test is dm+ then the overall result is dm+
dmTotResult <- function(DATA, ogtt = "ogtt_result", ghb = "ghb/HbA1c_result", pfg = "pfg_result", NewCol = "diabetes_result") {
        for (i in 1:nrow(DATA)) {
                if (DATA[i, ogtt] == "dm+" || DATA[i, ghb] == "dm+" || DATA[i, pfg] == "dm+") {
                        DATA[i, NewCol] <- "dm+"
                }
                else {
                        DATA[i, NewCol] <- "dm-"
                }
        }
        return(DATA)
}

# This function creates stratified table and odds ratios
strat_tbl <- function(DATA) {
        df <- tibble(
                Categories = c("Total",
                               "Male", "Female",
                               "<27", "27-54", ">54", 
                               "High School Graduate or Less", "Some College", "College Graduate or Above", "Unknown Education Level",
                               "Married", "Widowed", "Divorced", "Never Married", "Unknown Marital Status")
        )
        
        # Creates n(%) column
        n_tbl <- integer(15)
        n_tbl2 <- sum(DATA$weight[DATA$sex == "Male"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl3 <- sum(DATA$weight[DATA$sex == "Female"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl4 <- sum(DATA$weight[DATA$ageGrp == "<27"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl5 <- sum(DATA$weight[DATA$ageGrp == "27-54"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl6 <- sum(DATA$weight[DATA$ageGrp == ">54"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl7 <- sum(DATA$weight[DATA$edu == "High School Graduate or Less"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl8 <- sum(DATA$weight[DATA$edu == "Some College"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl9 <- sum(DATA$weight[DATA$edu == "College Graduate or Above"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl10 <- sum(DATA$weight[DATA$edu == "unknown"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl11 <- sum(DATA$weight[DATA$marital == "Married"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl12 <- sum(DATA$weight[DATA$marital == "Widowed"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl13 <- sum(DATA$weight[DATA$marital == "Divorced"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl14 <- sum(DATA$weight[DATA$marital == "Never Married"]) / sum(DATA$weight) * nrow(DATA)
        n_tbl15 <- sum(DATA$weight[DATA$marital == "unknown"]) / sum(DATA$weight) * nrow(DATA)
        
        n_tbl[1] <- paste(nrow(DATA), "(100)")
        for (i in 2:15) {
                var <- paste0("n_tbl", i) %>% get() %>% round()
                n_tbl[i] <- paste0(var, " (", round(var / nrow(DATA)*100, 0), ")")    
        }
        df <- mutate(df, "n(%)" = n_tbl)
        
        # Creates DM+/OB+ column
        dmob_1 <- integer(15)
        dmob1_1 <- sum(DATA$weight[DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob2_1 <- sum(DATA$weight[DATA$sex == "Male" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob3_1 <- sum(DATA$weight[DATA$sex == "Female" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob4_1 <- sum(DATA$weight[DATA$ageGrp == "<27" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob5_1 <- sum(DATA$weight[DATA$ageGrp == "27-54" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob6_1 <- sum(DATA$weight[DATA$ageGrp == ">54" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob7_1 <- sum(DATA$weight[DATA$edu == "High School Graduate or Less" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob8_1 <- sum(DATA$weight[DATA$edu == "Some College" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob9_1 <- sum(DATA$weight[DATA$edu == "College Graduate or Above" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob10_1 <- sum(DATA$weight[DATA$edu == "unknown" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob11_1 <- sum(DATA$weight[DATA$marital == "Married" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob12_1 <- sum(DATA$weight[DATA$marital == "Widowed" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob13_1 <- sum(DATA$weight[DATA$marital == "Divorced" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob14_1 <- sum(DATA$weight[DATA$marital == "Never Married" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob15_1 <- sum(DATA$weight[DATA$marital == "unknown" & DATA$status == "dm+/ob+"]) / sum(DATA$weight) * nrow(DATA)
        
        dmob_1[1] <- paste0(round(dmob1_1), " (", round(dmob1_1 / nrow(DATA)*100, 0), ")")
        for (i in 2:15) {
                var <- paste0("dmob", i, "_1") %>% get() %>% round()
                dmob_1[i] <- paste0(var, " (", round(var / dmob1_1*100, 0), ")")    
        }
        df <- mutate(df, "DM+/OB+" = dmob_1)
        
        # Creates DM-/OB+ column
        dmob_2 <- integer(15)
        dmob1_2 <- sum(DATA$weight[DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob2_2 <- sum(DATA$weight[DATA$sex == "Male" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob3_2 <- sum(DATA$weight[DATA$sex == "Female" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob4_2 <- sum(DATA$weight[DATA$ageGrp == "<27" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob5_2 <- sum(DATA$weight[DATA$ageGrp == "27-54" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob6_2 <- sum(DATA$weight[DATA$ageGrp == ">54" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob7_2 <- sum(DATA$weight[DATA$edu == "High School Graduate or Less" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob8_2 <- sum(DATA$weight[DATA$edu == "Some College" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob9_2 <- sum(DATA$weight[DATA$edu == "College Graduate or Above" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob10_2 <- sum(DATA$weight[DATA$edu == "unknown" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob11_2 <- sum(DATA$weight[DATA$marital == "Married" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob12_2 <- sum(DATA$weight[DATA$marital == "Widowed" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob13_2 <- sum(DATA$weight[DATA$marital == "Divorced" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob14_2 <- sum(DATA$weight[DATA$marital == "Never Married" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        dmob15_2 <- sum(DATA$weight[DATA$marital == "unknown" & DATA$status == "dm-/ob+"]) / sum(DATA$weight) * nrow(DATA)
        
        dmob_2[1] <- paste0(round(dmob1_2), " (", round(dmob1_2 / nrow(DATA)*100, 0), ")")
        for (i in 2:15) {
                var <- paste0("dmob", i, "_2") %>% get() %>% round()
                dmob_2[i] <- paste0(var, " (", round(var / dmob1_2*100, 0), ")")    
        }
        df <- mutate(df, "DM-/OB+" = dmob_2)
        
        # Creates DM+/OB- column
        dmob_3 <- integer(15)
        dmob1_3 <- sum(DATA$weight[DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob2_3 <- sum(DATA$weight[DATA$sex == "Male" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob3_3 <- sum(DATA$weight[DATA$sex == "Female" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob4_3 <- sum(DATA$weight[DATA$ageGrp  == "<27" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob5_3 <- sum(DATA$weight[DATA$ageGrp  == "27-54" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob6_3 <- sum(DATA$weight[DATA$ageGrp  == ">54" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob7_3 <- sum(DATA$weight[DATA$edu == "High School Graduate or Less" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob8_3 <- sum(DATA$weight[DATA$edu == "Some College" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob9_3 <- sum(DATA$weight[DATA$edu == "College Graduate or Above" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob10_3 <- sum(DATA$weight[DATA$edu == "unknown" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob11_3 <- sum(DATA$weight[DATA$marital == "Married" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob12_3 <- sum(DATA$weight[DATA$marital == "Widowed" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob13_3 <- sum(DATA$weight[DATA$marital == "Divorced" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob14_3 <- sum(DATA$weight[DATA$marital == "Never Married" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob15_3 <- sum(DATA$weight[DATA$marital == "unknown" & DATA$status == "dm+/ob-"]) / sum(DATA$weight) * nrow(DATA)
        
        dmob_3[1] <- paste0(round(dmob1_3), " (", round(dmob1_3 / nrow(DATA)*100, 0), ")")
        for (i in 2:15) {
                var <- paste0("dmob", i, "_3") %>% get() %>% round()
                dmob_3[i] <- paste0(var, " (", round(var / dmob1_3*100, 0), ")")    
        }
        df <- mutate(df, "DM+/OB-" = dmob_3)
        
        # Creates DM-/OB- column
        dmob_4 <- integer(15)
        dmob1_4 <- sum(DATA$weight[DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob2_4 <- sum(DATA$weight[DATA$sex == "Male" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob3_4 <- sum(DATA$weight[DATA$sex == "Female" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob4_4 <- sum(DATA$weight[DATA$ageGrp == "<27" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob5_4 <- sum(DATA$weight[DATA$ageGrp == "27-54" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob6_4 <- sum(DATA$weight[DATA$ageGrp == ">54" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob7_4 <- sum(DATA$weight[DATA$edu == "High School Graduate or Less" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob8_4 <- sum(DATA$weight[DATA$edu == "Some College" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob9_4 <- sum(DATA$weight[DATA$edu == "College Graduate or Above" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob10_4 <- sum(DATA$weight[DATA$edu == "unknown" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob11_4 <- sum(DATA$weight[DATA$marital == "Married" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob12_4 <- sum(DATA$weight[DATA$marital == "Widowed" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob13_4 <- sum(DATA$weight[DATA$marital == "Divorced" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob14_4 <- sum(DATA$weight[DATA$marital == "Never Married" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        dmob15_4 <- sum(DATA$weight[DATA$marital == "unknown" & DATA$status == "dm-/ob-"]) / sum(DATA$weight) * nrow(DATA)
        
        dmob_4[1] <- paste0(round(dmob1_4), " (", round(dmob1_4 / nrow(DATA)*100, 0), ")")
        for (i in 2:15) {
                var <- paste0("dmob", i, "_4") %>% get() %>% round()
                dmob_4[i] <- paste0(var, " (", round(var / dmob1_4*100, 0), ")")    
        }
        df <- mutate(df, "DM-/OB-" = dmob_4)
        
        # Creates Odds Ratio Column
        OR <- integer(15)
        ORCI <- integer(15)
        for (i in 1:15) {
                statA <- paste0("dmob", i, "_1") %>% get()
                statB <- paste0("dmob", i, "_2") %>% get()
                statC <- paste0("dmob", i, "_3") %>% get()
                statD <- paste0("dmob", i, "_4") %>% get()
                OR[i] <- statA * statD / (statB * statC)
                logOR <- log(OR[i])
                SE_logOR <- sqrt(1/statA + 1/statB + 1/statC + 1/statD)
                lower <- round(exp(logOR - 1.96 * SE_logOR), 2)
                upper <- round(exp(logOR + 1.96 * SE_logOR), 2)
                ORrounded <- round(OR[i], 2)
                ORCI[i] <- paste0(ORrounded, " (", lower, "-", upper, ")")
                }
        df <- mutate(df, "Odds Ratio (95% CI)" = ORCI)

        strat_tbl <- df %>%
                gt(rowname_col = "Categories") %>%
                tab_row_group(
                        label = md("**Sex**"),
                        rows = Categories %in% c("Male", "Female"),
                        id = "sex"
                ) %>%
                tab_row_group(
                        label = md("**Age**"),
                        rows = Categories %in% c("<27", "27-54", ">54"),
                        id = "age"
                ) %>%
                tab_row_group(
                        label = md("**Education Level**"),
                        rows = Categories %in% c("High School Graduate or Less", 
                                                 "Some College",
                                                 "College Graduate or Above",
                                                 "Unknown Education Level"),
                        id = "edu"
                ) %>%
                tab_row_group(
                        label = md("**Marital Status**"),
                        rows = Categories %in% c("Married",
                                                 "Widowed",
                                                 "Divorced",
                                                 "Never Married",
                                                 "Unknown Marital Status"),
                        id = "marital"
                ) %>%
                row_group_order(groups = c("sex",
                                           "age",
                                           "edu",
                                           "marital")
                ) %>%
                tab_style(
                        style = list(
                                cell_fill(color = "gray85"),
                                cell_text(size = px(15))
                        ),
                        locations = cells_row_groups(groups = c("sex",
                                                                "age",
                                                                "edu",
                                                                "marital")
                        )
                ) %>%
                tab_header(
                        title = md("**Diabetes and Obesity**"),
                        subtitle = "NHANES | 2015 to 2016 MEC cycle"
                ) %>%
                opt_align_table_header(align = "left") %>%
                cols_width(
                        stub() ~ px(160),
                        ends_with("(95% CI)") ~ px(200),
                        everything() ~ px(120)
                ) %>%
                tab_stubhead(label = md("Characteristics")) %>%
                opt_table_font(font = google_font("Verdana"), weight = 300)
        return(strat_tbl)
}

# This function performs logistic regression and calculates beta values
logReg <- function(DATA) {
        logdf <- DATA %>% 
                select(weight, age, bmi, diabetes_result) %>% 
                rename(dm = diabetes_result)
        logdf$dm[logdf$dm == "dm-"] <- 0
        logdf$dm[logdf$dm == "dm+"] <- 1
        logdf$dm <- as.integer(logdf$dm)
        
        # Apply weights
        logdf2 <- logdf %>%
                mutate(
                        repeats = round(weight / 100)
                        # round(weight * n() / sum(weight))
                )
        logdf2 <- logdf2 %>% filter(repeats >= 0)
        logdf_expanded <- logdf2 %>%
                slice(rep(1:n(), repeats))
        
        # Apply model
        model <- glm(dm ~ bmi + age,
                     data = logdf_expanded,
                     family = "binomial")

        return(summary(model))
        # return(head(logdf_expanded, n=50))
}
