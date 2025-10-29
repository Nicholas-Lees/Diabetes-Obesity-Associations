dem <- read_xpt("C:/Users/03lee/OneDrive/Desktop/RData/Personal_Projects/First_Diabetes_Project/DEMO_I_2015to2016cycle.xpt")
mec <- read_xpt("C:/Users/03lee/OneDrive/Desktop/RData/Personal_Projects/First_Diabetes_Project/BMX_I_2015to2016cycle.xpt")
ogtt <- read_xpt("C:/Users/03lee/OneDrive/Desktop/RData/Personal_Projects/First_Diabetes_Project/OGTT_I_2015to2016cycle.xpt")
pfg <- read_xpt("C:/Users/03lee/OneDrive/Desktop/RData/Personal_Projects/First_Diabetes_Project/PFG_I_2015to2016cycle.xpt")
ghb <- read_xpt("C:/Users/03lee/OneDrive/Desktop/RData/Personal_Projects/First_Diabetes_Project/GHB_I_2015to2016cycle.xpt")

# Applies functions
wrangle <- wrangle_func(DATAogtt = ogtt, DATAmec = mec, DATApfg = pfg, DATAghb = ghb, DATAdem = dem)
wrangle <- strat(wrangle)
wrangle <- dmDet(wrangle)
wrangle <- obDet(wrangle)
wrangle <- ghbDet(wrangle)
wrangle <- pfgDet(wrangle)
wrangle <- dmTotResult(wrangle)
wrangle$status <- paste0(wrangle$diabetes_result, "/", wrangle$bmi_result)

# Continue here to get stratified summary statistics
strat_tbl <- strat_tbl(wrangle)
print(strat_tbl)

strat_tbl <- strat_tbl %>%
        tab_source_note(
                source_note =    "𝗙𝗶𝗴𝘂𝗿𝗲 𝟭: Cross-tabulation of diabetes 
                                 (present/absent) and obesity (present/absent), 
                                 stratified by sex, age, education level, and 
                                 marital status. Moderate-to-strong associations exist for all subgroups. 
                                 The presence of confounders 
                                 can be ruled out because (1) all stratified subgroups 
                                 have confidence intervals that overlap with that of 
                                 the unstratified total (2.87, 2.26-3.64), and (2) 
                                 confidence intervals overlap across each stratum. 
                                 Slightly stronger associations might be  
                                 present for females (3.87, 2.65-5.65) compared 
                                 to males (2.39, 1.75-3.27), and for divorced people 
                                 (5.65, 2.62-12.21) compared to people with different 
                                 marital statuses. Diabetes prevalence 
                                 is exceptionally low for people under the age 
                                 of 27 (14 out of 678; 2.06%), those whose 
                                 education levels were not determined (3 out of 
                                 339; 0.88%), and those whose marital statuses 
                                 were not determined (3 out of 339; 0.88%)."
        )

# Calculate beta and odds ratios
logReg(wrangle)
b_fiveUnit_bmi <- 0.0754171 * 5
ORbmi <- exp(b_fiveUnit_bmi)
b_fiveUnit_age <- 0.0519632 * 5
ORage <- exp(b_fiveUnit_age)

# Calculate z and p-values
pHatDM <- 324/2713
pHatOB <- 1013/2713
pDM <- 0.133
pOB <- 0.296
n <- 2713
zDM <- (pHatDM-pDM)/sqrt(pDM*(1-pDM)/n)
zOB <- (pHatOB-pOB)/sqrt(pOB*(1-pOB)/n)
pDM <- 2 * (1 - pnorm(abs(zDM)))
pOB <- 2 * (1 - pnorm(abs(zOB)))


save(strat_tbl, file = "Diabetes_Script_Data.RData")
# save table as png
library(htmltools)
library(webshot2)

html_file <- "strat_tbl.html"
png_file  <- "strat_tbl.png"

save_html(as_raw_html(strat_tbl), html_file)
webshot(html_file, png_file, vwidth = 1025, vheight = 1000)



















