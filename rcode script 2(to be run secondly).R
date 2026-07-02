library(tableone)

lung <- read.csv("C:/Users/j/Desktop/desktop/research materials, employment/my research/my paper/X2/x2_data.csv")

names(lung) <- c(
  "year","surgery","vital","sex","race",
  "histology","grade2017","grade_clinical",
  "grade_path","stage2000","survival",
  "css_death","sequence","combined_stage","age"
)

lung$survival <- as.numeric(lung$survival)

lung$surgery_bin <- ifelse(lung$surgery=="00",0,1)

lung$age_num <- as.numeric(
  gsub("\\+ years| years","",lung$age)
)

lung2 <- subset(
  lung,
  !is.na(survival) &
    !is.na(age_num) &
    surgery!="Blank(s)" &
    combined_stage!="Blank(s)"
)

saveRDS(lung2,"lung2.rds")



#//

library(tableone)

lung2 <- readRDS("lung2.rds")

vars <- c(
  "age_num",
  "sex",
  "race",
  "histology",
  "combined_stage"
)

tab1 <- CreateTableOne(
  vars=vars,
  strata="surgery_bin",
  data=lung2
)

print(tab1,showAllLevels=TRUE)


#//

library(survival)

lung2 <- readRDS("lung2.rds")

fit <- survfit(
  Surv(survival,vital=="Dead")~surgery_bin,
  data=lung2
)

summary(fit)

cox1 <- coxph(
  Surv(survival,vital=="Dead")~
    surgery_bin+
    age_num+
    sex+
    race+
    combined_stage+
    histology,
  data=lung2
)

summary(cox1)
#//

library(MatchIt)

lung2 <- readRDS("lung2.rds")

set.seed(123)

lung2_small <- lung2[
  sample(nrow(lung2),50000),
]

psm <- matchit(
  surgery_bin~
    age_num+
    sex+
    race+
    combined_stage,
  data=lung2_small,
  method="nearest",
  ratio=1
)

summary(psm)

#//

# =========================
# X2 : PSM + Cox + Table1 + KM Plot
# =========================

library(MatchIt)
library(survival)
library(tableone)

# -------------------------
# 1. PSM matched dataset
# -------------------------

matched_data <- match.data(psm)

# 확인
dim(matched_data)

# -------------------------
# 2. PSM 후 Cox
# -------------------------

cox_psm <- coxph(
  Surv(survival, vital == "Dead") ~ surgery_bin,
  data = matched_data
)

summary(cox_psm)

# -------------------------
# 3. PSM 후 Table 1
# -------------------------

tab_psm <- CreateTableOne(
  vars = c(
    "age_num",
    "sex",
    "race",
    "combined_stage"
  ),
  strata = "surgery_bin",
  data = matched_data
)

print(tab_psm, smd = TRUE)

# -------------------------
# 4. Kaplan-Meier Plot
# -------------------------

fit_psm <- survfit(
  Surv(survival, vital == "Dead") ~ surgery_bin,
  data = matched_data
)

plot(
  fit_psm,
  col = c("red", "blue"),
  xlab = "Months",
  ylab = "Overall Survival",
  lwd = 2
)

legend(
  "topright",
  legend = c("No surgery", "Surgery"),
  col = c("red", "blue"),
  lty = 1,
  lwd = 2
)

# -------------------------
# 5. Log-rank test
# -------------------------

survdiff(
  Surv(survival, vital == "Dead") ~ surgery_bin,
  data = matched_data
)



psm2 <- matchit(
  surgery_bin ~
    age_num +
    sex +
    race +
    combined_stage,
  data = lung2_small,
  method = "nearest",
  ratio = 1,
  caliper = 0.05
)

summary(psm2)



matched_data2 <- match.data(psm2)

cox_psm2 <- coxph(
  Surv(survival, vital == "Dead") ~ surgery_bin,
  data = matched_data2
)

summary(cox_psm2)




#//

result_table <- data.frame(
  Analysis = c(
    "Multivariable Cox",
    "PSM Cox"
  ),
  HR = c(
    0.481,
    0.407
  ),
  Lower95CI = c(
    0.477,
    0.393
  ),
  Upper95CI = c(
    0.485,
    0.422
  ),
  Pvalue = c(
    "<0.001",
    "<0.001"
  )
)

result_table






png(
  "KM_curve_X2.png",
  width = 1200,
  height = 900,
  res = 150
)

plot(
  fit,
  col = c("red","blue"),
  lwd = 2,
  xlab = "Months",
  ylab = "Overall Survival"
)

legend(
  "topright",
  legend = c("No surgery","Surgery"),
  col = c("red","blue"),
  lwd = 2,
  lty = 1
)

dev.off()





tab1_out <- print(
  tab1,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE
)

write.csv(
  as.data.frame(tab1_out),
  "Table1_BaselineCharacteristics.csv"
)


result_table









# =========================
# Figure 1 : Improved KM Plot
# =========================

png(
  "Figure1_KM_Survival.png",
  width = 1400,
  height = 1000,
  res = 200,
  bg = "white"
)

plot(
  fit_psm,
  col = c("red", "blue"),
  lwd = 3,
  xlab = "Months",
  ylab = "Overall Survival",
  main = "Kaplan–Meier Overall Survival Curves",
  cex.main = 1.4,
  cex.lab = 1.3,
  cex.axis = 1.1,
  bty = "l"
)

legend(
  "topright",
  legend = c("No surgery", "Surgery"),
  col = c("red", "blue"),
  lwd = 3,
  lty = 1,
  bty = "n",
  cex = 1.1
)

text(
  x = 150,
  y = 0.9,
  labels = "Log-rank p < 0.001",
  cex = 1.1
)

# Optional risk table 느낌 간단 표시
mtext(
  paste0(
    "Matched cohort: n = ",
    nrow(matched_data2)
  ),
  side = 1,
  line = 4,
  cex = 1
)

dev.off()






# =========================
# Clean Table 1
# =========================

library(tableone)

tab1_clean <- CreateTableOne(
  vars = c(
    "age_num",
    "sex",
    "race",
    "combined_stage"
  ),
  strata = "surgery_bin",
  data = matched_data2,
  factorVars = c(
    "sex",
    "race",
    "combined_stage"
  )
)

tab1_print <- print(
  tab1_clean,
  showAllLevels = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  printToggle = FALSE,
  smd = TRUE
)

tab1_df <- as.data.frame(tab1_print)

write.csv(
  tab1_df,
  "Table1_Clean.csv"
)

View(tab1_df)



# =========================
# Clean Table 2
# =========================

table2_clean <- data.frame(
  Analysis = c(
    "Multivariable Cox",
    "PSM Cox"
  ),
  
  `HR (95% CI)` = c(
    "0.481 (0.477–0.485)",
    "0.407 (0.393–0.422)"
  ),
  
  `P-value` = c(
    "<0.001",
    "<0.001"
  )
)

write.csv(
  table2_clean,
  "Table2_Clean.csv",
  row.names = FALSE
)

View(table2_clean)










# =========================
# Stage Subgroup Analysis
# =========================

library(survival)

stage_levels <- unique(lung2$combined_stage)

stage_results <- data.frame(
  Stage = character(),
  N = numeric(),
  HR = numeric(),
  Lower95CI = numeric(),
  Upper95CI = numeric(),
  Pvalue = character(),
  stringsAsFactors = FALSE
)

for (stg in stage_levels) {
  
  temp <- subset(lung2, combined_stage == stg)
  
  if (length(unique(temp$surgery_bin)) == 2 && nrow(temp) > 100) {
    
    model <- coxph(
      Surv(survival, vital == "Dead") ~
        surgery_bin +
        age_num +
        sex +
        race +
        histology,
      data = temp
    )
    
    sm <- summary(model)
    
    stage_results <- rbind(
      stage_results,
      data.frame(
        Stage = stg,
        N = nrow(temp),
        HR = round(sm$coefficients["surgery_bin", "exp(coef)"], 3),
        Lower95CI = round(sm$conf.int["surgery_bin", "lower .95"], 3),
        Upper95CI = round(sm$conf.int["surgery_bin", "upper .95"], 3),
        Pvalue = ifelse(
          sm$coefficients["surgery_bin", "Pr(>|z|)"] < 0.001,
          "<0.001",
          round(sm$coefficients["surgery_bin", "Pr(>|z|)"], 3)
        )
      )
    )
  }
}

stage_results

write.csv(
  stage_results,
  "Table3_StageSubgroupAnalysis.csv",
  row.names = FALSE
)

# =========================
# Forest Plot for Stage Subgroup
# ====png(
# =========================
# Figure 2 (Final Version)
# =========================
png(
  "Figure2_StageSubgroup_ForestPlot.png",
  width = 1800,
  height = 1200,
  res = 200,
  bg = "white"
)

par(
  mar = c(5, 20, 3, 4),
  xpd = TRUE
)

plot(
  stage_results$HR,
  seq_along(stage_results$Stage),
  xlim = c(0, 1.3),
  ylim = c(0.5, nrow(stage_results) + 0.5),
  pch = 19,
  xlab = "Hazard Ratio for Surgery",
  ylab = "",
  yaxt = "n",
  main = ""
)

arrows(
  stage_results$Lower95CI,
  seq_along(stage_results$Stage),
  stage_results$Upper95CI,
  seq_along(stage_results$Stage),
  angle = 90,
  code = 3,
  length = 0.05
)

abline(v = 1, lty = 2)

axis(
  2,
  at = seq_along(stage_results$Stage),
  labels = stage_results$Stage,
  las = 1,
  cex.axis = 0.8
)

dev.off()






# =========================
# Age + Histology Subgroup Analysis
# =========================

library(survival)

# -------------------------
# 1. Age subgroup 만들기
# -------------------------

lung2$age_group <- cut(
  lung2$age_num,
  breaks = c(-Inf, 64, 79, Inf),
  labels = c("<65", "65-79", ">=80")
)

# -------------------------
# 2. Histology subgroup 단순화
# -------------------------

lung2$histology_group <- ifelse(
  grepl("8140-8389", lung2$histology),
  "Adenocarcinoma",
  ifelse(
    grepl("8050-8089", lung2$histology),
    "Squamous cell carcinoma",
    ifelse(
      grepl("8010-8049", lung2$histology),
      "Epithelial neoplasms, NOS",
      "Other"
    )
  )
)

# -------------------------
# 3. Subgroup Cox 함수
# -------------------------

run_subgroup_cox <- function(data, subgroup_var, subgroup_name) {
  
  levels_list <- unique(data[[subgroup_var]])
  
  results <- data.frame(
    SubgroupType = character(),
    Subgroup = character(),
    N = numeric(),
    HR = numeric(),
    Lower95CI = numeric(),
    Upper95CI = numeric(),
    Pvalue = character(),
    stringsAsFactors = FALSE
  )
  
  for (lv in levels_list) {
    
    temp <- subset(data, data[[subgroup_var]] == lv)
    
    if (length(unique(temp$surgery_bin)) == 2 && nrow(temp) > 100) {
      
      model <- coxph(
        Surv(survival, vital == "Dead") ~
          surgery_bin +
          age_num +
          sex +
          race +
          combined_stage,
        data = temp
      )
      
      sm <- summary(model)
      
      results <- rbind(
        results,
        data.frame(
          SubgroupType = subgroup_name,
          Subgroup = as.character(lv),
          N = nrow(temp),
          HR = round(sm$coefficients["surgery_bin", "exp(coef)"], 3),
          Lower95CI = round(sm$conf.int["surgery_bin", "lower .95"], 3),
          Upper95CI = round(sm$conf.int["surgery_bin", "upper .95"], 3),
          Pvalue = ifelse(
            sm$coefficients["surgery_bin", "Pr(>|z|)"] < 0.001,
            "<0.001",
            round(sm$coefficients["surgery_bin", "Pr(>|z|)"], 3)
          )
        )
      )
    }
  }
  
  return(results)
}

# -------------------------
# 4. Age subgroup Cox
# -------------------------

age_results <- run_subgroup_cox(
  data = lung2,
  subgroup_var = "age_group",
  subgroup_name = "Age group"
)

age_results

# -------------------------
# 5. Histology subgroup Cox
# -------------------------

histology_results <- run_subgroup_cox(
  data = lung2,
  subgroup_var = "histology_group",
  subgroup_name = "Histology group"
)

histology_results

# -------------------------
# 6. Table 4 생성
# -------------------------

subgroup_results <- rbind(
  age_results,
  histology_results
)

subgroup_results

write.csv(
  subgroup_results,
  "Table4_Age_Histology_SubgroupAnalysis.csv",
  row.names = FALSE
)

# -------------------------
# 7. Forest Plot 생성
# -------------------------
png(
  "Figure3_Age_Histology_Subgroup_ForestPlot.png",
  width = 1800,
  height = 1200,
  res = 200,
  bg = "white"
)

par(
  mar = c(5, 22, 3, 4),
  xpd = TRUE
)

plot(
  subgroup_results$HR,
  seq_along(subgroup_results$Label),
  xlim = c(0, 0.8),
  ylim = c(0.5, nrow(subgroup_results) + 0.5),
  pch = 19,
  xlab = "Hazard Ratio for Surgery",
  ylab = "",
  yaxt = "n",
  main = ""
)

arrows(
  subgroup_results$Lower95CI,
  seq_along(subgroup_results$Label),
  subgroup_results$Upper95CI,
  seq_along(subgroup_results$Label),
  angle = 90,
  code = 3,
  length = 0.05
)

abline(v = 1, lty = 2)

axis(
  2,
  at = seq_along(subgroup_results$Label),
  labels = subgroup_results$Label,
  las = 1,
  cex.axis = 0.8
)

dev.off()





range(lung2$year)
min(lung2$year)
max(lung2$year)
nrow(lung2)


table(lung2$year)[1:5]
tail(table(lung2$year))