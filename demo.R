source("SunClock_script.R")

betas <- read.csv("demo_methylation.csv", row.names = 1, check.names = FALSE)
scores <- predict_epigenetic_age(t(betas))
print(scores, row.names = FALSE, digits = 7)
