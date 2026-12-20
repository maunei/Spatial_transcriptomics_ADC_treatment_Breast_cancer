# Codex | 2026-12-20 08:44 Montréal | Retrieve the published-input pathway network
stopifnot(packageVersion("decoupleR")=="2.10.0")
f <- file.path(Sys.getenv("INPUT_DIR"),"progeny.csv")
stopifnot(!file.exists(f))
weights <- decoupleR::get_progeny(organism="human",top=500)
stopifnot(nrow(weights)==7000,!anyDuplicated(weights[c("source","target")]),all(table(weights$source)==500))
write.csv(weights,f,row.names=FALSE)
cat("Network retrieved. Check its fingerprint before use.\n")
