# config.R —— 所有可调参数集中于此
PROJECT_DIR <- Sys.getenv("SC_PROJECT_DIR", "<PROJECT_DIR>")
DATA_DIR    <- file.path(PROJECT_DIR, "data")

qc_params <- list(
  min_features = 200,
  max_features = 2500,
  max_mt       = 5
)
dims_use    <- 1:30
resolution  <- 3
chunk_size  <- 20000

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")