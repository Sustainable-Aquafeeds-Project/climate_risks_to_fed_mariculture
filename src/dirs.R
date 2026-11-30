library(tidyverse)
library(here)

bigdata_path <- if (str_detect(here(), "mnt/rdsi")) {"/mnt/rdsi/raw_data"} else {"D:/raw_data"}

data_path <- here("data")
rawdata_path <- here("data", "raw_data")
prepdata_path <- here("data", "prepped_data")
outs_path <- here("outputs")
