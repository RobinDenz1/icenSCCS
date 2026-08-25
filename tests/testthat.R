library(data.table)
library(icenSCCS)
library(testthat)
library(ggplot2)
library(cowplot)
library(simDAG)

data.table::setDTthreads(1)

test_check("icenSCCS")
