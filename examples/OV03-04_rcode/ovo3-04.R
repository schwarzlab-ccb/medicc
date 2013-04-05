library(MEDICCquant)

## read pairwise distance matrix
D = medicc.read.distance.matrix("../OV03-04_result_nc/pairwise_summed.dist")
rownames(D) = substring(rownames(D),9)

medicc.test.for.molecular.clock(D)

medicc.test.for.star.topology(D)

medicc.clonal.expansion(D)$ce.index

resampled = medicc.resample.distance.matrices(D, 100)
resampled[[1]]

medicc.write.distance.matrix(resampled, filename="../OV03-04_result_nc/pairwise_summed_resampled.dist")