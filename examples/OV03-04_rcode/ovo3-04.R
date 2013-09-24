library(MEDICCquant)
library(spatstat)

## read pairwise distance matrix
D = medicc.read.distance.matrix("../OV03-04_result/pairwise_summed.dist")
rownames(D) = substring(rownames(D),9)

## test for clock
medicc.test.for.molecular.clock(D)

## test for star topology
medicc.test.for.star.topology(D)

## determine clonal expansion index
CE=medicc.clonal.expansion(D)
CE$ce.index
## plot local sample structure
pdf(file="./ce.pdf", width=6, height=6, useDingbats=FALSE)
plot(CE$PPP)
text(CE$PPP, labels=rownames(D)[-grep("diploid", rownames(D))], pos=4, cex=0.7)
dev.off()

## resample distance matrices for confidence values
resampled = medicc.resample.distance.matrices(D, 100)
resampled[[1]]
medicc.write.distance.matrix(resampled, filename="../OV03-04_result_nc/pairwise_summed_resampled.dist")


