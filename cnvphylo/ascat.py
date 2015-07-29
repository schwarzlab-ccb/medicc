# ASCAT version 2.3, 15/07/2014
# author: Peter Van Loo
# PCF and ASPCF: Gro Nilsen
# GC correction: Jiqiu Cheng
# Python port: Roland F Schwarz (rfs32@cam.ac.uk)

from . import CnvPhyloError
import numpy as np

class ASCAT(object):
    def __init__(self, data):
        self.data = data

    def predict_germline_genotypes(self, platform = "AffySNP6"):
        if platform=="Custom10k":
            maxHomozygous = 0.05
            proportionHetero = 0.59
            proportionHomo = 0.38
            proportionOpen = 0.02
            segmentLength = 20
        elif platform=="Illumina109k":
            maxHomozygous = 0.05
            proportionHetero = 0.35
            proportionHomo = 0.60
            proportionOpen = 0.02
            segmentLength = 20
        elif platform=="IlluminaCytoSNP":
            maxHomozygous = 0.05
            proportionHetero = 0.28
            proportionHomo = 0.62
            proportionOpen = 0.03
            segmentLength = 100
        elif platform=="Illumina610k":
            maxHomozygous = 0.05
            proportionHetero = 0.295
            proportionHomo = 0.67
            proportionOpen = 0.015
            segmentLength = 30
        elif platform=="Illumina660k":
            maxHomozygous = 0.05
            proportionHetero = 0.295
            proportionHomo = 0.67
            proportionOpen = 0.015
            segmentLength = 30
        elif platform=="Illumina700k":
            maxHomozygous = 0.05
            proportionHetero = 0.295
            proportionHomo = 0.67
            proportionOpen = 0.015
            segmentLength = 30
        elif platform=="Illumina1M":
            maxHomozygous = 0.05
            proportionHetero = 0.22
            proportionHomo = 0.74
            proportionOpen = 0.02
            segmentLength = 100
            #previousvalues:
            #proportionHetero = 0.24
            #proportionOpen = 0.01
            #segmentLength = 60
        elif platform=="Illumina2.5M":
            maxHomozygous = 0.05
            proportionHetero = 0.21
            proportionHomo = 0.745
            proportionOpen = 0.03
            segmentLength = 100
        elif platform=="IlluminaOmni5":
            maxHomozygous = 0.05
            proportionHetero = 0.13
            proportionHomo = 0.855
            proportionOpen = 0.01
            segmentLength = 100
        elif platform=="Affy10k":
            maxHomozygous = 0.04
            proportionHetero = 0.355
            proportionHomo = 0.605
            proportionOpen = 0.025
            segmentLength = 20
        elif platform=="Affy100k":
            maxHomozygous = 0.05
            proportionHetero = 0.27
            proportionHomo = 0.62
            proportionOpen = 0.09
            segmentLength = 30
        elif platform=="Affy250k_sty":
            maxHomozygous = 0.05
            proportionHetero = 0.26
            proportionHomo = 0.66
            proportionOpen = 0.05
            segmentLength = 50
        elif platform=="Affy250k_nsp":
            maxHomozygous = 0.05
            proportionHetero = 0.26
            proportionHomo = 0.66
            proportionOpen = 0.05
            segmentLength = 50
        elif platform=="AffySNP6":
            maxHomozygous = 0.05
            proportionHetero = 0.25
            proportionHomo = 0.67
            proportionOpen = 0.04
            segmentLength = 100
        elif platform=="AffyOncoScan":
            maxHomozygous = 0.05
            proportionHetero = 0.24
            proportionHomo = 0.69
            proportionOpen = 0.04
            segmentLength = 30
        elif platform=="AffyCytoScanHD":
            maxHomozygous = 0.05
            proportionHetero = 0.26
            proportionHomo = 0.69
            proportionOpen = 0.03
            segmentLength = 30
        else:
            raise ASCATError("Error: platform unknown")


        failedarrays = []

        nprobes, nsamples = self.data.logR.shape
        Homozygous = np.zeros((nprobes, nsamples), dtype="float")


        for i in range(nsamples):
            is_snpprobe = ~self.data.probe_loc["cnprobe"].values
            Tumor_BAF_noNA = self.data.BAF[is_snpprobe, i]
            Tumor_LogR_noNA = self.data.logR[is_snpprobe, i]
            snpidx = np.flatnonzero(is_snpprobe)

            tbsam = Tumor_BAF_noNA

            # sample, mirrored
            bsm = tbsam
            bsm[bsm>=0.5] = 1-tbsam[bsm>=0.5]

            homoLimit = np.max(np.sort(bsm)[np.round(len(bsm)*proportionHomo)], maxHomozygous)

            if homoLimit>0.25:
                failedarrays = failedarrays.append(i)
        

            Hom = bsm<homoLimit
            Undec = np.zeros(len(Hom), dtype="bool")
            Undec[bsm>=homoLimit] = True
  
            Hetero = np.sum(~Hom)
            Homo = np.sum(Hom)
            Undecided = np.sum(Undec)

            extraHetero = np.round(np.min(proportionHetero * len(Tumor_BAF_noNA) - Hetero, Undecided - proportionOpen * len(Tumor_BAF_noNA)))

            if extraHetero>0:
                pass



class ASCATError(CnvPhyloError):
    def __init__(self, message):
        super(ASCATError, self).__init__(message)
