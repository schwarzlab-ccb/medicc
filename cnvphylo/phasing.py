from __future__ import division
import numpy as np
import scipy as sp
import scipy.stats
import scipy.interpolate
# import pylab as P
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as P
import matplotlib.gridspec as gridspec
import pandas as pd
import sklearn as skl
import sklearn.mixture
import collections

from cnvphylo import *
from abc import *
import logging
import os.path
#### Additions TBKW:
#import pylab as plt
import scipy.stats as stats

from . import CnvPhyloError




NUMERICS = ['int16', 'int32', 'int64', 'float16', 'float32', 'float64']


#These RMS are to be used in the generation of the distributions to which SNPs are assigned based on their respective read depths
#These are calculated  by taking all the SNPs which are heterozygous in 2 to 40 patients from a TRACERx SNP panel based off 79 patients
#Development of this is on hold for now and all depths are assigned the same sigma that was originally used.
DEFAULT_DEPTHS = [50,
100,
150,
200,
250,
300,
350,
400,
450,
500,
550,
600,
650,
700,
750,
800,
850,
900,
950,
1000,
1050,
1100,
1150,
1200,
1250,
1300,
1350,
1400,
1450,
1500,
1550,
1600,
1650,
1700,
1750,
1800,
1850,
1900,
1950,
2000]
0.07280109889280519
# DEFAULT_DEPTH_SIGMAS = [0.0692472965000474,
# 0.0597738062530356,
# 0.0520129884192388,
# 0.0472016548731422,
# 0.0438992902577849,
# 0.0416808286230801,
# 0.0403424630169808,
# 0.0399560024410664,
# 0.0392822792202073,
# 0.0391832264257827,
# 0.0397008435055547,
# 0.0402867446087299,
# 0.0412013800994799,
# 0.042820390118457,
# 0.043937715402525,
# 0.0465482672316807,
# 0.0454240129863245,
# 0.0502546179200728,
# 0.0508808278381895,
# 0.0558064999764193,
# 0.0573417646866814,
# 0.0586675363717767,
# 0.0635651426155275,
# 0.0669413891895826,
# 0.0669656395598051,
# 0.068748160317994,
# 0.0728460587609138,
# 0.0781361584575692,
# 0.082883314581793,
# 0.0779380710814381,
# 0.0804521788377306,
# 0.0896100787820618,
# 0.10318564244315,
# 0.0993508499438181,
# 0.103084154413614,
# 0.101171875315503,
# 0.104780470148059,
# 0.110269009215835,
# 0.106378226457342,
# 0.109449816203836]
DEFAULT_DEPTH_SIGMAS = [0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519,
0.07280109889280519]
TEST = False
LOGR_TRACK = False
BAF_TRACK = False
LLR_TRACK = False



SNPData = collections.namedtuple("SNPData", ["logR", "BAF", "segments",  "probe_loc", "chrs", "orig_segments", "detrimental_gl_snps", "sample_names"])
SeqSNPData = collections.namedtuple("SeqSNPData", ["logR","tot", "var", "BAF", "segments",  "probe_loc", "chrs", "orig_segments","depth_sigmas", "detrimental_gl_snps", "sample_names"])
BAFPhasingResult = collections.namedtuple("BAFPhasingResult", ["bafstate", "llratio", "joint_segments", "joint_major", "joint_minor", "reference", "pvals", "ubiq_loh_detrimental_snps"])
class SNPDataReader(object):
    """Reads the data for the BAF Phasing algorithm"""
    def __init__(self, baf_file, segment_file = None, delimiter=",", usingSequencingData = False,  depth_sigmas_file = None, germline_deleterious = False, orig_segments = None):
        if not os.path.exists(baf_file):
            raise PhasingError("BAF file does not exist!")

        if segment_file is not None and not os.path.exists(segment_file):
            raise PhasingError("Segment file does not exist!")

        self.baf_file = baf_file
        self.segment_file = segment_file
        self.delimiter = delimiter
        self.usingSequencingData = usingSequencingData
        self.depth_sigmas_file = depth_sigmas_file
        self.germline_deleterious = germline_deleterious
        self.orig_segments = orig_segments

        if(self.usingSequencingData):
            if depth_sigmas_file is None:
                pass
                #logging.info("Using default depth sigmas for read depths")
            elif depth_sigmas_file is not None and not os.path.exists(depth_sigmas_file):
                raise PhasingError("Depth sigmas file does not exist!")



    #Pass the information of whether sequencing data
    def read(self):
        """Reads the data"""
        print("Reading data")
        ## read BAF data

        data = pd.read_csv(self.baf_file, delimiter=self.delimiter, index_col=0)
        data.rename(columns = dict(zip(data.columns[0:2], ["chr","position"])), inplace = True) ## rename just in case
        data.sort_values(by=["chr","position"], inplace = True)

        data.drop_duplicates(subset=["chr","position"], inplace = True) ## some probes appear twice
        if not data.dtypes[0] in NUMERICS:
            raise PhasingError("Chromosome names must be continuous integers")
        ## split into probe locations and actual data
        probe_locations = data[["chr","position"]]
        probe_locations.is_copy = False ## disable warning
        probe_locations["idx"] = range(probe_locations.shape[0])
        data.drop(["chr","position"], axis=1, inplace = True)
        ## determine number of chromosomes
        chrs = probe_locations["chr"].unique()
        nchr = len(chrs)

        if self.germline_deleterious:
            print("germline_deleterious!")
            detrimental_gl_snps = data[["Scaled_CADD_score"]]
            detrimental_gl_snps.is_copy = False
            data.drop(["Scaled_CADD_score"], axis=1, inplace = True)
        else:
            print("non germline_deleterious")
            detrimental_gl_snps = None
        #Drop the germline snps column regardless of whether the germline deleterious snp flag was passed
        data.drop(["ref"], axis=1, inplace = True)
        data.drop(["alt"], axis=1, inplace = True)

        #data.drop(["Scaled_CADD_score"], axis=1, inplace = True)

        if self.usingSequencingData:
            print("usingSequencingData")
            #raw_input(data)
            nsamples = data.shape[1] / 4 #OJO integer division, do % 4 == 0
            if not nsamples % 1 == 0:
                print("Wrong number of columns in BAF file")
                raise PhasingError("Wrong number of columns in BAF file")
            else:
                nsamples = int(nsamples) #OJO why casting as an int?

            logridx = np.arange(0, 4*nsamples, 4, dtype=int) #OJO may have too many, check
            totidx =  np.arange(1, 4*nsamples, 4, dtype=int)
            varidx = np.arange(2, 4*nsamples, 4, dtype=int)
            bafidx = np.arange(3, 4*nsamples, 4, dtype=int)
            logR_data = data.iloc[:, logridx].values
            tot_data = data.iloc[:, totidx].values
            var_data =  data.iloc[:, varidx].values
            BAF_data = data.iloc[:, bafidx].values
            #Create the depth sigmas information
            if self.depth_sigmas_file is not None:
                depth_sigmas_data = pd.read_csv(self.depth_sigmas_file, delimiter=self.delimiter, index_col=False)
                depth_sigmas = zip(depth_sigmas_data[["upper_limit"]].values.flatten(), depth_sigmas_data[["sigma"]].values.flatten())
            else:
                depth_sigmas = zip(DEFAULT_DEPTHS, DEFAULT_DEPTH_SIGMAS)

            ###Now add final tuple to list of tuples which has inf as upper limit to cover all cases.
            last_tuple = depth_sigmas.pop((len(depth_sigmas) - 1))
            last_last_tuple = (float("inf"), last_tuple[1])
            depth_sigmas.append(last_tuple)
            depth_sigmas.append(last_last_tuple)
            sample_names = map(str, range(nsamples))


        else:
            ## determine nsamples
            nsamples = data.shape[1] / 2
            print("Not usingSequencingData")
            if not nsamples % 1 == 0:
                print("Wrong number of columns in BAF file")
                raise PhasingError("Wrong number of columns in BAF file")
            else:
                nsamples = int(nsamples)

            ## separate BAF and logR data
            logridx = np.arange(0, 2*nsamples, 2, dtype=int)
            bafidx = np.arange(1, 2*nsamples, 2, dtype=int)

            logR_data = data.iloc[:, logridx].values
            BAF_data = data.iloc[:, bafidx].values
            uniq_cols = data.iloc[:, logridx].columns.values
            sample_names = [col.replace('_LogR', '') for col in uniq_cols]


        ## annotate CN probes
        cnprobes = (BAF_data[:,0] > 1) | (np.isnan(BAF_data[:,0])) ## cnprobes have BAF
        probe_locations["cnprobe"] = cnprobes
        if cnprobes.sum() == 0:#OJO should be any? doesn't really matter, so won't raise an error here
            print("No copy-number probes found!")
            #raise PhasingError("No copy-number probes found!")
        elif cnprobes.sum()==len(cnprobes):
            print("No SNP probes found!")
            raise PhasingError("No SNP probes found!")
        print("Finished reading in SNP data")
	print("Summary:")
	print("Copy-number probes = %d" % cnprobes.sum())
	print("SNP probes = %d" % (len(cnprobes) - cnprobes.sum()))

        ## read segments
        segments = None
        if not self.segment_file is None:

            segments = pd.read_csv(self.segment_file, delimiter=self.delimiter)
            print("read seg file")
            segments.index = [str(i) for i in segments.index]
            segments.columns = ["sample", "chr", "startpos", "endpos", "nmajor", "nminor"] ## rename just in case
            ## make sure major is really major and minor is minor
            maj = np.maximum(segments["nmajor"], segments["nminor"])
            min = np.minimum(segments["nmajor"], segments["nminor"])
            segments["nmajor"] = maj
            segments["nminor"] = min
            sample_ids = pd.unique(segments["sample"])
            #raw_input(sample_ids) #Will be lots of duplicated names as many segments per sample
            if not len(sample_ids) == nsamples:
                print("Different number of samples in BAF and segment files!")
                raise PhasingError("Different number of samples in BAF and segment files!")
            sample_dict = dict(zip(sample_ids, range(len(sample_ids))))
            segments["sample"] = segments["sample"].map(sample_dict) ## remove sample name and replace with id #OJO Pass this to plotter
            ## check for number of chromosomes in segments file
            seg_chrs = segments["chr"].unique()
            common_chrs = np.intersect1d(seg_chrs, chrs)
            if not all(np.in1d(chrs, common_chrs)):
                #logging.warn("Chromosomes not the same in segment file and data file, using common chromosomes only!")
                print("Chromosomes not the same in segment file and data file, using common chromosomes only!")
                chrs = common_chrs
                nchr = len(common_chrs)

            #Make original segments dataframe. Has to be 4 columns as uneven numbers of segments
            orig_segments = pd.read_csv(self.segment_file, delimiter=self.delimiter)
            orig_segments.drop('nMajor', axis=1, inplace=True)
            orig_segments.drop('nMinor', axis=1, inplace=True)
            orig_segments["sample"] = orig_segments["sample"].map(sample_dict) ## remove sample name and replace with id

            print("Finished reading in seg data")

        if self.usingSequencingData:
            return SeqSNPData(logR_data, tot_data, var_data, BAF_data, segments, probe_locations, chrs, orig_segments, depth_sigmas, detrimental_gl_snps, sample_names)
        else:
            return SNPData(logR_data, BAF_data, segments, probe_locations, chrs, orig_segments, detrimental_gl_snps, sample_names)


class BAFPhasing(object):
    """Phases CNs and creates FASTA file"""
    def __init__(self, data, usingSequencingData=False, germline_deleterious = False, output_dir = None, purity_file=None, delimiter="\t"):
        #if not isinstance(data, SNPData):
        #    raise PhasingError("data must be of type SNPData, is of type:" + str(type(data)))

        self.data = data
        self.usingSequencingData = usingSequencingData
        self.germline_deleterious = germline_deleterious
        self.output_dir = output_dir
        self.purity_file = purity_file
        self.delimiter = delimiter

    def phase(self):
        """public phasing method"""
        print("phasing data")
        ## annotate data
        joint_segments, joint_major, joint_minor = self.__join_segments()
        result = self.__phase(joint_segments, joint_major, joint_minor)
        return result

    def consensus_phase(self):
        """public consensus phasing method"""
        joint_segments, joint_major, joint_minor = self.__join_segments()
        self.__consensus_phase(joint_segments, joint_major, joint_minor, self.output_dir)

    def __consensus_phase(self):
        """private consensus phasing method"""
        pass

    def __join_segments(self, cutoff_quantile=0.05):

        def print_full(x):
            pd.set_option('display.max_rows', len(x))
            print(x)
            pd.reset_option('display.max_rows')

        """ creates the joint segments from the individual per-sample segments"""
        segments = self.data.segments

        genome2idx = self.data.probe_loc.set_index(["chr","position"])
        idx2genome = self.data.probe_loc.set_index(["idx"])
        nprobes, nsamples = self.data.BAF.shape

        start_query = list(zip(segments["chr"], segments["startpos"])) #OJO
        end_query = list(zip(segments["chr"], segments["endpos"])) #OJO
        seg_start = genome2idx.ix[start_query,"idx"].values #OJO
        seg_end = genome2idx.ix[end_query,"idx"].values #OJO

        segments["startidx"] = seg_start
        segments["endidx"] = seg_end

        ## joint segments
        joint_segments = segments[["chr","startpos","endpos","startidx", "endidx"]].drop_duplicates(subset=["chr","startpos"]).sort_values(by=["chr","startpos"])
        #print(joint_segments)

        # Force chr to int. Ugly hack. chr should be a string.
        last_chr_idx = self.data.probe_loc["chr"]==int(self.data.chrs[-1])
        last_probe_idx = self.data.probe_loc.loc[last_chr_idx,"idx"].max()

        ## find end indices and positions
        def __find_end_indices_and_positions():
            endidx = joint_segments.ix[range(1,joint_segments.shape[0]), "startidx"] - 1
            endidx = np.append(endidx, last_probe_idx)
            joint_segments["endidx"] = endidx
            joint_segments["endpos"] = idx2genome.loc[joint_segments["endidx"], "position"].values


        __find_end_indices_and_positions()

        ## remove very small segments #OJO DID CAUSE A BUG THAT RESULTED IN NEGATIVE SIZES FOR SOME SEGMENTS
        joint_seglen = joint_segments["endpos"] - joint_segments["startpos"] + 1
        seglen = segments["endpos"] - segments["startpos"] + 1
        cutoff = sp.stats.mstats.mquantiles(seglen, prob=cutoff_quantile)[0]
        joint_segments = joint_segments.ix[joint_seglen > cutoff,]
        joint_seglen = joint_seglen[joint_seglen > cutoff]
        njoint_segments = len(joint_seglen)
        #OJO V DANGEROUS, is it reused anywhere?
        #also don't change a variable without renaming it, see joint_segments

        ## find positions again
        #Finding these a second time caused a bug and has been commented out 20170626
        # __find_end_indices_and_positions()

        ## build cn states for joint segments
        joint_major = np.zeros((njoint_segments, nsamples), dtype=int)
        joint_minor = np.zeros((njoint_segments, nsamples), dtype=int)

        for samp in range(nsamples):
            S = segments.ix[segments["sample"]==samp,]
            for seg in range(njoint_segments):
                segfrom = joint_segments.ix[seg, "startidx"]
                segto = joint_segments.ix[seg, "endidx"]
                intersect_from = np.maximum(S["startidx"], segfrom)
                intersect_to = np.minimum(S["endidx"], segto)
                intersect_length = intersect_to - intersect_from
                #Error condition, should always be greater than zero..
                intersect_length[intersect_length<0] = 0
                if (intersect_length.sum() > 0):
                    intersect_avg_major = np.sum(S["nmajor"] * intersect_length) / intersect_length.sum()
                    intersect_avg_minor = np.sum(S["nminor"] * intersect_length) / intersect_length.sum()
                    joint_major[seg, samp] = int(np.round(intersect_avg_major))
                    joint_minor[seg, samp] = int(np.round(intersect_avg_minor))
                else:
                    #print("No overlapping segments (%d:%d)" % (segfrom, segto))
                    print(joint_segments.ix[seg,:])


        return (joint_segments, joint_major, joint_minor)


    def __phase(self, joint_segments, joint_major, joint_minor):
        """annotates the data with theoretical BAF frequencies and likelihoods"""
        nprobes, nsamples = self.data.BAF.shape
        probe_loc = self.data.probe_loc
        segments = joint_segments
        nsegments = segments.shape[0]
        seglen = segments["endidx"] - segments["startidx"] + 1
        segsize = segments["endpos"] - segments["startpos"]
        segsize = segsize.reset_index(drop=True)

        joint_total = joint_minor + joint_major
        cnprobes = probe_loc["cnprobe"].values
        snpindices = np.flatnonzero(~probe_loc["cnprobe"].values)

        if self.usingSequencingData:
            depth_sigmas = self.data.depth_sigmas

        ## public probe x sample annotations (one per probe and sample):
        bafmax = np.ones((nprobes, nsamples), dtype=int) * -1 ## ml state of the baf, defaults to -1
        bafposll = np.zeros((nprobes, nsamples), dtype=float) ## llh of being in state 3 (+)
        bafnegll = np.zeros((nprobes, nsamples), dtype=float) ## llh of being in state 1 (-)
        bafs_used= np.zeros((nprobes, nsamples), dtype=float)
        llratio = np.zeros((nprobes, nsamples), dtype=float)

        ## public segment x sample annotations (one per segment and sample):
        pvals = np.ones((nsegments, nsamples), dtype=float)

        ## public segment annotations (one per segment):
        reference = np.ones(nsegments, dtype=int) * -1 ## sample idx acting as reference
        #So here for each chromosome we need to set it according
        ref_segments = segments

        ref_segments['segsize'] = ref_segments['endpos'] - ref_segments['startpos']
        ref_segments['tot_probes'] = ref_segments['endidx'] - ref_segments['startidx']
        ref_segments = ref_segments.reset_index(drop=True)

        allelic_imbalance = (joint_major[:,] != joint_minor[:,]) ## informative
        ai_df = pd.DataFrame(allelic_imbalance)
        ai_df = pd.concat([ai_df,ref_segments], axis=1)
        #We want to group the data frame by chromosomes
        grouped_ai_df = ai_df.groupby(['chr'])
        #function to apply to new dataframe
        #Returns a list with the optimum sample for that chrom repeated as many times as there are rows for that chrom
        def __get_reg_w_largest_size_ai(ai_df, region_list):
            region_list_results = [0] * len(region_list)
            for x in region_list:
                region_list_results[x] = ai_df.loc[ai_df[region_list[x]], 'segsize'].sum()
            top_regions = np.argsort(np.array(region_list_results))[::-1]
            def __get_top_applicable_reg(ai_df_row, top_regions):
                print_flag = False
                if ai_df_row.loc['chr'] == 44:
                    print_flag=True
                for region in top_regions:
                    if ai_df_row.loc[region]:
                        return(region)
                return(-1)
            top_applicable_regs = ai_df.apply(__get_top_applicable_reg, axis = 1, top_regions=top_regions)
            return(top_applicable_regs)

        #Get a list containing all the regions to pass to applied function
        region_list = range(0, nsamples)
        #Get optimum sample for phasing by chromsome
        optimum_ai_reg_lists = grouped_ai_df.apply(__get_reg_w_largest_size_ai, region_list=region_list)
        ai_ref_by_chrom = optimum_ai_reg_lists.values
        ai_ref_by_chrom_nd_flattened = ai_ref_by_chrom.flatten()
        ai_ref_by_chrom_list = ai_ref_by_chrom.tolist()
        ai_ref_by_chrom_list_flat_nd_array = np.array(ai_ref_by_chrom_list, dtype=np.int64)
        ref_segments['top_ai_size_regs'] = ai_ref_by_chrom_list_flat_nd_array




        #Should never fail as the last tuple limit is inf...
        #Required to accept second argument of axis but this isn't used by the function
        def read_depth_to_sigma(depth, axis):
            """Takes depth and tuple list of depths and sigmas and returns appropriate sigma"""
            for depth_tuple in depth_sigmas:
                if depth < depth_tuple[0]:
                    return depth_tuple[1]
        vecfunc_read_depth_to_sigma = np.vectorize(read_depth_to_sigma)

        ###Here we would just reorder the samples by
        ###e.g. instead of 0,1,2 we would get 1,2,0 thus the reference will be set in order of purity.
        #####

        sample_list = range(nsamples)
        # if self.purity_file != None:
        #     raw_input("HERE")
        #     purities = pd.read_csv(self.purity_file, delimiter=self.delimiter, index_col=0)
        #     raw_input(purities['purity'].values)
        #     raw_input(np.argsort(purities['purity'].values))
        #     least_to_most = np.argsort(purities['purity'].values)
        #     most_to_least = least_to_most[::-1]
        #     raw_input(most_to_least)
        #     sample_list = most_to_least
        #     raw_input(purities)

        #print("PURITY")
        #raw_input(purities['purity'].values)
        #y = np.argsort(purities['purity'].values)
        #rev_y = y[::-1]
        #raw_input(rev_y)
        #print("PLOIDY")
        #raw_input(purities['ploidy'].values)
        #x = np.argsort(purities['ploidy'].values)
        #rev_x = x[::-1]
        #raw_input(rev_x)
        #print("CHOSEN")
        #raw_input(sample_list)
        chrom_segs = segments["chr"].values
        count = 1
        TARGET=3299
        for samp in sample_list:
            BAF_TOTAL=0
            balanced = (joint_major[:,samp] == joint_minor[:,samp]) ## informative
            #raw_input(samp)
            ## internal segment annotations (one per segment):
            loh = (joint_minor[:,samp]==0) ## LOH
            balanced[loh] = False ## for the 0-0 case

            # avoid divide by zero
            baftheo = np.zeros(loh.size)
            joint_zero = joint_total[:,samp] == 0
            baftheo[~joint_zero] = joint_major[~joint_zero,samp] /  joint_total[~joint_zero,samp] ## theoretical BAF
            balanced[joint_zero] = False

            #baftheo[loh] = np.NaN
            #raw_input(joint_major[:,samp])
            #raw_input(joint_minor[:,samp])
            for seg in range(nsegments):

                ## compute BAF log likelihood
                seg_start = segments.ix[seg,"startidx"]
                seg_end = segments.ix[seg, "endidx"]
                baf = self.data.BAF[seg_start:(seg_end+1), samp]

                if self.usingSequencingData:
                    tot = self.data.tot[seg_start:(seg_end+1), samp]
                    tot = tot.reshape(-1,1).repeat(5, axis=1)
                    sigmas = np.apply_over_axes(vecfunc_read_depth_to_sigma, tot, [0])

                baf = baf.reshape(-1,1).repeat(5, axis=1)


                mu = np.zeros((seglen[seg], 5))
                mu[:,0] = 0.0
                mu[:,1] = 1 - baftheo[seg] if ~balanced[seg] else np.NaN ## theoretical BAF
                mu[:,2] = 0.5 if balanced[seg] else np.NaN
                mu[:,3] = baftheo[seg] if ~balanced[seg] else np.NaN ## theoretical BAF
                mu[:,4] = 1.0

                if self.usingSequencingData:
                    #using different depths and different sigmas
                    bafll = self.__truncnormlogpdf(baf, mu, s=np.sqrt(0.0053), a=0, b=1)

                else:
                    #using same sigma for all snps
                    bafll = self.__truncnormlogpdf(baf, mu, s=np.sqrt(0.0053), a=0, b=1)

                cnmask = cnprobes[seg_start:(seg_end+1)]


                bafposll[seg_start:(seg_end + 1), samp] = bafll[:,3]
                bafnegll[seg_start:(seg_end + 1), samp] = bafll[:,1]

                bafs_used[seg_start:(seg_end + 1), samp] =baf[:,1]





                #print(bafll)

                ###TODAY
                maxstates = bafll
                #maxstates[np.where(np.isnan(maxstates))] = 1

                maxstates = np.nanargmax(bafll, 1)
                #uncommenting maxstates[np.where(np.isnan(maxstates))] = 1 for the Wilms run as we had the following error:
                # Traceback (most recent call last):
                #   File "/SAN/swantonlab/pancancer_multiregion/KIRC/KIRC_Turajlic/MSAI_detection/scripts/medicc/medicc/medicc_snpphase.py", line 212, in <module>
                #     retval = main()
                #   File "/SAN/swantonlab/pancancer_multiregion/KIRC/KIRC_Turajlic/MSAI_detection/scripts/medicc/medicc/medicc_snpphase.py", line 113, in main
                #     phasing_results = phaser.phase()
                #   File "/SAN/swantonlab/pancancer_multiregion/KIRC/KIRC_Turajlic/MSAI_detection/scripts/medicc/medicc/cnvphylo/phasing.py", line 377, in phase
                #     result = self.__phase(joint_segments, joint_major, joint_minor)
                #   File "/SAN/swantonlab/pancancer_multiregion/KIRC/KIRC_Turajlic/MSAI_detection/scripts/medicc/medicc/cnvphylo/phasing.py", line 750, in __phase
                #     maxstates = np.nanargmax(bafll, 1)
                #   File "/share/apps/genomics/tracerx-pipeline/lung/lib/python2.7/site-packages/numpy/lib/nanfunctions.py", line 444, in nanargmax
                #     raise ValueError("All-NaN slice encountered")
                # ValueError: All-NaN slice encountered


                #print(maxstates)
                bafmax[seg_start:(seg_end+1), samp] = maxstates


                # if possible use as reference
                # TBKW change which samples are reference based on the separation of their BAF bands, e.g. rough measure such as their variance...
                # if ~balanced[seg] & (reference[seg]==-1):
                #     seg_oqrs = []
                #     for sample in range(nsamples):
                #         baf = self.data.BAF[seg_start:(seg_end+1), sample]9
                #         q85, q15 = np.percentile(baf,[85 ,15])
                #         outer_quartile_range = q85 - q15
                #         seg_oqrs.append(outer_quartile_range)
                #     reference[seg] = np.argmax(seg_oqrs)
                # raw_input(count)
                # raw_input(balanced[seg])
                # raw_input(reference[seg])
                # raw_input(segments.iloc[seg])

                ####Another way to select the reference




                if ~balanced[seg] & (reference[seg]==-1):
                    #reference[seg] = samp
                    #So here we want to select the top most region from the relevant list that is
                    #imbalanced in this region...
                    #reference[seg] = ai_ref_by_chrom[seg]
                    reference[seg] = ai_ref_by_chrom_list_flat_nd_array[seg]

                count = count + 1

            pass
        pass


        onesforbalanced = balanced.astype(int)
        for i in range(24):
            chrom_inds = np.where(chrom_segs == i)


        bafmax[cnprobes,:] = -1

        bafposll[cnprobes,:] = np.NaN
        bafnegll[cnprobes,:] = np.NaN
        reference[reference==-1] = 0 ## default reference

        ## now phase
        for samp in range(nsamples):
            for seg in range(nsegments):
                #print(seg)
                seg_start = segments.ix[seg,"startidx"]
                seg_end = segments.ix[seg, "endidx"]
                ref = reference[seg]
                flipll = np.log(np.exp(bafposll[seg_start:(seg_end+1), samp] + bafnegll[seg_start:(seg_end+1), ref])\
                    + np.exp(bafposll[seg_start:(seg_end+1), ref] + bafnegll[seg_start:(seg_end+1), samp]))

                noflipll = np.log(np.exp(bafposll[seg_start:(seg_end+1), samp] + bafposll[seg_start:(seg_end+1), ref])\
                    + np.exp(bafnegll[seg_start:(seg_end+1), ref] + bafnegll[seg_start:(seg_end+1), samp]))

                llr = flipll - noflipll

                llratio[seg_start:(seg_end+1),samp] = llr
                testval = llr[~np.isnan(llr)]
                pvalue = 1
                if len(testval)>7: ## at least some probes usable
                    t, p = scipy.stats.ttest_1samp(testval, 0)
                    if t>0:
                        p=p/2
                    else:
                        p = 1-p
                    pass
                    if p<0.05:
                        tmp = joint_major[seg, samp]
                        joint_major[seg, samp] = joint_minor[seg, samp]
                        joint_minor[seg, samp] = tmp
                    pass # end if
                    pvals[seg, samp] = p
                pass # end if
            pass # end for
        pass # end for

        #Detrimental SNP Phasing:
        if self.germline_deleterious:
            #We want to know which ones are preserved in regions of LOH
            #TODO add in the option to determine whether this is performed
            #Create logical array of whether samples have loh
            loh_logical = (joint_minor[:,range(nsamples)]== 0)
            #Do all the segments demonstrate LOH
            ubiq_loh_results = np.all(loh_logical, axis=1, keepdims=True)
            #Get indices of segments which demonstrate ubiquitous loh
            ubiq_log_seg_ix = np.where(ubiq_loh_results.flatten())[0]
            #Select only these segments
            ubiq_loh_segs = segments.ix[ubiq_loh_results.flatten(),:]
            #Which SNPs are present in these segments, get their indices
            ubiq_loh_snp_indices = []
            #Which segment does each SNP correspond to?
            orig_seg_idx = []
            for x in range(len(ubiq_loh_segs.startidx.values)):
                ubiq_loh_snp_indices = ubiq_loh_snp_indices + range(ubiq_loh_segs.startidx.values[x], ubiq_loh_segs.endidx.values[x] + 1)
                num_snps_in_seg = len(range(ubiq_loh_segs.startidx.values[x], ubiq_loh_segs.endidx.values[x] + 1))
                orig_seg_references = [ubiq_log_seg_ix] * num_snps_in_seg
                orig_seg_idx = orig_seg_idx + orig_seg_references

            #Detrimental SNPs:
            detrimental_snp_idx = np.where(self.data.detrimental_gl_snps > 0)[0]
            #Need to determine snps which are in top band vs bottom band... ie which are preserved witth
            #Logical array indicating whether snps were more likely to belong one distribution or another
            snp_band_likelihood = bafposll > bafnegll
            snps_always_positive_bands = np.all(snp_band_likelihood, axis=1, keepdims=True)
            snps_always_positive_bands_idx = np.where(snps_always_positive_bands)[0]
            #####So now we need to combine these pieces of info:
            #SNPs which are in regions of ubiquitous LOH
            #Detrimental SNPS
            #SNPs which are always in the top band
            #SNPs in regions of ubiquitous LOH + detrimental
            det_loh_snps_idxs = list(set(detrimental_snp_idx).intersection(ubiq_loh_snp_indices))
            #LOH + detrimentalSNPs which are always in the top band
            det_loh_preserved_snps_idxs = list(set(det_loh_snps_idxs).intersection(snps_always_positive_bands_idx))
            ubiq_loh_detrimental_snps = self.data.detrimental_gl_snps.ix[det_loh_preserved_snps_idxs]
        else:
            ubiq_loh_detrimental_snps = None

        #glSNPBAFPhasingResult = collections.namedtuple("BAFPhasingResult", ["bafstate", "llratio", "joint_segments", "joint_major", "joint_minor", "reference", "pvals", "ubiq_loh_preserved_det_snps"])



        return BAFPhasingResult(bafmax, llratio, joint_segments, joint_major, joint_minor, reference, pvals, ubiq_loh_detrimental_snps)


    def __consensus_phase(self, joint_segments, joint_major, joint_minor, output_dir):
        """annotates the data with theoretical BAF frequencies and likelihoods"""
        nprobes, nsamples = self.data.BAF.shape
        output_dir = self.output_dir
        probe_loc = self.data.probe_loc
        segments = joint_segments
        nsegments = segments.shape[0]

        first_probe = segments.ix[0, "startidx"]

        last_probe = segments.ix[nsegments - 1, "endidx"]

        probe_loc = probe_loc.iloc[range(first_probe, last_probe +1 )]

        BAF_data = self.data.BAF[range(first_probe, last_probe +1 ), :]
        nprobes, nsamples = BAF_data.shape

        counter = 1
        consensus_segs = []
        probes_in_segments = []
        number_probes = 0
        for seg in range(nsegments):
            number_probes = number_probes + segments.ix[seg,"endidx"] - segments.ix[seg,"startidx"] + 1
            probes_in_seg = range(segments.ix[seg,"startidx"] , (segments.ix[seg,"endidx"] + 1) )
            probes_in_segments = probes_in_segments + probes_in_seg

        seg_entries =  [counter] * number_probes
        consensus_segs = consensus_segs + seg_entries
        counter +=1

        missing_probes = set(consensus_segs) - set(probes_in_segments)

        cnprobes = probe_loc["cnprobe"].values
        snpindices = np.flatnonzero(~probe_loc["cnprobe"].values)

        can_phase = np.zeros(nsegments, dtype=int)
        all_genome_zvals = np.zeros(shape=nprobes, dtype=int)
        for samp in range(nsamples):
            loh = (joint_minor[:,samp]==0) ## LOH
            balanced = (joint_major[:,samp] == joint_minor[:,samp]) ## informative
            balanced[loh] = False ## for the 0-0 case


            allelic_imbalance = np.invert(balanced)
            can_phase = np.logical_or(can_phase, allelic_imbalance)
        seg_counter = 0
        for seg in range(nsegments):
            seg_start = segments.ix[seg,"startidx"]
            seg_end = segments.ix[seg, "endidx"]
            seg_indices = range(seg_start, (seg_end + 1))
            if(can_phase[seg_counter]):
                seg_subset_indices=range(0, len(seg_indices))
                seg_prob_locs = self.data.probe_loc.iloc[seg_indices]
                seg_bafs = BAF_data[seg_start:(seg_end+1),:]

                #Get indices of non copy number probes
                seg_snpindices = np.where(seg_bafs != 2)
                only_seg_bafs = seg_bafs[seg_snpindices[0], seg_snpindices[1]]

                #Create z values, probability of upper, probability of lower for each snp
                zvals = np.zeros(shape=((seg_end + 1) - seg_start), dtype=float)
                prob_upper = np.zeros((((seg_end + 1) - seg_start),  nsamples), dtype=float)
                prob_lower = np.zeros((((seg_end + 1) - seg_start),  nsamples), dtype=float)
                prob_upper_sum = np.zeros(shape=((seg_end + 1) - seg_start), dtype=float)
                prob_lower_sum = np.zeros(shape=((seg_end + 1) - seg_start), dtype=float)
                #Create data structure holding variances and epsilons
                seg_variances = np.zeros(shape=nsamples, dtype=float)
                seg_epsilons = np.zeros(shape=nsamples, dtype=float)

                #Work out variances for each segment
                for x in range(0, nsamples):
                    sample_seg_snpindices = np.unique(seg_snpindices[0])
                    sample_bafs = seg_bafs[sample_seg_snpindices , ([x] * len(sample_seg_snpindices))]
                    sample_variance = np.var(sample_bafs)
                    seg_variances[x] = sample_variance

                #choose an phasing based on that segment with highest variance, and as uncorrected boundary of 0.45
                BOUNDARY = 0.46
                highest_var_samp = np.argmax(seg_variances)
                #We know just by index of the first ones
                sample_seg_snpindices = np.unique(seg_snpindices[0])
                reference_baf = seg_bafs[seg_subset_indices, [highest_var_samp] * len(seg_subset_indices)]
                reference_baf[np.logical_and(reference_baf >= BOUNDARY,  reference_baf < 2)] = 1
                reference_baf[np.logical_and(reference_baf < BOUNDARY, reference_baf < 2)] = -1
                zvals = reference_baf

                #calculate epsilons...
                for x in range(0, nsamples):
                    sample_seg_snpindices = np.unique(seg_snpindices[0])
                    sample_baf = seg_bafs[sample_seg_snpindices, [x] * len(sample_seg_snpindices)]
                    sample_zs = zvals[sample_seg_snpindices]
                    sample_baf =  sample_baf - BOUNDARY
                    #We need the baf values for this sample
                    sample_baf = sample_baf * sample_zs
                    #Now epsilon, subtract bounadary from each one and take the absolute valu
                    seg_epsilons[x] = np.mean(sample_baf)

                #Assign by probabilities.... 3 times chose
                for i in range(0, 3):
                    ####So now we have all we need to get phasing....
                    #Calculate likelihoods of belonging to + or - chromosome based on epsilons over all samples...
                    #zvals[seg_subset_indices , ([x] * len(seg_subset_indices))] = reference_baf
                    for x in range(0, nsamples):
                        sample_baf = seg_bafs[sample_seg_snpindices, [x] * len(sample_seg_snpindices)]
                        prob_upper[sample_seg_snpindices, [x] * len(sample_seg_snpindices)] = self.__truncnormlogpdf(sample_baf, (BOUNDARY + seg_epsilons[x]), s=np.sqrt(0.0053), a=0, b=1)
                        prob_upper_sum[sample_seg_snpindices] = prob_upper_sum[sample_seg_snpindices] + self.__truncnormlogpdf(sample_baf, (BOUNDARY + seg_epsilons[x]), s=np.sqrt(0.0053), a=0, b=1)
                        prob_lower[sample_seg_snpindices, [x] * len(sample_seg_snpindices)] = self.__truncnormlogpdf(sample_baf, (BOUNDARY - seg_epsilons[x]), s=np.sqrt(0.0053), a=0, b=1)
                        prob_lower_sum[sample_seg_snpindices] = prob_lower_sum[sample_seg_snpindices] + self.__truncnormlogpdf(sample_baf, (BOUNDARY - seg_epsilons[x]), s=np.sqrt(0.0053), a=0, b=1)

                    #Now sum these into one column
                    #Reassign zs based on this
                    #Whichever is greater
                    old_vals = zvals

                    zvals[np.where(prob_lower_sum > prob_upper_sum)] = -1
                    zvals[np.where(prob_lower_sum < prob_upper_sum)] = 1

                    for x in range(0, nsamples):
                        sample_seg_snpindices = np.unique(seg_snpindices[0])
                        sample_baf = seg_bafs[sample_seg_snpindices, [x] * len(sample_seg_snpindices)]
                        sample_zs = zvals[sample_seg_snpindices]
                        sample_baf =  sample_baf - BOUNDARY
                        #We need the baf values for this sample
                        sample_baf = sample_baf * sample_zs
                        #Now epsilon, subtract bounadary from each one and take the absolute valu
                        seg_epsilons[x] =  np.mean(sample_baf)
                all_genome_zvals[seg_indices] = zvals
                #Out of for loop
                seg_counter += 1
            else:
                # seg_bafs = self.data.BAF[seg_start:(seg_end+1),:]
                # seg_bafs[seg_bafs != 2] = 0
                all_genome_zvals[seg_indices] = 0
                seg_counter += 1

        probe_loc["consensus_seg"] = consensus_segs

        probe_loc["zvals"] = all_genome_zvals
        #probe_loc.to_csv(output_dir + "/snps_with_phasing.txt", sep='\t')
        tx_patient = os.path.basename(output_dir)
        probe_loc.to_csv(output_dir + "/" +"consensus_phasing/" + tx_patient + "_consensus_phased_snps.txt", sep='\t')






    def __truncnormlogpdf(self, x, mu, s, a, b):
        """truncated normal log pdf"""
        alpha = ( a - mu ) / s
        beta = ( b - mu ) / s
        xi = ( x - mu ) / s

        alpha_cdf = sp.stats.norm.cdf(alpha, 0, 1)
        beta_cdf = sp.stats.norm.cdf(beta, 0, 1)
        xi_lpdf = sp.stats.norm.logpdf(xi, 0, 1)

        p = xi_lpdf - np.log( beta_cdf - alpha_cdf ) - np.log(s);

        return p

class BAFPhasingPlot(object):
    CSCHEME_PAIRED = np.array([
        [166, 206, 227],#A6CEE3
        [31,120,180],#1F78B4
        [178,223,138],
        [51,160,44],
        [251,154,153],#FB9A99
        [227,26,28],
        [253,191,111],
        [255,127,0]]) / 255

    CSCHEME_SET1 = np.array([
        [228, 26, 28],
        [55,126,184],
        [77,175,74],
        [152,78,163],#984EA3
        [255,127,0],#E31A1C
        [255,255,51],
        [166,86,40],
        [247,129,191]]) / 255

    CSCHEME_BLGROR = np.array([
        [231, 111, 36],
        [202, 194, 199],
        [73, 84, 104]]) / 255

    CSCHEME_NEW = np.array([
        [250, 199, 11],
        [223, 14, 98],
        [33, 23, 74]]) / 255

    col_grey = np.array([.7, .7, .7])
    col_neg = CSCHEME_NEW[0,:]
    col_pos = CSCHEME_NEW[2,:]
    col_masked = col_grey
    #col_grey = CSCHEME_RDYLBU[1,:]
    col_llr_pos = CSCHEME_PAIRED[3,:]
    col_llr_neg = CSCHEME_PAIRED[2,:]
    col_line = CSCHEME_SET1[3,:]
    col_cntext = CSCHEME_SET1[3,:]
    col_pvaltext = CSCHEME_PAIRED[3,:]
    col_lowess = CSCHEME_PAIRED[5,:]
    col_logrmean = CSCHEME_SET1[3,:]
    col_logr = CSCHEME_PAIRED[4,:]

    marker_size = 1.5
    marker_char = 'o'
    font_size = 14
    font_weight = 'normal'

    def __init__(self, data, results, usingSequencingData = False, germline_deleterious = False):
        self.data = data
        self.results = results
        self.usingSequencingData = usingSequencingData
        self.germline_deleterious = germline_deleterious

    def plot(self, chr, filename, **kwargs):
        """takes phasing results and plots them for the given chromosome(s)"""
        _, nsamples = self.data.BAF.shape
        if nsamples <= 4:
            P.rcParams['figure.figsize'] = (16.0, 10.0)
        else:
            P.rcParams['figure.figsize'] = (16.0, 2 + (4 * nsamples))

        # Remove x-axis margins, so that the data goes right to the axes
        P.rcParams['axes.xmargin'] = 0

        # If there are more than samples we need to resize figure so that it can be visualised


        ntracks = 3
        nplots = nsamples * ntracks
        chrloc = self.data.probe_loc.ix[self.data.probe_loc["chr"]==chr,:]
        pos = chrloc["position"].values
        idx = chrloc["idx"].values

        segidx = np.flatnonzero(self.results.joint_segments["chr"]==chr)

        nsegments = len(segidx)
        seglen = (self.results.joint_segments.ix[segidx, "endidx"] - \
            self.results.joint_segments.ix[segidx, "startidx"] + 1).values
        segcenter = ((self.results.joint_segments.ix[segidx, "endpos"] + \
            self.results.joint_segments.ix[segidx, "startpos"]) / 2).values

        margin = 0.03
        height = (1.0 - (nsamples+1)*margin) / nsamples
        print("height: %f" % height)
        gs = [None] * nsamples
        top = 0.99
        detrimental_positive_snp_idxs = []

        for samp in range(nsamples):

            gs[samp] = gridspec.GridSpec(3, 1)
            gs[samp].update(left=.1, right=.99, top=top, bottom=top-height, wspace=0, hspace=0.05)
            top = top-height-margin

            ## FIRST track: logR
            ax1 = P.subplot(gs[samp][0, 0])
            ax1.yaxis.set_ticks([-3, 0, 3])
            ax1.yaxis.set_label_coords(-0.06, ax1.yaxis.label.get_position()[1])
            self.__suppress_tick_marks(ax1.xaxis)

            ###Plot the logr points...
            #Was the logR plot color:self.col_logr, currently:
            P.plot(pos, self.data.logR[idx,samp], self.marker_char, markersize=self.marker_size,
                   markerfacecolor=self.col_grey, markeredgecolor=self.col_grey, alpha=0.1)
            P.ylabel("logR")

            #Draw logr boundaries
            #self.__draw_segment_boundaries(self.results.joint_segments.ix[segidx, "startpos"], ax1)


            total_cn = self.results.joint_major[segidx,samp] + self.results.joint_minor[segidx,samp]

            total_cn_txt = total_cn.astype(str)

            # CN text
            for seg in range(nsegments):

                seg_from_pos = self.results.joint_segments.ix[segidx[seg], "startpos"]
                seg_to_pos = self.results.joint_segments.ix[segidx[seg], "endpos"]
                seg_from = self.results.joint_segments.ix[segidx[seg], "startidx"]
                seg_to = self.results.joint_segments.ix[segidx[seg], "endidx"]
                segmean = self.data.logR[seg_from:(seg_to+1), samp].mean()

                #Plot of the line  indicating the logr
                P.plot([seg_from_pos, seg_to_pos], [segmean, segmean] , '-', color=self.col_lowess)
                P.text(segcenter[seg], ax1.get_ylim()[1]*0.6, total_cn_txt[seg], horizontalalignment='center', verticalalignment='center', fontsize=self.font_size, color=self.col_line, fontweight=self.font_weight)

            # lowess

            ## SECOND track: BAF
            ax2 = P.subplot(gs[samp][1, 0])
            ax2.yaxis.set_ticks([.0, .33, .66, 1])
            ax2.yaxis.set_label_coords(-0.06, ax2.yaxis.label.get_position()[1])
            self.__suppress_tick_marks(ax2.xaxis)

            for seg in range(nsegments):

                seg_from = self.results.joint_segments.ix[segidx[seg], "startidx"]
                seg_to = self.results.joint_segments.ix[segidx[seg], "endidx"]
                bafdat = self.data.BAF[seg_from:(seg_to+1),samp]

                # if self.germline_deleterious:
                #     detrimental_dat = self.data.detrimental_gl_snps[seg_from:(seg_to+1)]

                ref = self.results.reference[segidx[seg]]

                loh = (self.results.joint_minor[segidx[seg], ref] == 0).repeat(seglen[seg])

                positive = (self.results.bafstate[seg_from:(seg_to+1), ref] == 3) | ((self.results.bafstate[seg_from:(seg_to+1), ref]==4) & loh)



                negative = (self.results.bafstate[seg_from:(seg_to+1), ref] == 1) | ((self.results.bafstate[seg_from:(seg_to+1), ref]==0) & loh)

                # if self.germline_deleterious:
                #     #Here determine if any of the snps in the segment are thought to be detrimental
                #     detrimental = (detrimental_dat > 0)
                #     detrimental = detrimental.values.flatten()
                segpos = pos[(idx>=seg_from) & (idx<=seg_to)]


                bafdat =  bafdat[range(segpos.shape[0])]

                positive = positive[range(segpos.shape[0])]

                negative = negative[range(segpos.shape[0])]

                #detrimental = detrimental[range(segpos.shape[0])]
                #print(self.col_pos)
                #print(self.col_neg)
                #print(self.col_grey)
                #print(self.col_logr)


                P.plot(segpos[positive], bafdat[positive], self.marker_char, markersize=self.marker_size,
                       markerfacecolor=self.col_pos, markeredgecolor=self.col_pos, alpha=0.5)#modify here and change from col_pos
                P.plot(segpos[negative], bafdat[negative], self.marker_char, markersize=self.marker_size,
                       markerfacecolor=self.col_neg, markeredgecolor=self.col_neg, alpha=0.5)#Was neg here
                P.plot(segpos[~positive & ~negative], bafdat[~positive & ~negative], self.marker_char, markersize=self.marker_size,
                       markerfacecolor=self.col_masked, markeredgecolor=self.col_masked, alpha=0.5)
                #if self.germline_deleterious:
                    #Plot the potentially deleterious SNPs
                    #P.plot(segpos[detrimental], bafdat[detrimental], self.marker_char, markersize=5,
                        #markerfacecolor=self.col_logr, markeredgecolor=self.col_logr)

                # mark the reference
                if samp == ref:
                    ax1.plot([segpos[0], segpos[-1]], [3.5, 3.5], 'r-', linewidth=3)

                # draw major/minor CN
                P.text(segcenter[seg], .70, str(self.results.joint_major[segidx[seg],samp]), horizontalalignment='center', verticalalignment='center', fontsize=self.font_size, color=self.col_line, fontweight=self.font_weight)
                P.text(segcenter[seg], .30, str(self.results.joint_minor[segidx[seg],samp]), horizontalalignment='center', verticalalignment='center', fontsize=self.font_size, color=self.col_line, fontweight=self.font_weight)
            ###So here we can put in sample name:

            P.ylabel(self.data.sample_names[samp], verticalalignment='bottom', x=-0.08)
            P.ylim([0,1])
            ####Draw baf boundaries
            #self.__draw_segment_boundaries(self.results.joint_segments.ix[segidx, "startpos"], ax2)

            ####So here we want to draw the boundaries
            current_chrom = self.results.joint_segments.ix[segidx[0], "chr"]

            orig_segments_starts = self.data.orig_segments.loc[self.data.orig_segments["chr"] == current_chrom]

            orig_segments_starts = orig_segments_starts.loc[orig_segments_starts["sample"] == samp]

            orig_segments_starts = orig_segments_starts["startpos"]

            self.__draw_segment_boundaries(orig_segments_starts, ax2)
            self.__draw_orig_segment_boundaries(orig_segments_starts, ax2)


            ## THIRD track: llratio
            ax3 = P.subplot(gs[samp][2, 0])
            ax3.yaxis.set_ticks([-50, 0, 50])
            ax3.yaxis.set_label_coords(-0.06, ax3.yaxis.label.get_position()[1])

            llr  = self.results.llratio[idx,samp]
            ###Need some plotting for all values of llr otherwise scale is set incorrectly...
            llr = np.nan_to_num(llr)

            positive = llr>0
            P.plot(pos[positive], llr[positive], self.marker_char, markersize=self.marker_size,
                   markerfacecolor=self.col_llr_pos, markeredgecolor=self.col_llr_pos)

            P.plot(pos[~positive], llr[~positive], self.marker_char, markersize=self.marker_size,
                   markerfacecolor=self.col_llr_neg, markeredgecolor=self.col_llr_neg)
            if samp==(nsamples-1):
                P.xlabel('genome position')
            P.ylabel('llratio')
            P.ylim([-100,100])
            self.__draw_segment_boundaries(self.results.joint_segments.ix[segidx, "startpos"], ax3)
            ax3.axhline(0.1, 0, 1, color = self.col_llr_pos)
            pvalues = self.results.pvals[segidx,samp]
            pvalues_txt = pvalues.astype(str)

            pvalues_txt[pvalues>=0] = '****'
            pvalues_txt[pvalues>=0.0001] = '***'
            pvalues_txt[pvalues>=0.001] = '**'
            pvalues_txt[pvalues>=0.01] = '*'
            pvalues_txt[pvalues>0.05] = ''

            #Draw stars
            for i,txt in enumerate(pvalues_txt):
                P.text(segcenter[i], -40, txt, horizontalalignment='center', fontsize=self.font_size, color=self.col_pvaltext, fontweight='bold')


        if filename is not None:
            P.savefig(filename, **kwargs)
        else:
            P.show()


# Not used currently
#     def figure_plot(self, chr, filename, **kwargs):
#         """takes phasing results and plots them for the given chromosome(s)"""
#         P.rcParams['figure.figsize'] = (16.0, 10.0)
#
#
#         ###Modifying point size:
#         pointsize = 3
#         _, nsamples = self.data.BAF.shape
#         ntracks = 2
#         nplots = nsamples * ntracks
#         chrloc = self.data.probe_loc.ix[self.data.probe_loc["chr"]==chr,:]
#         pos = chrloc["position"].values
#         idx = chrloc["idx"].values
#
#         segidx = np.flatnonzero(self.results.joint_segments["chr"]==chr)
#
#         nsegments = len(segidx)
#         seglen = (self.results.joint_segments.ix[segidx, "endidx"] - \
#             self.results.joint_segments.ix[segidx, "startidx"] + 1).values
#         segcenter = ((self.results.joint_segments.ix[segidx, "endpos"] + \
#             self.results.joint_segments.ix[segidx, "startpos"]) / 2).values
#
#         margin = 0#0.05
#         height = (1.0 - (nsamples+1)*margin) / nsamples
#         gs = [None] * nsamples
#         top=1.0
#         detrimental_positive_snp_idxs = []
#         for samp in range(nsamples):
#
#             gs[samp] = gridspec.GridSpec(2, 1)
#             gs[samp].update(left=.1, right=.99, top=top, bottom=top-height, wspace=0, hspace=0.0)#hspace=0.05
#             top = top-height-margin
#
#             ## FIRST track: logR
#             if samp==0:
#                 orig_ax = P.subplot(gs[samp][0, 0])
#                 orig_ax.yaxis.set_ticks([-1, 0, 1])
#                 orig_ax.yaxis.set_label_coords(-0.06, orig_ax.yaxis.label.get_position()[1])
#                 self.__suppress_tick_marks(orig_ax.xaxis)
#             else:
#                 ax1 = P.subplot(gs[samp][0, 0], sharey=orig_ax)
#                 ax1.yaxis.set_ticks([-1, 0, 1])
#                 ax1.yaxis.set_label_coords(-0.06, ax1.yaxis.label.get_position()[1])
#                 self.__suppress_tick_marks(ax1.xaxis)
#
#             ###Plot the logr points...
#             P.plot(pos, self.data.logR[idx,samp], self.marker_char, markersize=pointsize, #self.marker_size
#                    markerfacecolor=self.col_grey, markeredgecolor=self.col_grey)
#             #P.ylabel("logR")
#
#             #Draw logr boundaries
#             # self.__draw_segment_boundaries(self.results.joint_segments.ix[segidx, "startpos"], ax1)
#
#
#             total_cn = self.results.joint_major[segidx,samp] + self.results.joint_minor[segidx,samp]
#
#             total_cn_txt = total_cn.astype(str)
#
#             # CN text
#             # for seg in range(nsegments):
#
#                 # seg_from_pos = self.results.joint_segments.ix[segidx[seg], "startpos"]
#                 # seg_to_pos = self.results.joint_segments.ix[segidx[seg], "endpos"]
#                 # seg_from = self.results.joint_segments.ix[segidx[seg], "startidx"]
#                 # seg_to = self.results.joint_segments.ix[segidx[seg], "endidx"]
#                 # segmean = self.data.logR[seg_from:(seg_to+1), samp].mean()
#
#                 # #Plot of the line  indicating the logr
#                 # P.plot([seg_from_pos, seg_to_pos], [segmean, segmean] , '-', color=self.col_lowess)
#                 # P.text(segcenter[seg], ax1.get_ylim()[1]*0.6, total_cn_txt[seg], horizontalalignment='center', verticalalignment='center', fontsize=self.font_size, color=self.col_line, fontweight=self.font_weight)
#
#             # lowess
#
#             ## SECOND track: BAF
#             ax2 = P.subplot(gs[samp][1, 0])
#             ax2.yaxis.set_ticks([.0, .33, .66, 1])
#             ax2.yaxis.set_label_coords(-0.06, ax2.yaxis.label.get_position()[1])
#             self.__suppress_tick_marks(ax2.xaxis)
#
#             for seg in range(nsegments):
#
#                 seg_from = self.results.joint_segments.ix[segidx[seg], "startidx"]
#                 seg_to = self.results.joint_segments.ix[segidx[seg], "endidx"]
#                 bafdat = self.data.BAF[seg_from:(seg_to+1),samp]
#
#                 if self.germline_deleterious:
#                     detrimental_dat = self.data.detrimental_gl_snps[seg_from:(seg_to+1)]
#
#                 ref = self.results.reference[segidx[seg]]
#
#                 loh = (self.results.joint_minor[segidx[seg], ref] == 0).repeat(seglen[seg])
#
#                 positive = (self.results.bafstate[seg_from:(seg_to+1), ref] == 3) | ((self.results.bafstate[seg_from:(seg_to+1), ref]==4) & loh)
#
#                 negative = (self.results.bafstate[seg_from:(seg_to+1), ref] == 1) | ((self.results.bafstate[seg_from:(seg_to+1), ref]==0) & loh)
#
#                 if self.germline_deleterious:
#                     #Here determine if any of the snps in the segment are thought to be detrimental
#                     detrimental = (detrimental_dat > 0)
#                     detrimental = detrimental.values.flatten()
#                 segpos = pos[(idx>=seg_from) & (idx<=seg_to)]
#
#
#                 bafdat =  bafdat[range(segpos.shape[0])]
#
#                 positive = positive[range(segpos.shape[0])]
#
#                 negative = negative[range(segpos.shape[0])]
#
#                 detrimental = detrimental[range(segpos.shape[0])]
#
#
#
#                 # P.plot(segpos[positive], bafdat[positive], self.marker_char, markersize=pointsize,#self.marker_size,
#                 #        markerfacecolor=self.col_logr, markeredgecolor=self.col_logr)#modify here and change from col_pos
#                 # P.plot(segpos[negative], bafdat[negative], self.marker_char, markersize=pointsize,#self.marker_size,
#                 #        markerfacecolor=self.col_neg, markeredgecolor=self.col_neg)
#                 P.plot(segpos[negative], bafdat[negative], self.marker_char, markersize=pointsize,#self.marker_size,
#                        markerfacecolor=[ 0.12156863 , 0.47058824 , 0.70588235], markeredgecolor=[ 0.12156863 , 0.47058824 , 0.70588235])
#                 P.plot(segpos[~positive & ~negative], bafdat[~positive & ~negative], self.marker_char, markersize=pointsize,#,self.marker_size,
#                        markerfacecolor=self.col_grey, markeredgecolor=self.col_grey)
#                 #if self.germline_deleterious:
#                     #Plot the potentially deleterious SNPs
#                     #P.plot(segpos[detrimental], bafdat[detrimental], self.marker_char, markersize=5,
#                         #markerfacecolor=self.col_logr, markeredgecolor=self.col_logr)
#
#                 ## mark the reference
#                 # if samp == ref:
#                 #     if samp == 0:
#                 #         ypos = orig_ax.get_ylim()[1]
#                 #         orig_ax.plot([segpos[0], segpos[-1]], [ypos, ypos], 'r-', linewidth=5)
#                 #     else:
#                 #         ypos = ax1.get_ylim()[1]
#                 #         ax1.plot([segpos[0], segpos[-1]], [ypos, ypos], 'r-', linewidth=5)
#
#                 ## draw major/minor CN
#                 #P.text(segcenter[seg], .70, str(self.results.joint_major[segidx[seg],samp]), horizontalalignment='center', verticalalignment='center', fontsize=self.font_size, color=self.col_line, fontweight=self.font_weight)
#                 #P.text(segcenter[seg], .30, str(self.results.joint_minor[segidx[seg],samp]), horizontalalignment='center', verticalalignment='center', fontsize=self.font_size, color=self.col_line, fontweight=self.font_weight)
#             ####So here we can put in sample name:
#
#             P.ylabel(self.data.sample_names[samp])
#             P.ylim([0,1])
#             ####Draw baf boundaries
#             #self.__draw_segment_boundaries(self.results.joint_segments.ix[segidx, "startpos"], ax2)
#
#             ####So here we want to draw the boundaries
#             current_chrom = self.results.joint_segments.ix[segidx[0], "chr"]
#
#             orig_segments_starts = self.data.orig_segments.loc[self.data.orig_segments["chr"] == current_chrom]
#
#             orig_segments_starts = orig_segments_starts.loc[orig_segments_starts["sample"] == samp]
#
#             orig_segments_starts = orig_segments_starts["startpos"]
#
#             #self.__draw_segment_boundaries(orig_segments_starts, ax2)
#             #self.__draw_orig_segment_boundaries(orig_segments_starts, ax2)
#
#
#             # ## THIRD track: llratio
#             # ax3 = P.subplot(gs[samp][2, 0])
#             # ax3.yaxis.set_ticks([-50, 0, 50])
#             # ax3.yaxis.set_label_coords(-0.06, ax3.yaxis.label.get_position()[1])
#
#             # llr  = self.results.llratio[idx,samp]
#             # ###Need some plotting for all values of llr otherwise scale is set incorrectly...
#             # llr = np.nan_to_num(llr)
#
#             # positive = llr>0
#             # P.plot(pos[positive], llr[positive], self.marker_char, markersize=self.marker_size,
#             #        markerfacecolor=self.col_llr_pos, markeredgecolor=self.col_llr_pos)
#
#             # P.plot(pos[~positive], llr[~positive], self.marker_char, markersize=self.marker_size,
#             #        markerfacecolor=self.col_llr_neg, markeredgecolor=self.col_llr_neg)
#             # if samp==(nsamples-1):
#             #     P.xlabel('genome position')
#             # P.ylabel('llratio')
#             # P.ylim([-100,100])
#             # self.__draw_segment_boundaries(self.results.joint_segments.ix[segidx, "startpos"], ax3)
#             # ax3.axhline(0.1, 0, 1, color = self.col_llr_pos)
#             # pvalues = self.results.pvals[segidx,samp]
#             # pvalues_txt = pvalues.astype(str)
#
#             # pvalues_txt[pvalues>=0] = '****'
#             # pvalues_txt[pvalues>=0.0001] = '***'
#             # pvalues_txt[pvalues>=0.001] = '**'
#             # pvalues_txt[pvalues>=0.01] = '*'
#             # pvalues_txt[pvalues>0.05] = ''
#
#             # #Draw stars
#             # for i,txt in enumerate(pvalues_txt):
#             #     P.text(segcenter[i], -40, txt, horizontalalignment='center', fontsize=self.font_size, color=self.col_pvaltext, fontweight='bold')
#
#
#        if filename is not None:
#            P.savefig(filename, **kwargs)
#        else:
#            P.show()


    def __suppress_tick_marks(self, ax):
        ax.set_tick_params(
            which='both',      # both major and minor ticks are affected
            bottom='off',      # ticks along the bottom edge are off
            top='off',         # ticks along the top edge are off
            labelbottom='off') # labels along the bottom edge are off

    def __draw_segment_boundaries(self, bounds, ax):
        # print(ax)
        for b in bounds:
            # print(b)
            ax.axvline(b, ymin=0, ymax=1, color = self.col_line)

    def __draw_orig_segment_boundaries(self, bounds, ax):
        for b in bounds:

            ax.axvline(b, ymin=0, ls='dashed', linewidth=2, ymax=1, color = self.col_logr)


class BAFPhasingWriter(object):
    def __init__(self, data, results, maxcn=9, germline_deleterious = False, baf_file = None):
        self.data = data
        self.results = results
        self.maxcn = maxcn
        self.germline_deleterious = germline_deleterious
        self.baf_file = baf_file


    def write_ubiq_loh_preserved_del_snps(self, outdir, basename, results, delim="\t"):
        """Writes out deleterious SNPS which have been shown to be preserved (in the upper bands) of regions with ubiquitous LOH"""
        #with open(os.path.join(outdir, basename + "_ubiq_LOH_preserved_del_SNPs.txt"), "w") as fd:
        filename=basename + "_ubiq_LOH_preserved_del_SNPs.txt"
        self.results.ubiq_loh_detrimental_snps.to_csv(os.path.join(outdir, filename), sep=delim, index=True)



    def write_chr_ref_sample(self, outdir, filename, delim="\t"):
        """Writes out the reference samused for eacn chromosome"""
        #with open(os.path.join(outdir, basename + "_ubiq_LOH_preserved_del_SNPs.txt"), "w") as fd:
        #self.results.reference.savetxt(os.path.join(outdir + "/band_switching/", filename), sep=delim, index=True)
        np.savetxt(fname=os.path.join(outdir, filename),X=self.results.reference)

    def write_segments_FASTA(self, outdir, basename, add_diploid=True):
        """writes the joint segments for use with MEDICC.
        Creates FASTA files as well as the descriptor file."""

        with open(os.path.join(outdir, basename + "_desc.txt"), "w") as fd:
            for chr in self.data.chrs:
                fn_allele_A = basename + "_chr" + str(chr) + "_A.fasta"
                fn_allele_B = basename + "_chr" + str(chr) + "_B.fasta"
                segidx = np.flatnonzero((self.results.joint_segments["chr"]==chr).values)
                self.__write_segments(os.path.join(outdir, fn_allele_A), self.results.joint_major[segidx,:], add_diploid)
                self.__write_segments(os.path.join(outdir, fn_allele_B), self.results.joint_minor[segidx,:], add_diploid)
                fd.write(" ".join(["chr_" + str(chr), fn_allele_A, fn_allele_B]))
                fd.write("\n")



    def __write_segments(self, fn, data, add_diploid):
        with open(fn, "w") as fd:
            nsegments, nsamples = data.shape
            if add_diploid:
                fd.write(">diploid\n")
                fd.write("1" * nsegments + "\n")

            for samp in range(nsamples):
                cns = np.fmin(self.maxcn, data[:, samp])
                textcns = "".join(cns.astype(str))
                #fd.write(">sample_" + str(samp+1) + "\n")
                fd.write(">" + self.data.sample_names[samp] + "\n")
                fd.write(textcns + "\n")


    def write_plot_data_csv(self, outdir, delim="\t"):
        """Output all of the data necessary to produce a plot similar to the
        one made by this script's BAFPhasingPlot::plot() method
        """
        pd.DataFrame(self.data.sample_names).to_csv(os.path.join(outdir, "sample-names.csv"), sep=delim, index=False)
        pd.DataFrame(self.data.BAF).to_csv(os.path.join(outdir, "baf.csv"), sep=delim, index=False)
        pd.DataFrame(self.data.logR).to_csv(os.path.join(outdir, "logr.csv"), sep=delim, index=False)

        pd.DataFrame(self.results.llratio).to_csv(os.path.join(outdir, "plot-llratio.csv"), sep=delim, index=False)
        pd.DataFrame(self.results.pvals).to_csv(os.path.join(outdir, "pvals.csv"), sep=delim, index=False)
        pd.DataFrame(self.results.bafstate).to_csv(os.path.join(outdir, "bafstate.csv"), sep=delim, index=False)
        pd.DataFrame(self.results.reference).to_csv(os.path.join(outdir, "reference.csv"), sep=delim, index=False)
        pd.DataFrame(self.results.joint_minor).to_csv(os.path.join(outdir, "joint-minor.csv"), sep=delim, index=False)
        pd.DataFrame(self.results.joint_major).to_csv(os.path.join(outdir, "joint-major.csv"), sep=delim, index=False)
        pd.DataFrame(self.results.joint_segments).to_csv(os.path.join(outdir, "joint-segments.csv"), sep=delim, index=False)


    def write_segments_csv(self, outdir, filename, delim="\t"):
        S = self.results.joint_segments


        pvalues = self.results.pvals
        _, nsegments = self.results.joint_major.shape
        if self.baf_file == None:
            colnames_A = ["sample_%d_A" % s for s in (np.arange(nsegments) + 1)]
            colnames_B = ["sample_%d_B" % s for s in (np.arange(nsegments) + 1)]
        else:
            data = pd.read_csv(self.baf_file, delimiter=delim, index_col=0)
            col_names = list(data)
            uniq_cols = [col for col in col_names if "_LogR" in col]
            uniq_cols = [col.replace('_LogR', '') for col in uniq_cols]
            uniq_cols = [col.replace('.', '-') for col in uniq_cols]
            colnames_A = [col + "_A" for col in uniq_cols]
            colnames_B = [col + "_B" for col in uniq_cols]
            AB = self.results.joint_segments
            A = pd.DataFrame(self.results.joint_major, columns=colnames_A, index=S.index)
            B = pd.DataFrame(self.results.joint_minor, columns=colnames_B, index=S.index)
            #raw_input(B)
            pvals_samp_index = 0
            for i in range(0, len(colnames_A)):
                ABreg = AB.copy(deep=True)
                ABreg['sample'] = uniq_cols[i]
                ABreg['A'] = A[colnames_A[i]]
                ABreg['B'] = B[colnames_B[i]]
                #ABreg.drop('startidx', axis=1, inplace=True)
                #ABreg.drop('endidx', axis=1, inplace=True)
                ABreg['switch'] = pvalues[:,pvals_samp_index] <= 0.001#B[colnames_B[i]] > A[colnames_A[i]]
                ABreg['pvals'] = pvalues[:,pvals_samp_index]
                pvals_samp_index = pvals_samp_index + 1
                if i == 0:
                    AB_final = ABreg
                else:
                    AB_final = AB_final.append(pd.DataFrame(data = ABreg), ignore_index=True)

            AB_final.to_csv(os.path.join(outdir, filename), sep=delim, index=False)



class PhasingError(CnvPhyloError):
    def __init__(self, message):
        super(PhasingError, self).__init__(message)

