from __future__ import division
import numpy as np
import scipy as sp
import scipy.stats
import scipy.interpolate
import pylab as P
import matplotlib.gridspec as gridspec
import pandas as pd
import sklearn as skl
import sklearn.mixture
import collections

from cnvphylo import *
from abc import *
import logging
import os.path




NUMERICS = ['int16', 'int32', 'int64', 'float16', 'float32', 'float64']

BAFPhasingData = collections.namedtuple("BAFPhasingData", ["logR", "BAF", "segments",  "probe_loc", "chrs", "nprobes"])
BAFPhasingResult = collections.namedtuple("BAFPhasingResult", ["bafstate", "llratio", "joint_segments", "joint_major", "joint_minor", "reference", "pvals"])

class BAFPhasingReader(object):
    """Reads the data for the BAF Phasing algorithm"""
    def __init__(self, baf_file, segment_file, delimiter=","):
        if not os.path.exists(baf_file):
            raise PhasingError("BAF file does not exist!")

        if not os.path.exists(segment_file):
            raise PhasingError("Segment file does not exist!")

        self.baf_file = baf_file
        self.segment_file = segment_file
        self.delimiter = delimiter

    def read(self):
        """Reads the data"""
        ## read BAF data
        data = pd.read_csv(self.baf_file, delimiter=self.delimiter, index_col=0)
        data.rename(columns = dict(zip(data.columns[0:2], ["chr","position"])), inplace = True) ## rename just in case
        data.sort(["chr","position"], inplace = True)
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
        
        ## determine nsamples
        nsamples = data.shape[1] / 2
        if not nsamples % 1 == 0:
            raise PhasingError("Wrong number of columns in BAF file")
        else:
            nsamples = int(nsamples)
        
        ## separate BAF and logR data
        logridx = np.arange(0, 2*nsamples, 2, dtype=int)
        bafidx = np.arange(1, 2*nsamples, 2, dtype=int)

        logR_data = data.iloc[:, logridx].values
        BAF_data = data.iloc[:, bafidx].values

        ## determine number of probes per chromosome
        nprobes = np.zeros(nchr, dtype=int)
        for i,chr in enumerate(chrs):
            nprobes[i] = len(probe_locations["position"][probe_locations["chr"]==chr])

        ## read segments
        segments = pd.read_csv(self.segment_file, delimiter=self.delimiter)
        segments.index = [str(i) for i in segments.index]
        segments.columns = ["sample", "chr", "startpos", "endpos", "nmajor", "nminor"] ## rename just in case
        
        ## make sure major is really major and minor is minor
        maj = np.maximum(segments["nmajor"], segments["nminor"])
        min = np.minimum(segments["nmajor"], segments["nminor"])
        segments["nmajor"] = maj
        segments["nminor"] = min

        sample_ids = np.unique(segments["sample"])
        if not len(sample_ids) == nsamples:
            raise PhasingError("Different number of samples in BAF and segment files!")

        sample_dict = dict(zip(sample_ids, range(len(sample_ids))))
        segments["sample"] = segments["sample"].map(sample_dict) ## remove sample name and replace with id

        ## check for number of chromosomes in segments file
        seg_chrs = segments["chr"].unique()
        common_chrs = np.intersect1d(seg_chrs, chrs)
        if not all(np.in1d(chrs, common_chrs)):
            logging.warn("Chromosomes not the same in segment file and data file, using common chromosomes only!")
            chrs = common_chrs
            nchr = len(common_chrs)

        return BAFPhasingData(logR_data, BAF_data, segments, probe_locations, chrs, nprobes)


class BAFPhasing(object):
    """Phases CNs and creates FASTA file"""
    def __init__(self, data):
        #if not isinstance(data, BAFPhasingData):
        #    raise PhasingError("data must be of type BAFPhasingData, is of type:" + str(type(data)))

        self.data = data

    def phase(self):
        """public phasing method"""
        ## annotate data
        joint_segments, joint_major, joint_minor = self.__join_segments()
        result = self.__phase(joint_segments, joint_major, joint_minor)
        return result


    def __phase(self):
        """private phasing method"""
        pass

    def __join_segments(self, cutoff_quantile=0.05):
        """ creates the joint segments from the individual per-sample segments"""
        segments = self.data.segments
        genome2idx = self.data.probe_loc.set_index(["chr","position"])
        idx2genome = self.data.probe_loc.set_index(["idx"])
        nprobes, nsamples = self.data.BAF.shape


        start_query = list(zip(segments["chr"], segments["startpos"]))
        end_query = list(zip(segments["chr"], segments["endpos"]))
        seg_start = genome2idx.ix[start_query,"idx"].values
        seg_end = genome2idx.ix[end_query,"idx"].values

        segments["startidx"] = seg_start
        segments["endidx"] = seg_end

        ## joint segments
        joint_segments = segments[["chr","startpos","endpos","startidx", "endidx"]].drop_duplicates(subset=["chr","startpos"]).sort(["chr","startpos"])

        last_probe_idx = self.data.probe_loc.ix[self.data.probe_loc["chr"]==self.data.chrs[-1],"idx"].max()

        ## find end indices and positions
        def __find_end_indices_and_positions():
            endidx = joint_segments.ix[range(1,joint_segments.shape[0]), "startidx"] - 1
            endidx = np.append(endidx, last_probe_idx)
            joint_segments["endidx"] = endidx
            joint_segments["endpos"] = idx2genome.loc[joint_segments["endidx"], "position"].values

        __find_end_indices_and_positions()

        ## remove very small segments
        joint_seglen = joint_segments["endpos"] - joint_segments["startpos"] + 1
        seglen = segments["endpos"] - segments["startpos"] + 1
        cutoff = sp.stats.mstats.mquantiles(seglen, prob=cutoff_quantile)[0]
        joint_segments = joint_segments.ix[joint_seglen > cutoff,]
        joint_seglen = joint_seglen[joint_seglen > cutoff]
        njoint_segments = len(joint_seglen)

        ## find positions again
        __find_end_indices_and_positions()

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
                intersect_length[intersect_length<0] = 0
                intersect_avg_major = np.sum(S["nmajor"] * intersect_length) / intersect_length.sum()
                intersect_avg_minor = np.sum(S["nminor"] * intersect_length) / intersect_length.sum()
                joint_major[seg, samp] = int(np.round(intersect_avg_major))
                joint_minor[seg, samp] = int(np.round(intersect_avg_minor))



        return (joint_segments, joint_major, joint_minor)

    def __phase(self, joint_segments, joint_major, joint_minor):
        """annotates the data with theoretical BAF frequencies and likelihoods"""
        nprobes, nsamples = self.data.BAF.shape
        probe_loc = self.data.probe_loc
        segments = joint_segments
        nsegments = segments.shape[0]
        seglen = segments["endidx"] - segments["startidx"] + 1            

        joint_total = joint_minor + joint_major

        ## annotate CN probes
        cnprobes = (self.data.BAF[:,0] > 1) | (np.isnan(self.data.BAF[:,0])) ## cnprobes have BAF 
        probe_loc["cnprobe"] = cnprobes
        if cnprobes.sum() == 0:
            raise PhasingError("No copy-number probes found!")
        elif cnprobes.sum()==len(cnprobes):
            raise PhasingError("No SNP probes found!")

        snpindices = np.flatnonzero(~cnprobes)

        ## public probe x sample annotations (one per probe and sample):
        bafmax = np.ones((nprobes, nsamples), dtype=int) * -1 ## ml state of the baf, defaults to -1
        bafposll = np.zeros((nprobes, nsamples), dtype=float) ## llh of being in state 3 (+)
        bafnegll = np.zeros((nprobes, nsamples), dtype=float) ## llh of being in state 1 (-)
        llratio = np.zeros((nprobes, nsamples), dtype=float)

        ## public segment x sample annotations (one per segment and sample):
        pvals = np.ones((nsegments, nsamples), dtype=float)

        ## public segment annotations (one per segment):
        reference = np.ones(nsegments, dtype=int) * -1 ## sample idx acting as reference
        
        for samp in range(nsamples):
            ## internal segment annotations (one per segment):
            loh = (joint_minor[:,samp]==0) ## LOH
            baftheo = joint_major[:,samp] /  joint_total[:,samp] ## theoretical BAF
            #baftheo[loh] = np.NaN
            balanced = (joint_major[:,samp] == joint_minor[:,samp]) ## informative
            balanced[loh] = False ## for the 0-0 case

            for seg in range(nsegments): 
                ## compute BAF log likelihood
                seg_start = segments.ix[seg,"startidx"]
                seg_end = segments.ix[seg, "endidx"]
                baf = self.data.BAF[seg_start:(seg_end+1), samp]
                baf = baf.reshape(-1,1).repeat(5, axis=1)
                mu = np.zeros((seglen[seg], 5))
                mu[:,0] = 0.0
                mu[:,1] = 1 - baftheo[seg] if ~balanced[seg] else np.NaN ## theoretical BAF
                mu[:,2] = 0.5 if balanced[seg] else np.NaN
                mu[:,3] = baftheo[seg] if ~balanced[seg] else np.NaN ## theoretical BAF
                mu[:,4] = 1.0
                bafll = self.__truncnormlogpdf(baf, mu, s=np.sqrt(0.0053), a=0, b=1)

                cnmask = cnprobes[seg_start:(seg_end+1)]

                ## extract pos and neg llh
                bafposll[seg_start:(seg_end + 1), samp] = bafll[:,3]
                bafnegll[seg_start:(seg_end + 1), samp] = bafll[:,1]

                ## determine most likely state
                maxstates = np.nanargmax(bafll, 1)
                bafmax[seg_start:(seg_end+1), samp] = maxstates

                ## if possible use as reference
                if ~balanced[seg] & (reference[seg]==-1):
                    reference[seg] = samp
            pass
        pass

        bafmax[cnprobes,:] = -1
        bafposll[cnprobes,:] = np.NaN
        bafnegll[cnprobes,:] = np.NaN
        reference[reference==-1] = 0 ## default reference
        
        ## now phase
        for samp in range(nsamples):
            for seg in range(nsegments):
                seg_start = segments.ix[seg,"startidx"]
                seg_end = segments.ix[seg, "endidx"]
                ref = reference[seg]
                flipll = np.log(np.exp(bafposll[seg_start:(seg_end+1), samp] + bafnegll[seg_start:(seg_end+1), ref])\
                    + np.exp(bafposll[seg_start:(seg_end+1), ref] + bafnegll[seg_start:(seg_end+1), samp]))
                noflipll = np.log(np.exp(bafposll[seg_start:(seg_end+1), samp] + bafposll[seg_start:(seg_end+1), ref])\
                    + np.exp(bafnegll[seg_start:(seg_end+1), ref] + bafnegll[seg_start:(seg_end+1), samp]))
                llr = flipll - noflipll
                llr[(bafmax[seg_start:(seg_end)+1, samp]==0) | (bafmax[seg_start:(seg_end)+1, samp] == 4)] = np.NaN ## homogzygous probes
                llr[(bafmax[seg_start:(seg_end)+1, ref]==0) | (bafmax[seg_start:(seg_end)+1, ref] == 4)] = np.NaN ## homogzygous probes in ref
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

        return BAFPhasingResult(bafmax, llratio, joint_segments, joint_major, joint_minor, reference, pvals)
        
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
        [166, 206, 227],
        [31,120,180],
        [178,223,138],
        [51,160,44],
        [251,154,153],
        [227,26,28],
        [253,191,111],
        [255,127,0]]) / 255

    CSCHEME_SET1 = np.array([
        [228, 26, 28],
        [55,126,184],
        [77,175,74],
        [152,78,163],
        [255,127,0],
        [255,255,51],
        [166,86,40],
        [247,129,191]]) / 255

    col_neg = CSCHEME_PAIRED[0,:]
    col_pos = CSCHEME_PAIRED[1,:]
    col_grey = np.array([.7, .7, .7])
    col_llr_pos = CSCHEME_PAIRED[3,:]
    col_llr_neg = CSCHEME_PAIRED[2,:]
    col_line = CSCHEME_SET1[3,:]
    col_cntext = CSCHEME_SET1[3,:]
    col_pvaltext = CSCHEME_PAIRED[3,:]
    col_lowess = CSCHEME_PAIRED[5,:]
    col_logrmean = CSCHEME_SET1[3,:]
    col_logr = CSCHEME_PAIRED[4,:]
    
    marker_size = 1
    marker_char = 'o'
    font_size = 14
    font_weight = 'normal'

    def __init__(self, data, results):
        self.data = data
        self.results = results

    def plot(self, chr, filename, **kwargs):
        """takes phasing results and plots them for the given chromosome(s)"""
        P.rcParams['figure.figsize'] = (16.0, 10.0)

        _, nsamples = self.data.BAF.shape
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

        margin = 0.05
        height = (1.0 - (nsamples+1)*margin) / nsamples
        gs = [None] * nsamples
        top=1.0
        for samp in range(nsamples):
            gs[samp] = gridspec.GridSpec(3, 1)
            gs[samp].update(left=.1, right=.99, top=top, bottom=top-height, wspace=0, hspace=0.05)
            top = top-height-margin
            
            ## FIRST track: logR
            ax1 = P.subplot(gs[samp][0, 0])
            ax1.yaxis.set_ticks([-3, 0, 3])
            ax1.yaxis.set_label_coords(-0.06, ax1.yaxis.label.get_position()[1])
            self.__suppress_tick_marks(ax1.xaxis)
            
            P.plot(pos, self.data.logR[idx,samp], self.marker_char, markersize=self.marker_size, 
                   markerfacecolor=self.col_logr, markeredgecolor=self.col_logr)
            P.ylabel("logR")
            self.__draw_segment_boundaries(self.results.joint_segments.ix[segidx, "startpos"], ax1)
            total_cn = self.results.joint_major[segidx,samp] + self.results.joint_minor[segidx,samp]
            total_cn_txt = total_cn.astype(str)
            # CN text
            for seg in range(nsegments):
                seg_from_pos = self.results.joint_segments.ix[segidx[seg], "startpos"]
                seg_to_pos = self.results.joint_segments.ix[segidx[seg], "endpos"]
                seg_from = self.results.joint_segments.ix[segidx[seg], "startidx"]
                seg_to = self.results.joint_segments.ix[segidx[seg], "endidx"]
                segmean = self.data.logR[seg_from:(seg_to+1), samp].mean()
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
            
                ref = self.results.reference[segidx[seg]]
                loh = (self.results.joint_minor[segidx[seg], ref] == 0).repeat(seglen[seg])
                positive = (self.results.bafstate[seg_from:(seg_to+1), ref] == 3) | ((self.results.bafstate[seg_from:(seg_to+1), ref]==4) & loh)
                negative = (self.results.bafstate[seg_from:(seg_to+1), ref] == 1) | ((self.results.bafstate[seg_from:(seg_to+1), ref]==0) & loh)
                segpos = pos[(idx>=seg_from) &  (idx<=seg_to)]
                P.plot(segpos[positive], bafdat[positive], self.marker_char, markersize=self.marker_size, 
                       markerfacecolor=self.col_pos, markeredgecolor=self.col_pos)
                P.plot(segpos[negative], bafdat[negative], self.marker_char, markersize=self.marker_size, 
                       markerfacecolor=self.col_neg, markeredgecolor=self.col_neg)
                P.plot(segpos[~positive & ~negative], bafdat[~positive & ~negative], self.marker_char, markersize=self.marker_size, 
                       markerfacecolor=self.col_grey, markeredgecolor=self.col_grey)

                ## mark the reference
                if samp == ref:
                    ypos = ax1.get_ylim()[1]
                    ax1.plot([segpos[0], segpos[-1]], [ypos, ypos], 'r-', linewidth=5)

                ## draw major/minor CN
                P.text(segcenter[seg], .70, str(self.results.joint_major[segidx[seg],samp]), horizontalalignment='center', verticalalignment='center', fontsize=self.font_size, color=self.col_line, fontweight=self.font_weight)
                P.text(segcenter[seg], .30, str(self.results.joint_minor[segidx[seg],samp]), horizontalalignment='center', verticalalignment='center', fontsize=self.font_size, color=self.col_line, fontweight=self.font_weight)
                

            P.ylabel("BAF")
            P.ylim([0,1])
            self.__draw_segment_boundaries(self.results.joint_segments.ix[segidx, "startpos"], ax2)
            
            ## THIRD track: llratio
            ax3 = P.subplot(gs[samp][2, 0])
            ax3.yaxis.set_ticks([-50, 0, 50])
            ax3.yaxis.set_label_coords(-0.06, ax3.yaxis.label.get_position()[1])
            llr  = self.results.llratio[idx,samp]
            positive = llr>0
            P.plot(pos[positive], llr[positive], self.marker_char, markersize=self.marker_size, 
                   markerfacecolor=self.col_llr_pos, markeredgecolor=self.col_llr_pos)
            P.plot(pos[~positive], llr[~positive], self.marker_char, markersize=self.marker_size, 
                   markerfacecolor=self.col_llr_neg, markeredgecolor=self.col_llr_neg)
            if samp==(nsamples-1):
                P.xlabel('genome position')
            P.ylabel('llratio')
            P.ylim([-50,50])
            self.__draw_segment_boundaries(self.results.joint_segments.ix[segidx, "startpos"], ax3)
            ax3.axhline(0.5, 0, 1, color = self.col_llr_pos)
            pvalues = self.results.pvals[segidx,samp]
            pvalues_txt = pvalues.astype(str)
            pvalues_txt[pvalues>=0] = '****'
            pvalues_txt[pvalues>=0.0001] = '***'
            pvalues_txt[pvalues>=0.001] = '**'
            pvalues_txt[pvalues>=0.01] = '*'
            pvalues_txt[pvalues>0.05] = ''

            for i,txt in enumerate(pvalues_txt):
                P.text(segcenter[i], -40, txt, horizontalalignment='center', fontsize=self.font_size, color=self.col_pvaltext, fontweight='bold')


        if filename is not None:
            P.savefig(filename, **kwargs)
        else:
            P.show()

    def __suppress_tick_marks(self, ax):
        ax.set_tick_params(
            which='both',      # both major and minor ticks are affected
            bottom='off',      # ticks along the bottom edge are off
            top='off',         # ticks along the top edge are off
            labelbottom='off') # labels along the bottom edge are off

    def __draw_segment_boundaries(self, bounds, ax):
        for b in bounds:
            ax.axvline(b, ymin=0, ymax=1, color = self.col_line)


class BAFPhasingWriter(object):
    def __init__(self, data, results, maxcn=10):
        self.data = data
        self.results = results
        self.maxcn = maxcn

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
                fd.write("diploid\n")
                fd.write("1" * nsegments + "\n")

            for samp in range(nsamples):
                cns = np.fmin(self.maxcn, data[:, samp])
                textcns = "".join(cns.astype(str))
                fd.write("sample_" + str(samp+1) + "\n")
                fd.write(textcns + "\n")


    def write_segments_csv(self, outdir, filename, delim=","):
        S = self.results.joint_segments
        _, nsegments = self.results.joint_major.shape
        colnames_A = ["sample_%d_A" % s for s in (np.arange(nsegments) + 1)]
        colnames_B = ["sample_%d_B" % s for s in (np.arange(nsegments) + 1)]
        A = pd.DataFrame(self.results.joint_major, columns=colnames_A, index=S.index)
        B = pd.DataFrame(self.results.joint_minor, columns=colnames_B, index=S.index)
        final = pd.concat((S,A,B), axis=1)
        final.to_csv(os.path.join(outdir, filename), sep=delim, index=False)



class PhasingError(CnvPhyloError):
    def __init__(self, message):
        super(PhasingError, self).__init__(message)
