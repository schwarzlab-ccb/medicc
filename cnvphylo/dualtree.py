'''
Created on 31 Mar 2011

@author: rfs
'''

import cnvphylo
import commons.tools.log
import Bio.SeqIO
import fst
import fst.factory
import fst.io
from fst.fst import *
import os
from subprocess import Popen, CalledProcessError
import subprocess
import shlex
from cnvphylo.cnvtools import CNVAligner, CnvToolBox, COMMAND_UNION,\
    COMMAND_INTERSECT, CnvToolsError
import Bio.Phylo
import numpy
import tempfile
import StringIO
from optparse import OptionParser
import threading
import Queue
import time
from cnvphylo import *
from cnvphylo.trees import TreeTools, TreesError
import cnvphylo.biotools 
import shutil
import collections
from fst.factory import FSTFactory
import glob

DISTANCE_FILENAME_A = "allele_A.dist"
DISTANCE_FILENAME_B = "allele_B.dist"
DISTANCE_FILENAME_PAIRWISE = "pairwise.dist"
DISTANCE_FILENAME_PAIRWISE_SUMMED = "pairwise_summed.dist"
DISTANCE_FILENAME_ADDITIVE = "additive.dist"
DISTANCE_FILENAME_ADDITIVE_SUMMED = "additive_summed.dist"
DISTANCE_FILENAME_FINAL = "tree_final.dist"
NJ_TREE_BASENAME = "tree_nj"
DIPLOID_NAME = "diploid"
TREE_FILENAME_A = "tree_A"
TREE_FILENAME_B = "tree_B"
TREE_FILENAME_COMBINED = "tree"
TREE_FILENAME_CONSENSUS = "consensus_tree"
TREE_FILENAME_PAIRWISE_SUMMED = "pairwise_summed_tree"
TREE_FILENAME_ADDITIVE_SUMMED = "additive_summed_tree"
TREE_FILENAME_FINAL = "tree_final"
NETWORK_FILENAME_CONSENSUS = "consensus_network"

SYMM_EDIT_DIST_FST = os.path.abspath(FST_DIR + "/ed_symm_nls.bin")
SYMM_EDIT_DIST_FST_XT = os.path.abspath(FST_DIR + "/ed_symm_nls_xt.bin")
ASYMM_EDIT_DIST_FST_LS = os.path.abspath(FST_DIR + "/ed_asymm_ls.bin")
ASYMM_EDIT_DIST_FST_NLS = os.path.abspath(FST_DIR + "/ed_asymm_nls.bin")
DUAL_SYMM_EDIT_DIST_FST = os.path.abspath(FST_DIR + "/ed_symm_dual.bin")
DUAL_ASYMM_EDIT_DIST_FST = os.path.abspath(FST_DIR + "/ed_asymm_dual.bin")
DUAL_CODEX = os.path.abspath(FST_DIR + "/codex")
CNV_SYMBOLS_FILE = os.path.abspath(FST_DIR + "/cnv.symbols")
PDT_PARENS_FILE = os.path.abspath(FST_DIR + "/pdtparens.txt")

ALPHABET = [c for c in "0123456789a"]
WORKING_SUBDIR = "fsts"

class DualTreeFactory(object):
    
    @classmethod
    def create_option_parser(cls, usage):
        
        parser = OptionParser(usage)
        
        parser.add_option("-v", "--verbose", action = "store_true", dest = "verbose",
                          default = False, help = "be verbose?")
        
        format_help = """sequence or alignment format, see http://biopython.org/wiki/SeqIO 
                          or http://biopython.org/wiki/AlignIO for available formats"""
        
        parser.add_option("-i", "--input-format", action="store", dest="input_format", default="fasta",
                          metavar="FORMAT", help=format_help)
        parser.add_option("-s", "--short", action = "store_true", dest = "short",
                          default = False, help = "don't reconstruct ancestors, tree only")
        ##parser.add_option("-z", "--fuzzy", action = "store_true", dest = "fuzzy",
        ##                  default = False, help = "treat breakpoints as fuzzy (shift one to the left and right)")
        ##parser.add_option("-e", "--threads", action = "store", type="int", dest = "threads",
        ##                  default = 1, help = "number of concurrent threads to start (default = 1)")
        parser.add_option("-d", "--diploid_name", action = "store", type="string", dest = "diploid_name",
                          default = DIPLOID_NAME, help = "name of the diploid file (defaults to 'diploid')")
        parser.add_option("-r", "--search-radius", action = "store", type="float", dest = "search_radius",
                          default = 1.0, help = "max search radius when resolving alleles (defaults to 1.0)")
        #parser.add_option("", "--fixed-alleles", action = "store_true", dest = "alleles_fixed",
        #                  default = False, help = "assume the minor and major files are already the alleles")
        ##parser.add_option("", "--alt-recon", action="store_true", dest = "alt_recon",
        ##                  default = False, help = "use alternative ancestor reconstruction routine")
        parser.add_option("", "--no-resolve", action="store_true", dest = "no_resolve",
                          default = False, help = "don't resolve alleles, work with ambigous acceptors, implies -s")
        parser.add_option("-t", "--total", action="store_true", dest = "no_resolve_total",
                          default = False, help = "don't resolve alleles, using total CN instead, implies -s")
        parser.add_option("-p", "--pdt", action="store_true", dest = "pdt", default=False, help = "resolve alleles using pushdown transducers (EXPERIMENTAL)")
        ##parser.add_option("", "--resolve-with-tree", action="store_true", dest = "resolve_with_tree",
        ##                  default = False, help = "resolve alleles while building the tree")
        ##parser.add_option("", "--disable-threading", action="store_true", dest = "disable_threading",
        ##                  default = False, help = "disable threading altogether")
        parser.add_option("-c", "--assume-clock", action="store_true", dest = "assume_clock",
                          default = False, help = "assume molecular clock (where possible)")
        parser.add_option("","--ancestor-only", action="store_true", dest="ancestor_only",
                          default=False, help = "reconstruct ancestors only (needs full directory tree from previous -s run)")
        

        
        return parser
    
    @classmethod
    def create_reconstruction_algorithm(cls, theapp, options):
        algo = ReconstructionAlgorithm(theapp)
        
        # choose correct sequence module
        if not options.ancestor_only:
            if options.no_resolve_total:
                algo.sequence_module = ModuleSequencesAsSumOfMajorAndMinor(algo, options.input_format, options.diploid_name)
                options.short = True
            elif options.pdt:
                algo.sequence_module = ModuleSequencesAsPushdownAcceptors(algo, options.input_format, options.diploid_name)
            else:
                algo.sequence_module = ModuleSequencesAsDualAcceptors(algo, options.input_format, options.fuzzy, options.diploid_name)
        
            ## choose correct distance module
            if options.no_resolve_total:
                algo.distance_module = ModuleDistancesTotalCN(algo)
            elif options.no_resolve:
                options.short = True ## always implies short
                if not options.pdt:
                    algo.distance_module = ModuleDistancesDualDirect(algo)
                else:
                    algo.distance_module = ModuleDistancesPDTDirect(algo)
            elif options.resolve_with_tree:
                raise DualTreeError("Resolve with tree not implemented yet.")
            else: ## resolve and compute distances
                if options.pdt:
                    algo.distance_module = ModuleDistancesResolveAllelesPDT(algo, options.search_radius)
                else:
                    algo.distance_module = ModuleDistancesResolveAlleles(algo, options.search_radius)

        ## there is only one tree module currently
        algo.tree_module = ModuleTreeNeighbourJoining(algo)
        
        ## choose correct ancestor module
        if not options.short:
            algo.ancestor_module = ModuleAncestorsPerAllele(algo, options.alt_recon)
        
        return algo
        
     
    
class DualTreeApp(object):
    """ Main application class for tree inference """
    
    def __init__(self, major_cn_file, minor_cn_file, output_dir, options, logger=None):
        """ constructor """
        
        if logger:
            self.log = logger
        else:
            self.log = commons.tools.log.Log(is_logging=options.verbose)
        
        workDir = output_dir + "/" + WORKING_SUBDIR
        resultsDir = output_dir

        if not os.path.exists(resultsDir):
            self.log.writeln("Creating %s" % resultsDir)
            os.mkdir(resultsDir)
                 
        if not os.path.exists(workDir):
            os.mkdir(workDir)

        
        config = cnvphylo.CnvBaseConfig(working_dir=workDir, 
                                    cnv_symbol_file = CNV_SYMBOLS_FILE, 
                                    verbosity = int(options.verbose),
                                    alphabet = ALPHABET,
                                    pdt_parens_file=PDT_PARENS_FILE)
                
        self.cnvtools = cnvphylo.cnvtools.CnvToolBox(config, logger=logger)
        
        self.aligner_symm = CNVAligner(config, SYMM_EDIT_DIST_FST, logger=self.log)
        self.aligner_symm_xt = CNVAligner(config, SYMM_EDIT_DIST_FST_XT, logger=self.log)
        self.aligner_asymm_ls = CNVAligner(config, ASYMM_EDIT_DIST_FST_LS, logger=self.log)
        self.aligner_asymm_nls = CNVAligner(config, ASYMM_EDIT_DIST_FST_NLS, logger=self.log)
        self.aligner_dual_symm = CNVAligner(config, DUAL_SYMM_EDIT_DIST_FST, logger=self.log)
        self.aligner_dual_asymm = CNVAligner(config, DUAL_ASYMM_EDIT_DIST_FST, logger=self.log)
        
        self.options = options
        self.major_cn_file = major_cn_file
        self.minor_cn_file = minor_cn_file
        self.working_dir = workDir
        self.results_dir = resultsDir
        
        self.algorithm = DualTreeFactory.create_reconstruction_algorithm(self, self.options)

    def run(self):
        """ main application routine """
        
        self.run_distance_computation()
        self.run_tree_inference()
        self.run_ancestor_computation()

    def run_distance_computation(self):
        self.algorithm.compile_sequences()
        self.algorithm.compute_distances()
    
    def run_tree_inference(self):
        self.algorithm.infer_tree()
        
    def run_ancestor_computation(self, tree=None):
        if tree:
            self.algorithm.computation_results.tree = tree ## plug in tree object
        self.algorithm.infer_ancestors()
    

class ReconstructionAlgorithm(object):
    """ This is the reconstruction algorithm. It consists of several modules that can be plugged in:
    * sequence compilation module (choices are "as dual acceptors", "as sum of major and minor")
    * distance computation (and allele resolving) module 
            (choices are "individual alleles", "direct from dual", "direct from major/minor")
    * ancestor inference module (choices are "from individual alleles") """
    class ComputationResults(object):
        def __init__(self):
            self.files = None
            self.diploid = None
            self.sequencesA = None
            self.sequencesB = None
            self.distance_matrix_pairwise = None
            self.tree = None ## tree created from distance matrix
            self.final_tree = None ## tree after ancestor reconstruction
        
    def __init__(self, app, sequence_module = None, distance_module = None, tree_module = None, ancestor_module = None):
        self.app = app
        self.computation_results = self.ComputationResults()
        self.sequence_module = sequence_module
        self.distance_module = distance_module
        self.tree_module = tree_module
        self.ancestor_module = ancestor_module

    def compile_sequences(self):
        if not self.sequence_module: return
        
        try:
            self.sequence_module.run()
        except AttributeError as error:
            raise error
            raise DualTreeError("Can't run sequence module, is of type:" + type(self.sequence_module).__name__)
    
    def compute_distances(self):
        if not self.distance_module: return
        
        try:
            self.distance_module.run()
        except AttributeError as error:
            raise error
            raise DualTreeError("Can't run distance module, is of type:" + type(self.distance_module).__name__)
    
    def infer_tree(self):
        if not self.tree_module: return
        
        try:
            self.tree_module.run()
        except AttributeError:
            raise DualTreeError("Can't run tree module, is of type:" + type(self.tree_module).__name__)
        
    def infer_ancestors(self):
        if not self.ancestor_module: return
        
        try:
            self.ancestor_module.run()
        except AttributeError:
            raise DualTreeError("Can't run ancestor module, is of type:" + type(self.ancestor_module).__name__)
            

class ModuleSequencesAsDualAcceptors(object):
    """ Sequence module that compiles sequences as dual acceptors """
    def __init__(self, container, input_format, make_fuzzy, diploid):
        ## input
        self.major_cn_file = container.app.major_cn_file
        self.minor_cn_file = container.app.minor_cn_file
        
        ## output
        self.results = container.computation_results
                
        ## environment
        self.working_dir = container.app.working_dir
        
        ## options
        self.input_format = input_format
        self.fuzzy = make_fuzzy
        self.diploid = diploid
        
        ## tools
        self.cnvtools = container.app.cnvtools
        self.log = container.app.log


    def run(self):    
        ## step 1: turn major and minor CN files into combined FSAs
        fst_name_tuples = zip(*self._create_fsas_from_cn_files())

        if not fst_name_tuples:
            return
        
        filenames = fst_name_tuples[0]
        textFSTs = fst_name_tuples[1]

        for filename in filenames:
            output_path = "%s/%s.fst" % (self.working_dir, filename)
            if os.path.exists(output_path):
                self.log.writeln("Warning! File %s.fst already exists! Replacing..." % filename)
            with open(output_path, "w") as fd_out:
                fd_out.write(str(textFSTs[filenames.index(filename)]))

        ## step 1b: identify the diploid
        try:
            self.results.diploid = self.cnvtools.identify_diploid(self.diploid)
        except CnvToolsError as ex:
            self.results.diploid = None
            self.log.writeln("Warning: " + ex.message)        
        
        ## step 2: compile the FSAs
        binaryFSTs = [self.cnvtools.bcompile(f, acceptor=False) for f in textFSTs]

        ## step 3a: encode, determinize and minimize the FSTs
        encodedFSTs = [self.cnvtools.bdetmin( self.cnvtools.bencode(f, DUAL_CODEX, reuse_codex=True) ) for f in binaryFSTs]

        for i in range(0, len(filenames)):
            with open("%s/%s.bin" % (self.working_dir, filenames[i]), "wb") as fd_bin:
                fd_bin.write(encodedFSTs[i])

        self.results.files = (filenames, filenames)
                
    def _create_fsas_from_cn_files(self):
        """ turns the major and minor cn files into our flipping fsts.
        Returns a list of (filename, fstobject) tuples """
        
        textFSTs = list()
        
        with open(self.major_cn_file, "r") as fd_major:
            seqs_major = [record for record in Bio.SeqIO.parse(fd_major, self.input_format)]
            idx_major = [s.id for s in seqs_major]
            
        with open(self.minor_cn_file, "r") as fd_minor:
            seqs_minor = [record for record in Bio.SeqIO.parse(fd_minor, self.input_format)]
            idx_minor = [s.id for s in seqs_minor]

        if len(list(set(idx_major))) != len(idx_major):
            raise DualTreeError("FATAL: sequence ids not unique (in major cn file). Exiting.")

        if len(list(set(idx_minor))) != len(idx_minor):
            raise DualTreeError("FATAL: sequence ids not unique (in minor cn file). Exiting.")
        
        if sum([seqid not in idx_minor for seqid in idx_major]): ## list not identical
            raise DualTreeError("FATAL: sequence identifiers differ in major and minor cn files. Exiting.")
        
        for cur_major in seqs_major:
            cur_minor = seqs_minor[idx_minor.index(cur_major.id)]
            
            ## create FST and add states as many as sequence long + 1
            myfst = fst.fst.Fst()
            myfst.add_state(is_final=False)
            myfst.add_states(len(cur_major.seq), is_final=False)
            myfst.states[-1].is_final=True
            
            ## add transitions, input symbol is the major CN, output symbol the minor
            ## if major and minor are not identical add a flipped transition as well
            seqlen = len(cur_major.seq)
            is_chrbreak = numpy.repeat(False, seqlen)
            for i in range(0, seqlen):
                if cur_major.seq[i]=='X': is_chrbreak[i] = True
                
            for i in range(0, seqlen):
                ilabel = cur_major.seq[i]
                olabel = cur_minor.seq[i]
                
                myfst.add_transition((i, i+1, ilabel, olabel, 0))
                
                if self.fuzzy and not is_chrbreak[i]: ## add same transition one to the left and one to the right
                    if i > 0 and not is_chrbreak[i-1]: myfst.add_transition((i-1, i, ilabel, olabel, 0.1))
                    if i < (len(cur_major.seq)-1) and not is_chrbreak[i+1]: myfst.add_transition((i+1, i+2, ilabel, olabel, 0))
                
                if ilabel != olabel: ## add flipped transition as well
                    myfst.add_transition((i, i+1, olabel, ilabel, 0))
                    if self.fuzzy and not is_chrbreak[i]: ## add same transition one to the left and one to the right
                        if i > 0 and not is_chrbreak[i-1]: myfst.add_transition((i-1, i, olabel, ilabel, 0.1))
                        if i < (len(cur_major.seq)-1) and not is_chrbreak[i+1]: myfst.add_transition((i+1, i+2, olabel, ilabel, 0))

            label = cur_major.id.replace("/", "_") ## filenames mustn't contain "/"            
            textFSTs.append((label, myfst))
                
        return textFSTs

class ModuleSequencesAsPushdownAcceptors(object):
    PAREN1_OPEN = "("
    PAREN2_OPEN = "["
    PAREN3_OPEN = "{"
    PAREN1_CLOSE= ")"
    PAREN2_CLOSE = "]"
    PAREN3_CLOSE = "}"
    SEPARATOR = "X"

    """ Sequence module that compiles sequences as PDTs """
    def __init__(self, container, input_format, diploid):
        ## input
        self.major_cn_file = container.app.major_cn_file
        self.minor_cn_file = container.app.minor_cn_file
        
        ## output
        self.results = container.computation_results
                
        ## environment
        self.working_dir = container.app.working_dir
        
        ## options
        self.input_format = input_format
        self.diploid = diploid
        
        ## tools
        self.cnvtools = container.app.cnvtools
        self.log = container.app.log


    def run(self):    
        ## step 1: turn major and minor CN files into combined FSAs
        fst_name_tuples = zip(*self._create_pdts_from_cn_files())

        if not fst_name_tuples:
            return
        
        filenames = fst_name_tuples[0]
        textFSTs = fst_name_tuples[1]

        for filename in filenames:
            output_path = "%s/%s.fst" % (self.working_dir, filename)
            if os.path.exists(output_path):
                self.log.writeln("Warning! File %s.fst already exists! Replacing..." % filename)
            with open(output_path, "w") as fd_out:
                fd_out.write(str(textFSTs[filenames.index(filename)]))

        ## step 1b: identify the diploid
        try:
            self.results.diploid = self.cnvtools.identify_diploid(self.diploid)
        except CnvToolsError as ex:
            self.results.diploid = None
            self.log.writeln("Warning: " + ex.message)        
        
        ## step 2: compile the FSAs
        binaryFSTs = [self.cnvtools.bcompile(f, acceptor=False) for f in textFSTs]

        for i in range(0, len(filenames)):
            with open("%s/%s.bin" % (self.working_dir, filenames[i]), "wb") as fd_bin:
                fd_bin.write(binaryFSTs[i])

        self.results.files = (filenames, filenames)
                
    def _create_pdts_from_cn_files(self):
        """ turns the major and minor cn files into a pushdown automaton in which the two sequences are separated by the
        separator char (typically "X").
        Returns a list of (filename, fstobject) tuples """
        
        textFSTs = list()
        
        with open(self.major_cn_file, "r") as fd_major:
            seqs_major = [record for record in Bio.SeqIO.parse(fd_major, self.input_format)]
            idx_major = [s.id for s in seqs_major]
            
        with open(self.minor_cn_file, "r") as fd_minor:
            seqs_minor = [record for record in Bio.SeqIO.parse(fd_minor, self.input_format)]
            idx_minor = [s.id for s in seqs_minor]

        if len(list(set(idx_major))) != len(idx_major):
            raise DualTreeError("FATAL: sequence ids not unique (in major cn file). Exiting.")

        if len(list(set(idx_minor))) != len(idx_minor):
            raise DualTreeError("FATAL: sequence ids not unique (in minor cn file). Exiting.")
        
        if sum([seqid not in idx_minor for seqid in idx_major]): ## list not identical
            raise DualTreeError("FATAL: sequence identifiers differ in major and minor cn files. Exiting.")
        
        for cur_major in seqs_major:
            cur_minor = seqs_minor[idx_minor.index(cur_major.id)]
            
            ## TODO: implement pdt construction!

            ## create FST and add states as many as sequence long + 1
            myfst = fst.fst.Fst()
            startState = myfst.add_state(is_final=False)

            seqlen = len(cur_major.seq) 

            ## first pass
            currentState = startState
            for i in range(0, seqlen):
                ilabel = cur_major.seq[i]
                olabel = cur_minor.seq[i]
                
                if ilabel == olabel: ## simply add state and single transition
                    newState = myfst.add_state(is_final=False)
                    myfst.add_transition((currentState,  newState, ilabel, ilabel, 0))
                    currentState=newState
                else: ## add seperate symbol transitions and stack transitions
                    iState = myfst.add_state(is_final=False)
                    oState = myfst.add_state(is_final=False)
                    joinState = myfst.add_state(is_final=False)
                    myfst.add_transition((currentState,  iState, ilabel, ilabel, 0))
                    myfst.add_transition((currentState,  oState, olabel, olabel, 0))
                    myfst.add_transition((iState,  joinState, self.PAREN1_OPEN, self.PAREN1_OPEN, 0))
                    myfst.add_transition((oState,  joinState, self.PAREN2_OPEN, self.PAREN2_OPEN, 0))
                    currentState = joinState

            ## add separator
            sepState = myfst.add_state(is_final=False)
            myfst.add_transition((currentState,  sepState, self.SEPARATOR, self.SEPARATOR, 0))
            currentState = sepState

            ## second pass
            for i in range(seqlen-1, -1, -1):
                ilabel = cur_minor.seq[i]
                olabel = cur_major.seq[i]
                
                if ilabel == olabel: ## simply add state and single transition
                    newState = myfst.add_state(is_final=False)
                    myfst.add_transition((currentState,  newState, ilabel, ilabel, 0))
                    currentState=newState
                else: ## add seperate symbol transitions and stack transitions
                    iState = myfst.add_state(is_final=False)
                    oState = myfst.add_state(is_final=False)
                    joinState = myfst.add_state(is_final=False)
                    myfst.add_transition((currentState,  iState, ilabel, ilabel, 0))
                    myfst.add_transition((currentState,  oState, olabel, olabel, 0))
                    myfst.add_transition((iState,  joinState, self.PAREN1_CLOSE, self.PAREN1_CLOSE, 0))
                    myfst.add_transition((oState,  joinState, self.PAREN2_CLOSE, self.PAREN2_CLOSE, 0))
                    currentState = joinState


            currentState.is_final=True
            
            label = cur_major.id.replace("/", "_") ## filenames mustn't contain "/"            
            textFSTs.append((label, myfst))
                
        return textFSTs

class ModuleSequencesAsSumOfMajorAndMinor(object):
    """ Sequence module that compiles sequences as the sum of major and minor """
    
    def __init__(self, container, input_format, diploid):
        ## input
        self.major_cn_file = container.app.major_cn_file
        self.minor_cn_file = container.app.minor_cn_file
        
        ## output
        self.results = container.computation_results
                
        ## environment
        self.working_dir = container.app.working_dir
        
        ## options
        self.input_format = input_format
        self.diploid = diploid
        
        ## tools
        self.cnvtools = container.app.cnvtools
        self.log = container.app.log

    def run(self):    
        ## step 1: turn major and minor CN files into summed files
        
        fst_name_tuples = zip(*self._sum_sequences())

        if not fst_name_tuples:
            return
        
        filenames = fst_name_tuples[0]
        textFSTs = fst_name_tuples[1]

        for filename in filenames:
            output_path = "%s/%s.fst" % (self.working_dir, filename)
            if os.path.exists(output_path):
                self.log.writeln("Warning! File %s.fst already exists! Replacing..." % filename)
            with open(output_path, "w") as fd_out:
                fd_out.write(str(textFSTs[filenames.index(filename)]))

        ## step 1b: resolve the diploid
        try:
            self.results.diploid = self.cnvtools.identify_diploid(self.diploid)
        except CnvToolsError as ex:
            self.results.diploid = None
            self.log.writeln("Warning: " + ex.message)
        
        ## step 2: compile the FSAs
        binaryFSTs = [self.cnvtools.bcompile(f, acceptor=True) for f in textFSTs]

        for i in range(0, len(filenames)):
            with open("%s/%s.bin" % (self.working_dir, filenames[i]), "wb") as fd_bin:
                fd_bin.write(binaryFSTs[i])

        self.results.files = (filenames, filenames)

    def _sum_sequences(self):
        textFSTs = list()
        
        with open(self.major_cn_file, "r") as fd_major:
            seqs_major = [record for record in Bio.SeqIO.parse(fd_major, self.input_format)]
            idx_major = [s.id for s in seqs_major]
            
        with open(self.minor_cn_file, "r") as fd_minor:
            seqs_minor = [record for record in Bio.SeqIO.parse(fd_minor, self.input_format)]
            idx_minor = [s.id for s in seqs_minor]

        if len(list(set(idx_major))) != len(idx_major):
            raise DualTreeError("FATAL: sequence ids not unique (in major cn file). Exiting.")

        if len(list(set(idx_minor))) != len(idx_minor):
            raise DualTreeError("FATAL: sequence ids not unique (in minor cn file). Exiting.")
        
        if sum([seqid not in idx_minor for seqid in idx_major]): ## list not identical
            raise DualTreeError("FATAL: sequence identifiers differ in major and minor cn files. Exiting.")
        
        for cur_major in seqs_major:
            cur_minor = seqs_minor[idx_minor.index(cur_major.id)]
            
            text_sum = self.cnvtools.sum_text_sequences(cur_major, cur_minor)
            
            fst_sum = FSTFactory.create_fixed_length_hmm_from_sequences([text_sum,], ALPHABET, pseudo_counts=0)
            
            label = cur_major.id.replace("/", "_") ## filenames mustn't contain "/"            
            textFSTs.append((label, fst_sum))
                
        return textFSTs
            
        


class ModuleDistancesResolveAllelesPDT(object):
    """ Computes distances from dual acceptors by resolving the alleles first and
    adding the distance matrices. Uses the iterative version of the solver for the
    Fermat-Weber problem based on PDTs to resolve the alleles. """

    def __init__(self, container, search_radius=1):
        ## input
        self.files = None
        self.diploid = None
                
        ## output
        self.results = container.computation_results
                
        ## environment
        self.working_dir = container.app.working_dir
        self.results_dir = container.app.results_dir
        
        ## options
        self.search_radius = search_radius
        
        ## tools
        self.aligner_dual_asymm = container.app.aligner_dual_asymm
        self.aligner_symm = container.app.aligner_symm
        self.aligner_dual_symm = container.app.aligner_dual_symm
        self.aligner_asymm_ls = container.app.aligner_asymm_ls
        self.aligner_asymm_nls = container.app.aligner_asymm_nls
        self.cnvtools = container.app.cnvtools
        self.log = container.app.log
        
    def run(self):
        ## update input
        self.files = self.results.files
        self.diploid = self.results.diploid

        nseqs = len(self.files[0])
        binsize = 3
        if nseqs < 3:
            raise DualTreeError("Can't compute center from less then 3 sequences.")
        if not self.diploid:
            raise DualTreeError("Distance module hasn't received a diploid!")
        

        center = self._find_fermat_sequence()

        center_filename = "center_final"

        with open("%s/%s.bin" % (self.working_dir, center_filename), "wb") as fd_center:
            fd_center.write(center)
        
        ## align center back to individual files
        def resolve_alleles_pdt(seq):
            result = self.aligner_asymm_nls.find_closest_target_pdt(center_filename, seq)
            return result
            
        sequencesA = []
        sequencesB = []
        final_sequences = [resolve_alleles_pdt(seq) for seq in self.files[0]]

        ## now extract the two alleles from the sequence
        text_sequences = [self.cnvtools.get_sequences(seq)[0] for seq in final_sequences]
        for index, seq in enumerate(text_sequences):
            splitstring = seq.split(ModuleSequencesAsPushdownAcceptors.SEPARATOR)
            assert(len(splitstring)==2)
            alleleA = splitstring[0]
            alleleB = splitstring[1][::-1] ## invert because of the way context-free grammars are evaluated (inside-out)
            fstA = fst.factory.FSTFactory.create_fixed_length_hmm_from_sequences([alleleA], ALPHABET, 0)
            fstB = fst.factory.FSTFactory.create_fixed_length_hmm_from_sequences([alleleB], ALPHABET, 0)
            filenameA = self.files[0][index] + "_A"
            filenameB = self.files[0][index] + "_B"
            with open("%s/%s.bin" % (self.working_dir, filenameA), "wb") as fdA:
                fdA.write(self.cnvtools.bcompile(fstA, acceptor=True))
            with open("%s/%s.bin" % (self.working_dir, filenameB), "wb") as fdB:
                fdB.write(self.cnvtools.bcompile(fstB, acceptor=True))
            sequencesA.append(filenameA)
            sequencesB.append(filenameB)
        
        ## build sums for total CN files;
        ## only first path is taken
        binaries_sum = [self.cnvtools.sum_sequences(fst1, fst2) for fst1, fst2 in zip(sequencesA, sequencesB)]
        
        for idx in range(0, len(binaries_sum)):
            with open("%s/%s_totalCN.bin" % (self.working_dir, self.files[0][idx]), "wb") as fd:
                fd.write(str(binaries_sum[idx]))
        
        self.results.sequencesA = (sequencesA, self.files[1]) ## same order as original files
        self.results.sequencesB = (sequencesB, self.files[1])
    
        ## step 4: run the algorithm
        distancesA = self.aligner_symm.align_pairwise(sequencesA)
        distancesB = self.aligner_symm.align_pairwise(sequencesB)    
        distances = distancesA + distancesB
         
        with open(self.results_dir + "/" + DISTANCE_FILENAME_A, "w") as fd_distance:
            fd_distance.writelines(cnvphylo.biotools.to_phylip_format(distancesA, self.files[1], sort=True))
        with open(self.results_dir + "/" + DISTANCE_FILENAME_B, "w") as fd_distance:
            fd_distance.writelines(cnvphylo.biotools.to_phylip_format(distancesB, self.files[1], sort=True))
        with open(self.results_dir + "/" + DISTANCE_FILENAME_PAIRWISE, "w") as fd_distance:
            fd_distance.writelines(cnvphylo.biotools.to_phylip_format(distances, self.files[1], sort=True))

        self.results.distance_matrix_pairwise = (distances, self.files[1])

    def _find_fermat_sequence2(self):
        ## first project sequences
        composed_sequences = [self.aligner_asymm_nls.projectPDT(
                                    s, minimize=True, from_right=True) 
                                for s in self.files[0]]
        
        ## compute pairwise distances
        #distmat = numpy.zeros((len(self.files[0]), len(self.files[0])))
        #for i in range(len(self.files[0])):
        #    for j in range(i+1, len(self.files[0])):
        #        val = self.cnvtools.bshortestdistance( self.cnvtools.bshortestpath_pdt( self.cnvtools.bmass_intersect_quick_pdt([composed_sequences[i], composed_sequences[j]]) ) )[0][1]
        #        distmat[i,j] = distmat[j,i] = val

        #kernmat = numpy.exp(-distmat)
        #Ksum = kernmat.sum()
        #Krowsums = kernmat.sum(1)
        #n = kernmat.shape[0]
        #distToCenter = numpy.zeros(n)
        #for i in range(n):
        #    distToCenter[i] = kernmat[i,i] - 2.0/n * Krowsums[i] + 1.0/n**2 * Ksum
        
        ##choice = numpy.argsort(distToCenter)[0:3]
        choice = [2,3,25]

        ## align to diploid
        ##diploid_p = self.aligner_asymm_nls.projectPDT(self.diploid, minimize=True, from_right=True)
        sp = self.cnvtools.bshortestpath_pdt(self.cnvtools.bmass_intersect_quick_pdt([composed_sequences[choice[0]], composed_sequences[choice[1]], composed_sequences[choice[2]]]))

        center = self.cnvtools.bdetmin(self.cnvtools.bmap(sp, map_type="rmweight"), rmepsilon=True)

        with tempfile.NamedTemporaryFile(delete=False) as fd_tmp:
            fd_tmp.write(center)

        distances = self._determine_distance_to_others(center, composed_sequences)
        sd = sum(distances)
        self.log.is_logging = True
        self.log.write("(%d,%d):%.2f.." % (i,j,sd)) 

        self.log.writeln("done!")
        return center

    def _find_fermat_sequence(self):
        
        ## first project sequences
        composed_sequences = [self.aligner_asymm_nls.projectPDT(
                                    s, minimize=True, from_right=True) 
                                for s in self.files[0]]

        ## generate initial candidate sequence
        candidate = tempfile.NamedTemporaryFile(delete=False).name
        shutil.copy("%s/%s.bin" % (self.working_dir, self.diploid), candidate)
        
        maxit = 1000
        it = 0
        self.log.write("Searching for Fermat point...")
        
        distances = self._determine_distance_to_others(candidate, composed_sequences)
        order = sorted(range(len(distances)), key=distances.__getitem__)
        i = order[0]
        j = order[1]
        sd = sum(distances)
        self.log.write("(%d,%d):%.2f.." % (i,j,sd)) 

        index_combinations = [(a,b) for a in range(0,len(composed_sequences)) for b in range(a+1,len(composed_sequences))]
        index_combinations.remove((min(i,j), max(i,j)))
                
        while len(index_combinations)>0:
            ## now find next i,j pair
            order = sorted(range(len(distances)), key=distances.__getitem__)
            possible_index_combinations = [(min(order[a],order[b]), max(order[a],order[b])) for a in range(0,len(order)) for b in range(a+1,len(order))]
            for (i,j) in possible_index_combinations:
                try:
                    index_combinations.index((i,j))
                    break
                except ValueError:
                    pass

            self.log.is_logging=False
            index_combinations.remove((min(i,j), max(i,j)))
            new_candidate = self._generate_new_candidate(candidate, composed_sequences[i], composed_sequences[j])
            distances = self._determine_distance_to_others(new_candidate, composed_sequences, max_distance=sd)
            sd_new = sum(distances)
            self.log.is_logging = True
            if sd < 0 or sd_new <= sd: ## first iteration or still improving
                candidate = new_candidate
                sd = sd_new
                self.log.write("(%d,%d):%.2f.." % (i,j,sd_new)) 
            else:
                self.log.write("[(%d,%d):%.2f].." % (i,j,sd_new))
                ##self.log.write(".")

            
        self.log.writeln("done!")
        center = self.cnvtools.bshortestpath(candidate) ## choose arbitrary center out of optimal solutions
        return center

    def _generate_new_candidate(self, candidate, seq1, seq2):        
        extra = self.aligner_asymm_nls.projectPDT(candidate, minimize=True, from_right=True, rmweights=True)
        intersect = self.cnvtools.bmass_intersect_quick_pdt([extra, seq1, seq2], prune_weight=-1)
        center = self.cnvtools.bmap(self.cnvtools.bdetmin(self.cnvtools.bshortestpath_pdt(intersect), rmepsilon=True), map_type="rmweight")
        with tempfile.NamedTemporaryFile(delete=False) as fd_tmp:
            fd_tmp.write(center)
        
        return fd_tmp.name

    def _determine_distance_to_others(self, candidate, others, max_distance=0):
        is_logging = self.log.is_logging
        self.log.is_logging=False
        distances = []
        distsum = 0
        for file in others:
            if (max_distance > 0) and (distsum > max_distance):
                val = float("inf")
            else:
                sorted = self.cnvtools.barcsort(candidate, sort_type="olabel")
                composed = self.cnvtools.bcompose_pdt(sorted, file, left_pdt=False)
                sp = self.cnvtools.bdetmin(self.cnvtools.bshortestpath_pdt(composed), True)
                val = self.cnvtools.bshortestdistance(sp, reverse=True)[0][1]

            distances.append(val)
            distsum += val
        
        self.log.is_logging = is_logging
        return distances


class ModuleDistancesResolveAlleles(object):
    """ Computes distances from dual acceptors by resolving the alleles first and
    adding the distance matrices. Uses the iterative version of the solver for the
    Fermat-Weber problem to resolve the alleles. That's the standard approach currently. """
    
    def __init__(self, container, search_radius=1):
        ## input
        self.files = None
        self.diploid = None
                
        ## output
        self.results = container.computation_results
                
        ## environment
        self.working_dir = container.app.working_dir
        self.results_dir = container.app.results_dir
        
        ## options
        self.search_radius = search_radius
        
        ## tools
        self.aligner_dual_asymm = container.app.aligner_dual_asymm
        self.aligner_symm = container.app.aligner_symm
        self.aligner_dual_symm = container.app.aligner_dual_symm
        self.aligner_asymm_ls = container.app.aligner_asymm_ls
        self.aligner_asymm_nls = container.app.aligner_asymm_nls
        self.cnvtools = container.app.cnvtools
        self.log = container.app.log
        
    def run(self):
        ## update input
        self.files = self.results.files
        self.diploid = self.results.diploid

        nseqs = len(self.files[0])
        binsize = 3
        if nseqs < 3:
            raise DualTreeError("Can't compute center from less then 3 sequences.")
        if not self.diploid:
            ## need to make our own
            ## determine length of sequences
            algo = self.cnvtools.run_path_depth_first_search(self.files[0][0])
            seq = "1" * len(algo.get_paths().next()) ## repeat 1 length times
            diploid = fst.factory.FSTFactory.create_fixed_length_hmm_from_sequences([seq,] ,ALPHABET, pseudo_counts=0)
            diploid = self.cnvtools.bcompile(diploid, acceptor=True)
            encodedDiploid = self.cnvtools.bdetmin( self.cnvtools.bencode(diploid, DUAL_CODEX, reuse_codex=True) )
            with open("%s/diploid.bin" % self.working_dir, "wb") as fd:
                fd.write(encodedDiploid)
                self.diploid = "diploid" 
            ##raise DualTreeError("Distance module hasn't received a diploid!")
        
        #######################################################################################################################################
        ## test: build distance matrix directly on PDTs
        
        #distances = self.aligner_symm.align_pairwise_pdt(self.files[0])
        #with open(self.results_dir + "/" + "pdtdistance.dist", "wb") as fd_distance:
        #    fd_distance.writelines(cnvphylo.biotools.to_phylip_format(distances, self.files[1], sort=True))

        #######################################################################################################################################
        ## first determine pruning thresholds and project sequences
        composed_sequences = [self.aligner_dual_asymm.project(
                                  s, minimize=True, from_right=True) 
                                  for s in self.files[0]]


        ## generate candidate sequence
        candidate = tempfile.NamedTemporaryFile(delete=False).name
        shutil.copy("%s/%s.bin" % (self.working_dir, self.diploid), candidate)
        
        maxit = 1000

        center_found = False
        it = 0
        self.log.write("Solving Fermat-Weber problem...")
        self.log.is_logging=False
        sd = -1
        radius = 1
        while it < maxit and not center_found:
            new_candidate, sd_new = self._find_center_fast(composed_sequences, candidate, search_radius=radius)
            self.log.is_logging=True
            self.log.write("%d(%d).." % (sd_new, radius))
            self.log.is_logging=False
            #dist = self.aligner_dual_symm.align_pair(candidate, new_candidate)
            if sd < 0 or sd_new < sd: ## first iteration or still improving
                candidate = new_candidate
                sd = sd_new
                radius = 1
            else: ## no improvement anymore
                ## increase search radius first
                if radius < self.search_radius:
                    radius += 1
                else:
                    center_found = True
            it += 1
            
        self.log.is_logging=True
        self.log.writeln("done!")
        center = self.cnvtools.bshortestpath(candidate) ## choose arbitrary center out of optimal solutions
        
        center_filename = "center_final"

        with open("%s/%s.bin" % (self.working_dir, center_filename), "wb") as fd_center:
            fd_center.write(center)
        
        ## align center back to individual files
        def resolve_alleles(seq):
            result = self.cnvtools.bdetmin(
            self.cnvtools.bmap( 
            self.cnvtools.bproject(
            self.aligner_dual_asymm.align_pair(center_filename, seq, shortest_path = True)
            , to_output=True)
            , map_type="rmweight")
            )

            final_name = seq + "_resolved"
            with open("%s/%s.bin" % (self.working_dir, final_name), "wb") as fd_final:
                fd_final.write(result)
            return final_name

        sequencesA = []
        sequencesB = []
        final_sequences = [resolve_alleles(seq) for seq in self.files[0]]

        ## now decode
        decoded_sequences = [self.cnvtools.encode_sequence(s, DUAL_CODEX, decode=True) for s in final_sequences]
        
        ## and project to gather the individual alleles
        sequencesA = [self.cnvtools.project_sequence(s, to_output=False, suffix="_A") for s in decoded_sequences]
        sequencesB = [self.cnvtools.project_sequence(s, to_output=True, suffix="_B") for s in decoded_sequences]
       
        ## build sums for total CN files;
        ## only first path is taken
        binaries_sum = [self.cnvtools.sum_sequences(fst1, fst2) for fst1, fst2 in zip(sequencesA, sequencesB)]
        
        for idx in range(0, len(binaries_sum)):
            with open("%s/%s_totalCN.bin" % (self.working_dir, self.files[0][idx]), "wb") as fd:
                fd.write(str(binaries_sum[idx]))
        
        self.results.sequencesA = (sequencesA, self.files[1]) ## same order as original files
        self.results.sequencesB = (sequencesB, self.files[1])
    
        ## step 4: run the algorithm
        distancesA = self.aligner_symm.align_pairwise(sequencesA)
        distancesB = self.aligner_symm.align_pairwise(sequencesB)    
        distances = distancesA + distancesB
         
        with open(self.results_dir + "/" + DISTANCE_FILENAME_A, "w") as fd_distance:
            fd_distance.writelines(cnvphylo.biotools.to_phylip_format(distancesA, self.files[1], sort=True))
        with open(self.results_dir + "/" + DISTANCE_FILENAME_B, "w") as fd_distance:
            fd_distance.writelines(cnvphylo.biotools.to_phylip_format(distancesB, self.files[1], sort=True))
        with open(self.results_dir + "/" + DISTANCE_FILENAME_PAIRWISE, "w") as fd_distance:
            fd_distance.writelines(cnvphylo.biotools.to_phylip_format(distances, self.files[1], sort=True))

        self.results.distance_matrix_pairwise = (distances, self.files[1])

    def _find_center_fast(self, files, candidate=None, search_radius=2):        
        
            
        ## compose each with edit distance, project to output and intersect
        #composed_sequences = [self.aligner_dual_asymm.project(
        #                            s, detweight = thresholds[files.index(s)], minimize=True, from_right=True) 
        #                      for s in files]
        
      
        if candidate: 
            extra = self.aligner_dual_asymm.project(candidate, detweight=search_radius, 
                                                minimize=True, from_right=True, rmweights=True)
        else:
            self.log.writeln("No candidate!")
        
        
        filtered_sequences = [self.cnvtools.bmass_intersect_quick([extra, s], return_filename=True) for s in files]
        
        intersect = self.cnvtools.bmass_intersect_quick(filtered_sequences, prune_weight=-1)
        sd = self.cnvtools.bshortestdistance(intersect, reverse=True)[0][1]
        center = self.cnvtools.bmap( self.cnvtools.bprune(intersect, weight=0), map_type="rmweight" )

        with tempfile.NamedTemporaryFile(delete=False) as fd_tmp:
            fd_tmp.write(center)
        
        return (fd_tmp.name, sd)

class ModuleDistancesPDTDirect(object):
    """ Computes distances from PDTs directly """
    
    def __init__(self, container):
        ## input
        self.files = None
        self.diploid = None
                
        ## output
        self.results = container.computation_results
                
        ## environment
        self.working_dir = container.app.working_dir
        self.results_dir = container.app.results_dir
        
        ## tools
        self.aligner_symm = container.app.aligner_symm
        self.aligner_asymm_ls = container.app.aligner_asymm_ls
        self.aligner_asymm_nls = container.app.aligner_asymm_nls
        self.cnvtools = container.app.cnvtools
        self.log = container.app.log
        
    def run(self):
        ## update input
        self.files = self.results.files
        self.diploid = self.results.diploid

        nseqs = len(self.files[0])
        if nseqs < 3:
            raise DualTreeError("Can't compute center from less then 3 sequences.")
        #if not self.diploid:
        #    raise DualTreeError("Distance module hasn't received a diploid!")

        ## first project sequences
        composed_sequences = [self.aligner_asymm_nls.projectPDT(
                                    s, minimize=True, from_right=True) 
                                for s in self.files[0]]
        
        ## compute pairwise distances
        distmat = numpy.zeros((nseqs, nseqs))
        for i in range(nseqs-1):
            for j in range(i+1, nseqs):
                shortestPath = self.cnvtools.bdetmin( self.cnvtools.bshortestpath_pdt( self.cnvtools.bmass_intersect_quick_pdt([composed_sequences[i], composed_sequences[j]], detmin=False) ), rmepsilon=True)
                ##shortestPath = self.cnvtools.bshortestpath_pdt( self.cnvtools.bmass_intersect_quick_pdt([composed_sequences[i], composed_sequences[j]], detmin=False) )
                val = self.cnvtools.bshortestdistance( shortestPath, reverse=True )[0][1]
                self.log.writeln("Distance: %.2f" % val)
                distmat[i,j] = distmat[j,i] = val
    
        self.results.distance_matrix_pairwise = (distmat, self.files[1])

class ModuleDistancesDualDirect(object):
    """ Computes distances over the dual acceptors directly without resolving alleles """
    
    def __init__(self, container):
        ## input
        self.files = None
                
        ## output
        self.results = container.computation_results
                
        ## environment
        self.working_dir = container.app.working_dir
        self.results_dir = container.app.results_dir
        
        ## tools
        self.aligner_dual_symm = container.app.aligner_dual_symm
        self.aligner_dual_asymm = container.app.aligner_dual_asymm
        self.cnvtools = container.app.cnvtools
    
    def run(self):
        ## update input
        self.files = self.results.files
        
        distmat = self.aligner_dual_symm.align_pairwise(self.files[0])


        self.results.distance_matrix_pairwise = (distmat, self.files[1])

        with open(self.results_dir + "/" + DISTANCE_FILENAME_PAIRWISE, "w") as fd_distance:
            fd_distance.writelines(cnvphylo.biotools.to_phylip_format(distmat, self.files[1], sort=True))

class ModuleDistancesTotalCN(object):
    """ Computes distances over the total CN,i.e. major + minor """
    
    def __init__(self, container):
        ## input
        self.files = None
                
        ## output
        self.results = container.computation_results
                
        ## environment
        self.working_dir = container.app.working_dir
        self.results_dir = container.app.results_dir
        
        ## tools
        self.aligner_symm_xt = container.app.aligner_symm_xt
        self.cnvtools = container.app.cnvtools
    
    def run(self):
        ## update input
        self.files = self.results.files
        
        distances = self.aligner_symm_xt.align_pairwise(self.files[0])
        self.results.distance_matrix_pairwise = (distances, self.files[1])

        with open(self.results_dir + "/" + DISTANCE_FILENAME_PAIRWISE, "w") as fd_distance:
            fd_distance.writelines(cnvphylo.biotools.to_phylip_format(distances, self.files[1], sort=True))
        
class ModuleTreeNeighbourJoining(object):
    def __init__(self, container):
        ## input
        self.distance_matrix_pairwise = container.computation_results.distance_matrix_pairwise
        
        ## output
        self.results = container.computation_results
        
        ## environment
        self.working_dir = container.app.working_dir
        self.results_dir = container.app.results_dir

        ## tools
        self.log = container.app.log
        self.cnvtools = container.app.cnvtools
        
    def run(self):
        """ build tree """
        
        ## update input
        self.distance_matrix_pairwise = self.results.distance_matrix_pairwise
      
        ## initialize tree
        neighbour = cnvphylo.trees.NeighbourJoining(self.distance_matrix_pairwise[0], 
                                                    self.distance_matrix_pairwise[1], logger=self.log)
        self.cnvtools.write_tree_files(neighbour.tree, NJ_TREE_BASENAME, output_dir = self.results_dir)
        self.results.tree = neighbour.tree
        
         
class ModuleAncestorsPerAllele(object):
    def __init__(self, container, use_alternative_reconstruction):
        ## input
        self.tree = container.computation_results.tree
        self.sequencesA = container.computation_results.sequencesA
        self.sequencesB = container.computation_results.sequencesB
        self.distance_matrix_pairwise = container.computation_results.distance_matrix_pairwise
        self.diploid = container.computation_results.diploid
        
        ## output
        self.results = container.computation_results
        
        ## environment
        self.working_dir = container.app.working_dir
        self.results_dir = container.app.results_dir

        ## options
        self.alternative_reconstruction = use_alternative_reconstruction

        ## tools
        self.log = container.app.log
        self.cnvtools = container.app.cnvtools
        self.aligner_symm = container.app.aligner_symm
        self.aligner_asymm = container.app.aligner_asymm_ls
        self.NodeInfo = collections.namedtuple("NodeInfo", ["approx_full", "approx_split", "exact", "estimate"])
        
    def run(self):
        """ second half of the calculation, reconstruct the ancestors for both alleles """
        ## update input
        self.tree = self.results.tree
        self.sequencesA = self.results.sequencesA
        self.sequencesB = self.results.sequencesB
        self.distance_matrix_pairwise = self.results.distance_matrix_pairwise
        self.diploid = self.results.diploid
        

        if not self.tree:
#            ## initialize tree
            #neighbour = cnvphylo.trees.NeighbourJoining(self.distance_matrix_pairwise[0], 
            #                                            self.distance_matrix_pairwise[1], logger=self.log)
            #self.cnvtools.write_tree_files(neighbour.tree, NJ_TREE_BASENAME, output_dir = self.results_dir)
            #self.tree = neighbour.tree
            raise DualTreeError("No tree reconstructed! Can't infer ancestors!")
        
        self.log.writeln("######### BEGIN Ancestor reconstruction ############")
        if self.alternative_reconstruction:
            self.log.writeln("Using alternative ancestor reconstruction routine")
            treeA, int_seqsA, int_lblsA = self._reconstruct_ancestors_full_likelihood(self.tree, self.sequencesA, suffix="_A")
            treeB, int_seqsB, int_lblsB = self._reconstruct_ancestors_full_likelihood(self.tree, self.sequencesB, suffix="_B")
        else:
            treeA, int_seqsA, int_lblsA = self._reconstruct_ancestors(self.tree, self.sequencesA, suffix="_A")
            treeB, int_seqsB, int_lblsB = self._reconstruct_ancestors(self.tree, self.sequencesB, suffix="_B")
        self.cnvtools.write_tree_files(treeA, TREE_FILENAME_A, output_dir = self.results_dir)
        self.cnvtools.write_tree_files(treeB, TREE_FILENAME_B, output_dir = self.results_dir)
        
        self.log.writeln("######### END Ancestor reconstruction ############")

        ## now combine the trees
        combined_tree = TreeTools.combine_trees(treeA, treeB)
        self.cnvtools.write_tree_files(combined_tree, TREE_FILENAME_COMBINED, output_dir = self.results_dir)
        self.results.final_tree = combined_tree
        
        ## now sum the profiles to retrieve the totalCN profiles
        summed = [self.cnvtools.sum_sequences(a, b) for a, b in zip(int_seqsA, int_seqsB)]
        for label in int_lblsA:
            with open("%s/%s_totalCN.bin" % (self.working_dir, label), "w") as fd:
                fd.write(summed[int_lblsA.index(label)])

    def _reconstruct_ancestors(self, tree, sequences, suffix=""):
        """ main reconstruction routine """
        
        def resolve_subtrees(label1, label2):
            """ resolves the subtrees and finalizes the two sequence sets """
        
            ## finalize it
            ambiguity_left, ambiguity_right, txtseq_left, txtseq_right = _finalize_pair_profile(label1, label2)
      
            rec_left = Bio.SeqRecord.SeqRecord(Bio.Seq.Seq(data=".", alphabet=None),
                   id=label1+suffix, name=suffix.strip("_"),
                   description=txtseq_left)

            rec_right = Bio.SeqRecord.SeqRecord(Bio.Seq.Seq(".", None),
                   id=label2+suffix, name=suffix.strip("_"),
                   description=txtseq_right)
            
            ## calculate backward distances
            clade_left = label_clade_map[label1]
            clade_right = label_clade_map[label2]
                    
            clade_left.confidences.append(Bio.Phylo.PhyloXML.Confidence(ambiguity_left, type="ambiguity"))
            clade_right.confidences.append(Bio.Phylo.PhyloXML.Confidence(ambiguity_right, type="ambiguity"))
                    
            clade_left.sequences.append(Bio.Phylo.PhyloXML.Sequence.from_seqrecord(rec_left))
            clade_right.sequences.append(Bio.Phylo.PhyloXML.Sequence.from_seqrecord(rec_right))
                                    
            if len(clade_left.clades):
                backward_files_left = [lsm[clade.name] for clade in clade_left.clades]
                backward_distances_left = [self.aligner_symm.align_pair(lsm[label1], target) for target in backward_files_left]
                for idx in range(0, len(backward_distances_left)):
                    clade_left.clades[idx].branch_length = backward_distances_left[idx]
                    self.log.writeln("Adding branch length %.4f for branch %s" % (backward_distances_left[idx], clade_left.clades[idx].name))
            if len(clade_right.clades):
                backward_files_right = [lsm[clade.name] for clade in clade_right.clades]
                backward_distances_right = [self.aligner_symm.align_pair(lsm[label2], target) for target in backward_files_right]
                for idx in range(0, len(backward_distances_right)):
                    clade_right.clades[idx].branch_length = backward_distances_right[idx]
                    self.log.writeln("Adding branch length %.4f for branch %s" % (backward_distances_right[idx], clade_right.clades[idx].name))
        ## end join_and_resolve_subtrees
        
        ## join pair
        def join_pair(label1, label2, new_filename):
            """ joins two sequences by composition with edit distance and intersect """
            
            final_left = lsm[label1]
            final_right = lsm[label2]
            
            left_edit = self.aligner_asymm.project(final_left, minimize=True, lazy=True, from_right=True)
            right_edit = self.aligner_asymm.project(final_right, minimize=True, lazy=True, from_right=True)
            
            self.cnvtools.mass_intersect_quick([left_edit, right_edit], new_filename + suffix)
        
            lsm[new_filename] = new_filename + suffix
        ## end join pair

        def _finalize_pair_profile(label_left, label_right):
            """ aligns two sequences and projects the result to input and output to 
            finalize the sequences """
    
            def _to_hmm(inputfst):
                """ turns an acceptor in to a hmm and returns both the binary hmm and the 
                posterior decoding object """
                
                textual_fst = self.cnvtools.bprint(inputfst)
            
                ## now convert to position specific HMM
                self.log.write("Parsing input FST...")
                reader = fst.io.OpenFstTextReader(StringIO.StringIO(textual_fst))
                fstobj = reader.create_fst()
                self.log.writeln("done!")
    
                self.log.write("Running Posterior Decoding...")
                algo = fst.algos.PosteriorDecodingCountDP(fstobj)
                self.log.writeln("done!")
    
                myfst = fst.factory.FSTFactory.create_fixed_length_hmm_from_counts(algo.posterior)
                return (myfst, algo)
                
            def _to_count_matrix(algo):
                """ turns the counts returned from a posterior decoding run into a 
                count matrix for generating a sequence logo """    
            
                ## setup count matrix
                count_matrix = numpy.zeros((len(algo.posterior), len(ALPHABET)))
                for pos in range(0, len(algo.posterior)):
                    for char in ALPHABET:
                        try:
                            count = algo.posterior[pos][char]
                            #print "Position %d: character %s, %d times" % (pos, char, count)
                            count_matrix[pos, ALPHABET.index(char)] = count
                        except KeyError:
                            pass
                        
            
                ambiguity = numpy.sum(numpy.sum(count_matrix!=0, axis=1) != 1)
                
                return count_matrix, ambiguity
            
            ext = suffix + "_final"
            ambiguities = list()
            textseqs = list()
    
            file_left = lsm[label_left]
            file_right = lsm[label_right]
                                            
            alignment = self.cnvtools.bprune( 
                        self.aligner_symm.balign_pair_full(file_left, file_right), 
                        weight=0)
    
            ## left sequence first
            def _seq_iterator():
                yield (self.cnvtools.bproject(alignment), label_left) 
                yield (self.cnvtools.bproject(alignment, to_output=True), label_right)
             
            for projected, label in _seq_iterator(): ## for both left and right sequence 
                mapped = self.cnvtools.bmap(projected, map_type="rmweight")
                detmin = self.cnvtools.bdetmin(mapped)
                
                hmm, algo = _to_hmm(detmin)
                binhmm = self.cnvtools.bcompile(hmm, acceptor=True)
                
                filename = label + ext
                
                ## save the hmm
                with open("%s/%s.bin" % (self.working_dir, filename), "wb") as fd: 
                    fd.write(binhmm)

                ## now weight the ambiguous sequences in detmin by their position specific probabilities
                with tempfile.NamedTemporaryFile(delete=False) as fd_temp:
                    fd_temp.write(detmin)

                detmin_weighted = self.cnvtools.bmass_intersect_quick([filename, fd_temp.name])
                os.unlink(fd_temp.name)
                
                ## and select our final sequence based on these probabilities
                estimate = self.cnvtools.bmap(
                            self.cnvtools.bshortestpath(detmin_weighted)
                            , map_type="rmweight")
                
                ## overwrite the file (previous the hmm) with this new estimate 
                with open("%s/%s.bin" % (self.working_dir, filename), "wb") as fd: 
                    fd.write(estimate)
                    
                txtestimate = self.cnvtools.bprint(estimate)
                dfs = fst.algos.PathDepthFirstSearchNew(
                        fst.io.OpenFstTextReader(StringIO.StringIO(txtestimate)).create_fst())
                
                txtseq = "".join([p.symbol_from for p in dfs.get_paths().next()])
                textseqs.append(txtseq)
                
                lsm[label] = filename
                
                countmat, ambiguity = _to_count_matrix(algo)
                ambiguities.append(ambiguity)
                
                with open(self.results_dir + "/" + label + ext + ".pdf", "wb") as fd_a:
                    self.cnvtools.write_sequence_logo(countmat, ALPHABET, fd_a, name=label+suffix)
    
            return (ambiguities[0], ambiguities[1], textseqs[0], textseqs[1]) 

        """"""
        ## main reconstruction routine starts here
        input_tree = Bio.Phylo.BaseTree.copy.deepcopy(tree)
        tmpsearch = [c for c in input_tree.find_clades(name=self.diploid)]
        if len(tmpsearch) == 0:
            self.log.writeln("ERROR: no diploid root found!")
            sys.exit(1)
        else:
            diploid = tmpsearch[0]
            root_path = input_tree.get_path(diploid)[::-1]
            if len(root_path)>1:
                new_root = root_path[1]
                self.log.writeln("Rooting with " + new_root.name)
                input_tree.root_with_outgroup(new_root)
            else:
                ## if the root path is of length one, the node immediately
                ## before the diploid is already the root => do nothing
                pass
            
            input_tree.root.clades.remove(diploid)            
        
        ## setup label sequence map
        lsm = dict(zip(*sequences[::-1])) ## label-sequence-map
                
        ## make sure diploid is first
        remaining_labels = list(sequences[1]) ## mutable copy 
        remaining_labels.remove(self.diploid)
        remaining_labels = [self.diploid, ] + remaining_labels
        nseqs = len(remaining_labels)
        
        internal_nodes = input_tree.get_nonterminals(order="level")[::-1]
        self.log.writeln("Internal node order: " + " -> ".join([n.name for n in internal_nodes]))
        
        tree = Bio.Phylo.PhyloXML.Phylogeny()
        label_clade_map = dict()
        for s in lsm:
            label_clade_map[s] = Bio.Phylo.PhyloXML.Clade(name=s)
        
        internal_count = 0

        
        while len(remaining_labels)>2:
            ## find pair
            label_left = internal_nodes[internal_count].clades[0].name
            label_right = internal_nodes[internal_count].clades[1].name
    
            #(final_a, final_b) = resolve_subtrees(label_a, label_b)
            resolve_subtrees(label_left, label_right)
            
            joined_name = internal_nodes[internal_count].name
            join_pair(label_left, label_right, joined_name)
            internal_count += 1
            label_clade_map[joined_name] = Bio.Phylo.PhyloXML.Clade(name=joined_name, 
                                                                   clades = [label_clade_map[label_left], 
                                                                             label_clade_map[label_right]])
        
            ## remove pair from sequence list and distance matrix
            remaining_labels.remove(label_left)
            remaining_labels.remove(label_right)
            
            ## add new sequence to sequence list and distance matrix
            if internal_count < (nseqs-2):
                remaining_labels.append(joined_name)
            
            ## rinse and repeat
            self.log.writeln(remaining_labels)

        ## final pair
        label_a = joined_name
        label_b = remaining_labels[0]
        assert label_b == self.diploid
        
        resolve_subtrees(label_a, label_b)
        
        last_distance = self.aligner_symm.align_pair(lsm[label_a], lsm[label_b])
        
        label_clade_map[label_a].branch_length = 0
        label_clade_map[label_b].branch_length = last_distance
        label_clade_map[label_a].clades.append(label_clade_map[label_b])
        tree.root = label_clade_map[label_a]
    
        internal_labels = [c.name for c in internal_nodes]
        internal_sequences = [lsm[l] for l in internal_labels]
        return (tree, internal_sequences, internal_labels)

    def _reconstruct_ancestors_full_likelihood(self, tree, sequences, suffix=""):
        """ main reconstruction routine 
        two steps, first walk through the tree to get likelihood (=total edit cost), 
        than backtrack to get ancestors """

        input_tree = Bio.Phylo.BaseTree.copy.deepcopy(tree)
        tmpsearch = [c for c in input_tree.find_clades(name=self.diploid)]
        if len(tmpsearch) == 0:
            self.log.writeln("ERROR: no diploid root found!")
            sys.exit(1)
        else:
            diploid = tmpsearch[0]
            root_path = input_tree.get_path(diploid)[::-1]
            if len(root_path)>1:
                new_root = root_path[1]
                self.log.writeln("Rooting with " + new_root.name)
                input_tree.root_with_outgroup(new_root)
            else:
                ## if the root path is of length one, the node immediately
                ## before the diploid is already the root => do nothing
                pass
            
            output_tree = Bio.Phylo.BaseTree.copy.deepcopy(input_tree)
            input_tree.root.clades.remove(diploid)            
        
        
                    
        ## setup label sequence map
        #label2seq = dict(zip(*sequences[::-1])) ## label-sequence-map
        label2seq = dict()
        for i in range(0, len(sequences[1])):
            label2seq[sequences[1][i]] = self.NodeInfo(approx_full=None, approx_split=None, 
                                                       exact=sequences[0][i], estimate=sequences[0][i])
                
        ## make sure diploid is first
        internal_nodes = input_tree.get_nonterminals(order="level")[::-1]
        self.log.writeln("Internal node order: " + " -> ".join([n.name for n in internal_nodes]))

        ## iterate through tree and build internal node distributions
        for intnode in internal_nodes:
            label_left = intnode.clades[0].name
            label_right = intnode.clades[1].name
        
            def _project(seq):
                """ composes with edit distance and projects to output,
                if seq object is iterable does this for each item and takes 
                the union of the output """
                
                result = None
                if seq.approx_split: ## list of approximation acceptors found
                    composed = [self.aligner_asymm.project(s, from_right=True, minimize=False) for s in seq.approx_split]
                    composed = [self.cnvtools.bprune(s, weight=6) for s in composed]
                    if len(composed) > 1:
                        result = self.cnvtools.bmulticommand(cnvphylo.cnvtools.COMMAND_UNION, 
                                                                 composed, 
                                                                 return_filename=True,
                                                                 detmin=False)
                    else:
                        result = composed[0]
                        
                else: ## e.g. terminal nodes
                    result = self.aligner_asymm.project(seq.exact, from_right=True)
#                    result = self.app.cnvtools.bprune(
#                            self.app.aligner_asymm.project(seq.exact, from_right=True, minimize=False), weight=7)
                return result
                    
            left_composed = _project(label2seq[label_left])
            right_composed = _project(label2seq[label_right])
             
            intersect = intnode.name + suffix + "_full"
            self.cnvtools.mass_intersect_quick((left_composed, right_composed), intersect, detmin=False)
            
                                                        
            ## Strategy 1: approximate the (exact) intersect by "sampling over the posterior"
            def _sample_over_posterior():
                nrepeats=1
                npaths_per_repeat=10
                self.log.write("Sampling over posterior...")
                self.log.is_logging=False
                approxes = [None] * nrepeats
                for i in range(0, nrepeats):
                    approxes[i] = self.cnvtools.bdetmin(
                      self.cnvtools.brandgenweighted(
                        self.cnvtools.bproject( 
                          self.aligner_asymm.balign_pair_full(label2seq[self.diploid].exact, intersect),
                        to_output=True),
                      npath=npaths_per_repeat)
                    )
                #approx = self.app.cnvtools.bmulticommand(cnvphylo.cnvtools.COMMAND_UNION, approxes, return_filename=True)
                self.log.is_logging=True                
                self.log.writeln("done!")
                return approxes

            ## Strategy 2: approximate the (exact) intersect by n-shortest paths
            def _nshortest_to_diploid():
                npaths_per_repeat=1000
                nrepeats=1
                self.log.write("Finding n-shortest paths to diploid...")
                self.log.is_logging=False
                approxes = [None] * nrepeats
                for i in range(0, nrepeats):
                    approxes[i] = self.cnvtools.bdetmin(
                      self.cnvtools.bshortestpath(
                        self.cnvtools.bproject( 
                          self.aligner_asymm.balign_pair_full(label2seq[self.diploid].exact, intersect),
                        to_output=True),
                      nshortest=npaths_per_repeat),
                    rmepsilon=True)
                self.log.is_logging=True                
                self.log.writeln("done!")
                return approxes

            ## Strategy 3: approximate the (exact) intersect by pruning
            def _prune_intersect():
                prune_weight=6
                self.log.write("Pruning intersect...")
                self.log.is_logging=False
                approxes = [None]
                approxes[0] = self.cnvtools.bprune(intersect, weight=prune_weight)
                self.log.is_logging=True                
                self.log.writeln("done!")
                return approxes

            #approx_tmp = _sample_over_posterior()
            #approx_tmp = _nshortest_to_diploid()
            approx_tmp = _prune_intersect()
            
            approx_split_filenames = ["%s_approx_%.2d" % (intersect, i) for i in range(0, len(approx_tmp))]
            for fn in approx_split_filenames:
                with open("%s/%s.bin" % (self.working_dir, fn), "w") as fd_approx:
                    fd_approx.write(approx_tmp[approx_split_filenames.index(fn)])
                
                #shutil.move(approx_tmp, "%s/%s.bin" % (self.app.working_dir, approx_filename))
            
            approx_full_filename = "%s_approx_full" % intersect            
            if len(approx_tmp) > 1:
                approx_full_tmp = self.cnvtools.bmulticommand(
                                cnvphylo.cnvtools.COMMAND_UNION, approx_split_filenames, return_filename=True)
                shutil.move(approx_full_tmp, "%s/%s.bin" % (self.working_dir, approx_full_filename))
            else:
                with open("%s/%s.bin" % (self.working_dir, approx_full_filename), "w") as fd:
                    fd.write(approx_tmp[0])
                
            label2seq[intnode.name] = self.NodeInfo(approx_full = approx_full_filename, 
                                                    approx_split = approx_split_filenames, 
                                                    exact = intersect, estimate=None)            

#            label2seq[intnode.name] = self.NodeInfo(approx_full = None, 
#                                                    approx_split = None, 
#                                                    exact = intersect, 
#                                                    estimate=None)            
            
        ## now backtrack, bc we don't have a P(root) we use P(root | diploid) instead 
        internal_nodes = output_tree.get_nonterminals(order="level")
        self.log.writeln("Internal node order: " + " -> ".join([n.name for n in internal_nodes]))
      
        previous = output_tree.find_clades(name=self.diploid).next()
        for intnode in internal_nodes:
            if not output_tree.root == intnode:
                path = output_tree.get_path(intnode)
                if len(path) == 1:
                    previous = output_tree.root
                else:
                    previous = path[-2]

            ## now align the previously found ancestor with the acceptor holding the distribution
            sp = self.aligner_asymm.align_pair(label2seq[previous.name].estimate, label2seq[intnode.name].exact, shortest_path=True)
            estimate = self.cnvtools.bmap(self.cnvtools.bproject(sp, to_output=True), 
                                              map_type="rmweight")

            estimate_name = "%s%s_final"  % (intnode.name, suffix)
            with open("%s/%s.bin" % (self.working_dir, estimate_name), "w") as fd: 
                fd.write(estimate)
            label2seq[intnode.name] = label2seq[intnode.name]._replace(estimate = estimate_name)
            
            distance = self.aligner_symm.align_pair(label2seq[previous.name].estimate, estimate_name)
            #previous.branch_length = distance
            intnode.branch_length = distance
            
            ## determine branch lengths of the external branches
            #external_nodes = [c for c in intnode.clades if c.is_terminal() and not c.name == DIPLOID_NAME]
            external_nodes = [c for c in intnode.clades if c.is_terminal()]
            for extnode in external_nodes:
                distance = self.aligner_symm.align_pair(label2seq[intnode.name].estimate, label2seq[extnode.name].estimate)
                extnode.branch_length = distance
                    
        internal_labels = [c.name for c in internal_nodes]
        internal_sequences = [label2seq[l].estimate for l in internal_labels]
        return (output_tree, internal_sequences, internal_labels)
    
    
class DualTreeMultichromeApp(object):
    """ proxy class for cnv inference on multiple chromosomes (or general files) """
    
    def __init__(self, cnvfiles, output_dir, options):
        """ constructor, expects a sequence of 3-tupels (label, major_cn_file, minor_cn_file) """
        
        self.log = commons.tools.log.Log(is_logging=options.verbose)
        self.cnvfiles = cnvfiles
        self.task_info = list()
        self.output_dir = output_dir
        self.cnvtools = CnvToolBox(CnvBaseConfig(output_dir, CNV_SYMBOLS_FILE, options.verbose, ALPHABET),
                                   self.log)
        self.options = options

        if not options.disable_threading:
            self.queue = Queue.Queue()
            for i in range(0, options.threads):
                t = DualTreeQueueWorker(self, output_dir, options, self.log)
                t.setDaemon(True)
                t.start()
            
        self.appl_cache = dict()
            
    def run(self):
        """ main routine """
        
        if not self.options.disable_threading: ## multithreading variant
            for cnvtuple in self.cnvfiles:
                self.queue.put(cnvtuple + (None, )) ## add tree object, None for compute distance only
        
            self.queue.join()
        
            ## check tasks for errors
            for task in self.task_info:
                if task.exception:
                    raise task.exception
        else: ## non-threaded variant
            for label, major_cn, minor_cn in self.cnvfiles:
                newdir = self.output_dir + "/" + label
                app = DualTreeApp(major_cn, minor_cn, newdir, self.options, self.log)
                self.appl_cache[label] = app
                app.run_distance_computation()
                info = TaskInfo(label, 
                                 app.algorithm.computation_results.final_tree,
                                 app.algorithm.computation_results.distance_matrix_pairwise,
                                 newdir, None)
                self.task_info.append(info)
            
        ## sum the pairwise distance matrices        
        joint_distance, taxon_labels = self._sum_pairwise_distances()
        with open("%s/%s" % (self.output_dir, DISTANCE_FILENAME_PAIRWISE_SUMMED), "w") as fd_dist:
            fd_dist.writelines( cnvphylo.biotools.to_phylip_format(joint_distance, taxon_labels, sort=True) )

        ## and build a tree from that.
        ##njtree = cnvphylo.trees.NeighbourJoining(joint_distance, taxon_labels, self.log).tree        
        tree = cnvphylo.trees.FitchMargoliash(joint_distance, taxon_labels, self.options.assume_clock, self.log).tree
        self.cnvtools.write_tree_files(tree, TREE_FILENAME_PAIRWISE_SUMMED, self.output_dir)
            
        ## now start ancestor reconstruction processes
        del self.task_info[:] ## clear the list

        if not self.options.disable_threading:
            for cnvtuple in self.cnvfiles:
                self.queue.put(cnvtuple + (tree, ))
        
            self.queue.join()

            ## check tasks for errors
            for task in self.task_info:
                if task.exception:
                    raise task.exception
        else:
            newdir = self.output_dir + "/" + label
            for label, major_cn, minor_cn in self.cnvfiles:
                app = self.appl_cache[label]
                self.log.writeln("Starting ancestor computation for " + label)
                app.run_ancestor_computation(tree)
                info = TaskInfo(label, 
                                 app.algorithm.computation_results.final_tree,
                                 app.algorithm.computation_results.distance_matrix_pairwise,
                                 newdir, None)
                self.task_info.append(info)
                self.log.writeln("Finished ancestor computation for " + label)

        
        ## sort by label to assure correct chromosome order (if named sensibly)
        self.task_info.sort(key=lambda x:x.label)
        
        ## once finished combine the individual trees into a big final tree
        trees = [info.final_tree for info in self.task_info if info.final_tree]
        combined_tree = TreeTools.combine_trees(*trees)
        if combined_tree:
            self.cnvtools.write_tree_files(combined_tree, TREE_FILENAME_FINAL, self.output_dir)

            ## also write the additive distance matrix from this tree        
            combined_dist_mat, combined_dist_labels = TreeTools.to_distance_matrix(combined_tree, sort=True)
            with open("%s/%s" % (self.output_dir, DISTANCE_FILENAME_FINAL), "w") as fdout:
                fdout.writelines(cnvphylo.biotools.to_phylip_format(combined_dist_mat, combined_dist_labels, sort=False))
                
    def _build_consensus_tree(self):
        """ collects the reconstructed trees and builds a consensus """
        
        trees = list()
        for info in self.task_info:
            if(info.final_tree): 
                trees.append(info.final_tree)    
        
        consense = cnvphylo.trees.ConsensusTree(trees)
        consense.run()
        return consense.consensus
    
    def _sum_pairwise_distances(self):
        """ sums the individual distance matrices into a big one """
        
        if len(self.task_info) == 0:
            self.log.writeln("Warning: No distances computed.")
            return
        
        total_distance, last_labels = self.task_info[0].distance_matrix_pairwise
        
        for info in self.task_info[1:]:
            new_distance, new_labels = info.distance_matrix_pairwise
            if len(new_labels) == len(last_labels):
                if not sum([new_labels[i] != last_labels[i] for i in range(0, len(new_labels))]):
                    total_distance += new_distance
                else:
                    raise DualTreeError("ERROR: Distance matrix labels to not agree!")
            else:
                raise DualTreeError("ERROR: Distance matrix labels to not agree!")

        
        return (total_distance, last_labels)

    def _sum_additive_distances(self):
        """ sums the individual distance matrices into a big one """
        
        if len(self.task_info) == 0:
            self.log.writeln("Warning: No distances computed.")
            return
        
        total_distance, last_labels = self.task_info[0].distance_matrix_additive
        
        for info in self.task_info[1:]:
            new_distance, new_labels = info.distance_matrix_additive
            if len(new_labels) == len(last_labels):
                if not sum([new_labels[i] != last_labels[i] for i in range(0, len(new_labels))]):
                    total_distance += new_distance
                else:
                    raise DualTreeError("ERROR: Distance matrix labels to not agree!")
            else:
                raise DualTreeError("ERROR: Distance matrix labels to not agree!")

        
        return (total_distance, last_labels)
        
    def _build_consensus_network(self):
        """ builds a consensus network using SplitsTree """
        filelist = list()
        for info in self.task_info:
            file = "%s/%s.new" % (info.output_dir, TREE_FILENAME_COMBINED)
            if os.path.exists(file):
                filelist.append("'" + file + "'")
                self.log.writeln("Adding " + file)
        
        if len(filelist):
            filelist = " ".join(filelist)
            command = "LOAD TREEFILES="+filelist+"; "
            command += "ASSUME treestransform=ConsensusNetwork Threshold=0.33 EdgeWeights=mean; "
            command += "SAVE FILE='" + self.output_dir + "/" + NETWORK_FILENAME_CONSENSUS +\
                 ".nex' REPLACE=yes; EXPORTGRAPHICS format=EPS file='" + self.output_dir + "/" +\
                NETWORK_FILENAME_CONSENSUS + ".eps' REPLACE=yes TEXTASSHAPES=yes; QUIT;"
        
            self.log.writeln(command)
            try:
                subprocess.check_call(shlex.split("SplitsTree +g -x \"" + command + "\""))
            except CalledProcessError as cpe:
                raise DualTreeError(cpe.errmsg)
            
    def task_done(self, info):
        self.task_info.append(info) ## is atomic, i.e. thread safe
        self.queue.task_done()

class TaskInfo(object):
    def __init__(self, label, final_tree=None, distance_matrix_pairwise=None, output_dir="", exception = None):
        self.label = label
        self.final_tree = final_tree
        self.distance_matrix_pairwise = distance_matrix_pairwise
        self.output_dir = output_dir
        self.exception = exception
        
class DualTreeQueueWorker(threading.Thread):
    def __init__(self, caller, output_dir, options, logger=None):
        threading.Thread.__init__(self)
        self.caller = caller
        self.queue = caller.queue
#        self.app = None
        self.log = logger
        self.options = options
        self.output_dir = output_dir
    
    def run(self):
        #grabs cnv tuple from queue
        while True:
            info = None
            try:
                label, major_cn, minor_cn, tree = self.queue.get()

                label = label.replace("/","_")
                newdir = self.output_dir + "/" + label
            
                app = None
                if not tree:
                    try:
                        app = self.caller.appl_cache[label] ## labels should be unique
                    except KeyError:
                        app = DualTreeApp(major_cn, minor_cn, newdir, self.options, self.log)
                        self.caller.appl_cache[label] = app
                
                    app.run_distance_computation()
                else:
                    try:
                        app = self.caller.appl_cache[label] ## labels should be unique
                    except KeyError:
                        raise DualTreeError("ERROR: Application object not found!")
                
                    app.run_ancestor_computation(tree)
            
                info = TaskInfo(label, 
                                 app.algorithm.computation_results.final_tree,
                                 app.algorithm.computation_results.distance_matrix_pairwise,
                                 newdir, None)
            except Exception as ex:
                info = TaskInfo(None, None, None, "", ex)
            finally:
                self.caller.task_done(info)
    
class NoException(Exception):
    pass
    
class DualTreeError(CnvPhyloError):
    """ Exception class for this module """ 
    def __init__(self, message):
        super(DualTreeError, self).__init__(message)
    
