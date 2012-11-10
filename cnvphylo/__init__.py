""" init module """

import csv
import sys
import os
import os.path

IS_WINDOWS = os.name=="nt"
PROJECT_HOME = os.path.split(os.path.realpath(__file__))[0]
##FST_DIR = os.path.abspath(PROJECT_HOME + "/../edit_distance_pdt")
##FST_DIR = os.path.abspath(PROJECT_HOME + "/../edit_distance_release_exact")
FST_DIR = os.path.abspath(PROJECT_HOME + "/../edit_distance_experimental")
BIN_DIR = os.path.abspath(PROJECT_HOME + "/../medicc_binaries/bin")

class CnvBaseConfig(object):
    def __init__(self, working_dir, cnv_symbol_file=None, verbosity=False, alphabet=None, pdt_parens_file = None):
        self.working_dir = working_dir
        self.symbol_file = cnv_symbol_file
        self.pdt_parens_file = pdt_parens_file
        self.verbosity = verbosity
        if alphabet!=None:
            self.alphabet = alphabet
        else:
            self._parse_symbol_file()            

    def _parse_symbol_file(self):
        self.alphabet = None
        
        if self.symbol_file:
            reader = csv.reader(open(self.symbol_file,"r"), delimiter=" ")
            self.alphabet = [line[0] for line in reader if len(line)>0]

    
class CnvConfig(CnvBaseConfig):
    """ configuration class """
    
    def __init__(self, working_dir, edit_distance_fst, cnv_symbol_file, align_binary, sp_binary, count_binary="", verbosity=False, alphabet=None):
        """ constructor """
        super(CnvConfig, self).__init__(working_dir, cnv_symbol_file, verbosity, alphabet)
        self.fstpath = edit_distance_fst
        self.align_binary = align_binary
        self.sp_binary = sp_binary
        self.count_binary = count_binary
        

class CnvPhyloError(Exception):
    """ Exception class for this package. All Exceptions in submodules should inherit that """ 
    def __init__(self, message):
        super(CnvPhyloError, self).__init__(message)


        