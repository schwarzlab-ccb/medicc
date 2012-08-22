#!/usr/bin/python

'''
Created on 22 Sep 2011

@author: schwar01
'''
import sys
import Bio.Phylo
import commons.tools.log
import optparse
import cnvphylo

LOG = commons.tools.log.Log()


def main():
    usage = "USAGE: %prog <tree_file> <sequence_id>"
    parser = optparse.OptionParser(usage=usage)
    
    parser.add_option("-i", "--input-format", action="store", dest="input_format", default="phyloxml",
                      metavar="FORMAT", help="input format (def: phyloxml")
    parser.add_option("-a", "--allele_a", action="store_true", dest="allele_a", default=False,
                      help="get allele A")
    parser.add_option("-b", "--allele_b", action="store_true", dest="allele_b", default=False,
                      help="get allele B")
    parser.add_option("-n", "--number_of_sequences", action="store", dest="nseqs", default=-1, type="int",
                      help="number of sequences to report, defaults to all (-1)")
    parser.add_option("-l", "--no-label", action="store_true", dest="no_label", default=False,
                      help="don't print label")
    parser.add_option("-s", "--separator", action="store_true", dest="separator", default=False,
                      help="keep chromosome separator")
    

    (options, args) = parser.parse_args()
    
    if len(args) != 2:
        parser.error("incorrect number of arguments")
    
    strSourceFile = args[0]
    sequenceID = args[1]
    
    tree = Bio.Phylo.read(strSourceFile, options.input_format)
    
    countPrints = 0
    countClades = 0
    for clade in tree.find_clades(name=sequenceID):
        countClades += 1
        for seqobj in clade.sequences:
            symb = seqobj.symbol
            id = seqobj.accession.value
            if not options.separator: 
                seq = seqobj.name.replace("X", "")
            else:
                seq = seqobj.name
            do_print = (symb == "A" and options.allele_a) or (symb == "B" and options.allele_b)
            if do_print and (countPrints < options.nseqs or options.nseqs < 0): 
                if not options.no_label:
                    print ">%s" % id
                print seq
                countPrints += 1

    print >> sys.stderr, "%d clades found" % countClades
# ======================================================================    

if __name__ == '__main__':
    sys.exit(main())
