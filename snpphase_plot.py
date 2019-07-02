#!/usr/bin/env python2.7
"""
Plot the output of the snpphase algorithm (medicc_snpphase.py)
"""

import sys
import os
sys.path.append(sys.path[0] + os.sep + "lib" + os.sep + "fstframework")
import logging
from optparse import OptionParser
import numpy
import cPickle as pickle

import cnvphylo
import cnvphylo.phasing
from cnvphylo.phasing import PhasingError

from commons.tools import log
LOG = log.Log()

def main():
    """ the main method """
    usage = "USAGE: %prog <logr_baf_file> <ascat_segments> <output_dir>"

    parser = OptionParser(usage)

    parser.add_option("-s", "--snpphase-results", action="store", dest="snpphase_results",
                        default="snpphase-results.pkl", help="Pickle file containing snpphase results needed for plotting")
    parser.add_option("-r", "--dpi", action="store", dest="dpi", type="int",
                        default=800, help="DPI for phasing images")
    parser.add_option("--mphase-output", dest="mphase_file", type="str", action="store", default=None,
                          help="Output from the mphase algorithm (.tsv file with columns: sample, chr, startpos, endpos, ph_int_cpnA, ph_int_cpnB)")

    (options, args) = parser.parse_args()

    print(options)

    if not os.path.exists(options.snpphase_results):
        print("Path does not exist:" + options.snpphase_results)

    # Read in snpphase output
    with open(options.snpphase_results, "rb") as snpphase_results:
        results = pickle.load(snpphase_results)

    plotter = cnvphylo.phasing.BAFPhasingPlot(results["baf_data"],
                                              results["phasing_results"],
                                              usingSequencingData=results["usingSequencingData"],
                                              germline_deleterious=results["germline_deleterious"])

    logging.info("Plotting results...")
    for chr in results["baf_data"].chrs:
        logging.info("Chromosome " + str(chr))
        plotter.plot(chr, os.path.join(results["all_chrom_images_dir"], "phasing_chr" + str(chr) + ".png"), dpi=results["dpi"])
    for chr in results["baf_data"].chrs:
        if chr in results["chroms_to_print"]:
            logging.info("Chromosome " + str(chr))
            plotter.plot(chr, os.path.join(results["band_switch_chrom_images_dir"], "phasing_chr_" + str(chr) + ".png"), dpi=results["dpi"])

    return 0


if __name__ == '__main__':
    retval = main()
    sys.exit(retval)
