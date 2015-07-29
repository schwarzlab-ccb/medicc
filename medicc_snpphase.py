#!env python

'''
Created on 04/03/2014

@author: rfs

Phasing alleles for MEDICC, desc file as in MEDICC:


label1 path_to_major_cn_file1 path_to_minor_cn_file1
label2 path_to_major_cn_file2 path_to_minor_cn_file2
[...]
labelN path_to_major_cn_fileN path_to_minor_cn_fileN

Paths can be either absolute or relative to the folder the description file is contained in.
Empty lines are ignore at the beginning and end of the file only.
'''

import sys
import os
sys.path.append(sys.path[0] + os.sep + "lib" + os.sep + "fstframework")
import logging
from optparse import OptionParser
import numpy
import cPickle as pickle

import cnvphylo
import cnvphylo.phasing


def main():
    """ the main method """
    usage = "USAGE: %prog <logr_baf_file> <ascat_segments> <output_dir>"    
    
    parser = OptionParser(usage)

    parser.add_option("-d", "--delimiter", action = "store", dest = "delim",
                        default = "\t", help = "Delimiter for the files, default='\t'")
    parser.add_option("-v", dest="verbose", default=0, action="count",
                        help="increment output verbosity; may be specified multiple times")
    parser.add_option("-r", "--dpi", action = "store", dest = "dpi", type="int",
                        default = 150, help = "DPI for phasing images")
    parser.add_option("-n", "--no-plot", dest="no_plot", action="store_true", default=False,
                        help="don't plot the phasing results")
    parser.add_option("-m", "--no-diploid", dest="no_diploid", action="store_true", default=False,
                        help="don't add virtual diploid")
    parser.add_option("-b", "--basename", action = "store", dest = "basename", type="str",
                        default = None, help = "Basename for the segment files, defaults to the name of the output dir")

        

    (options, args) = parser.parse_args()

    if len(args) != 3:
        parser.error("incorrect number of arguments")

    # For each -v passed on the commandline, a lower log.level will be enabled.
    # log.ERROR by default, log.INFO with -vv, etc.
    logging.basicConfig(level=max(logging.ERROR - (options.verbose * 10), 1))
    logging.info('Started')
    
    logr_file = args[0]
    segment_file = args[1]
    output_dir = args[2]
    
    if not os.path.exists(output_dir):
        os.mkdir(output_dir)
    
    if options.basename is None:
        options.basename = os.path.basename(os.path.normpath(output_dir))
    try:    
        logging.info("Reading data...")
        reader = cnvphylo.phasing.SNPDataReader(logr_file, segment_file, delimiter=options.delim)
        baf_data = reader.read()
    except PhasingError as ex:
        LOG.writeln(ex)
        return(1)

    logging.info("Phasing data...")
    phaser = cnvphylo.phasing.BAFPhasing(baf_data)
    phasing_results = phaser.phase()

    logging.info("Plotting results...")
    if not options.no_plot:
        plotter = cnvphylo.phasing.BAFPhasingPlot(baf_data, phasing_results)
        for chr in baf_data.chrs:
            logging.info("Chromosome " + str(chr))
            plotter.plot(chr, os.path.join(output_dir, "phasing_chr" + str(chr) + ".png"), dpi=options.dpi)

    logging.info("Writing results...")   
    writer = cnvphylo.phasing.BAFPhasingWriter(baf_data, phasing_results)
    writer.write_segments_FASTA(output_dir, options.basename, add_diploid=not options.no_diploid)
    writer.write_segments_csv(output_dir, options.basename + "_segments.csv")

    return 0


if __name__ == '__main__':
    retval = main()
    if retval == 0:
        logging.info("finished!")
    else:
        logging.info("error!")
    sys.exit(retval)
   

