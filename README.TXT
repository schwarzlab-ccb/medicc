#### MEDICC - Minimum Event Distance for Intra-tumour Copy number Comparisons ####

Requirements:
* Cygwin on Windows
* Python 2.7x with Biopython, Numpy/Scipy, weblogolib (the latter should be available via "easy_install weblogo")
* OpenFST 1.3.2 (http://www.openfst.org) compiled and in your PATH (please ./configure with at least --enable-pdt and --enable-far flags)
* Phylip (http://evolution.genetics.washington.edu/phylip.html) compiled and in your PATH
* FST Framework (git clone git@bitbucket.org:rfs/fstframework.git) and in your PYTHONPATH
(ideally pull it into the "medicc/libs" subdirectory)

Installation:
* Navigate to the "medicc_binaries" subfolder, create binary folder using "mkdir bin" if it does not exist, then compile using "make" under Cygwin or Unix
* Navigate to the FST Framework/cExtensions subfolder (e.g lib/fstframework/cExtensions), compile using "make" under Cygwin or Unix

! The OpenFST make files install parts of the OpenFST shared libraries in a "fst" subfolder under the chosen install prefix, by default /usr/local/lib/fst 
! You need to make sure this folder is part of both the runtime link search path (e.g. add it to ldconfig) as well as the compile time link search path.
! For the latter there is a variable in the cExtensions makefile that sets the -L flag that is passed to the linker. It is by default set to /usr/local/lib/fst.
! In case of a custom install path to the OpenFST libraries this makefile might need editing depending on your flavor of *nix and your system configuration.

* Main executable "medicc.py" takes two arguments (+options):
	1) Description file indicating the position of the major and minor CNV sequences
	2) Output directory
  For an example see the "examples" subfolder

To check the installation run from the medicc folder

./medicc.py examples/example1/desc.txt examples/example1.out -v