#!/bin/bash


## first create the irreversible FST for pairwise distances
../create_cnv_fst.py -c md -a 0123456 -zx -s cnv.symbols -p pdtparens.txt -n 1024 ed_asymm_nls_step1.fst 
##fstmake.sh ed_asymm_nls_step1.fst cnv.symbols > ed_asymm_nls_step1.bin 
fstcompile --isymbols=cnv.symbols --osymbols=cnv.symbols ed_asymm_nls_step1.fst > ed_asymm_nls_step1.bin

fst_multicmd.py -c fstcompose -r 6 ed_asymm_nls_step1.bin -ms > ed_asymm_nls_no_symbols.bin ## originally -m as well

fstsymbols --isymbols=cnv.symbols --osymbols=cnv.symbols ed_asymm_nls_no_symbols.bin > ed_asymm_nls.bin

#../medicc_binaries/bin/productfst ed_asymm_nls.bin > ed_asymm_dual.bin

fstinvert ed_asymm_nls.bin | fstarcsort --sort_type="olabel" | fstcompose - ed_asymm_nls.bin > ed_symm_nls_large.bin
#fstencode_and_minimize.sh ed_symm_nls_large.bin > ed_symm_nls.bin
cp ed_symm_nls_large.bin ed_symm_nls.bin

# ../medicc_binaries/bin/productfst ed_symm_nls.bin > ed_symm_dual.bin

## now the non reversible fst with length scoring for ancestral reconstruction
../create_cnv_fst.py -c l ed_asymm_ls_step1.fst -a 0123456 -z
fstmake.sh ed_asymm_ls_step1.fst cnv.symbols > ed_asymm_ls_step1.bin 
fst_multicmd.py -c fstcompose -r 6 ed_asymm_ls_step1.bin -s > ed_asymm_ls.bin



#rm ed_asymm_nls_step1.*
#rm ed_asymm_ls_step1.*
#rm ed_symm_nls_large.bin


