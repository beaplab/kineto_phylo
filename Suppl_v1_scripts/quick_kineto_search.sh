#download table S3 with NCBI identifiers of kinetos used in the study of Allobodo https://onlinelibrary.wiley.com/doi/full/10.1111/jeu.13072 , with EF100234, EF100238 sequences from Eukref in there also

# Since the alignment itself is apparently not provided (hi to Daniel's reproducibility principle), download all seqs from NCBI from scratch:
#!!!!!! IF YOU RUN IN CONDA ENVIRONMENT - DEACTIVATE IT FIRST!!! MIGHT BRING CONFLICTS WITH SSL OTHERWISE
cat ./Allobodo_paper_18S_IDs.txt | while read i ; do efetch -db nucleotide -id $i -format fasta >> Allobodo_paper_18S.fasta ; done

#check if everything downloaded correctly 
grep ">" Allobodo_paper_18S.fasta | sed 's/>//g' | sed 's/ .*//g' >> fetched_IDs.txt
diff ./fetched_IDs.txt ./Allobodo_paper_18S_IDs.txt

#if any seqs missing, add/remove depending on the output 
#added XR_001548753


#fetch sequences from this study 
esearch -db nuccore -query "PZ229093:PZ229100[ACCN]" | efetch -format fasta >> From_this_study.fasta
efetch -db nucleotide -id LC924540 -format fasta >> From_this_study.fasta

#from Rhynchomonas paper

for i in PZ437283 PZ437284 PZ437281 PZ437279 PZ437268 PZ437288 DQ207595 PZ437296 PZ437295 PZ437291 AY827855 ; do efetch -db nucleotide -id $i -format fasta >> Rhyncho.fasta ; done
for i in PX596487 PX596494 PV785990 PV785989 PZ500494 PZ500467 PX596498 ; do efetch -db nucleotide -id $i -format fasta >> Recant_Bodonids.fasta ; done

cat Allobodo_paper_18S.fasta From_this_study.fasta other_kinetos_from_ppl.fasta MoiKIN.fasta other_BEAPlab.fasta Recant_Bodonids.fasta Rhyncho.fasta >> ALL.fasta

# mafft
mafft --localpair --maxiterate 1000 --reorder "ALL.fasta" > "ALL_mafft.fasta"


#trying a variety of trimming options
/home/daryna/soft/trimal/source/trimal -in ALL_mafft.fasta -out ALL_mafft_gt05.fasta -gt 0.5 -fasta
/home/daryna/soft/trimal/source/trimal -in ALL_mafft.fasta -out ALL_mafft_gt02.fasta -gt 0.2 -fasta
/home/daryna/soft/trimal/source/trimal -in ALL_mafft.fasta -out ALL_mafft_gt01.fasta -gt 0.1 -fasta
/home/daryna/soft/trimal/source/trimal -in ALL_mafft.fasta -out ALL_mafft_gappyout.fasta -gappyout -fasta


phykit parsimony_informative_sites ./ALL_mafft_gt05.fasta #923	2116	43.62
phykit parsimony_informative_sites ./ALL_mafft_gt02.fasta #977	2181	44.796
phykit parsimony_informative_sites ./ALL_mafft_gt01.fasta #1022	2243	45.564
phykit parsimony_informative_sites ./ALL_mafft_gappyout.fasta #911	2084	43.714


seqkit rmdup -D ./ALL_mafft_gt01.fasta -s ./ALL_mafft_gt01.fasta > ./ALL_mafft_gt01_FOR_TREE.fasta
#[INFO] 3 duplicated records removed

iqtree2 -s ./ALL_mafft_gt01_FOR_TREE.fasta -b 1000














/home/dzavadska/Data/soft/modeltest/bin/modeltest-ng --input ./quick_tree_mafft_gt05_FOR_TREE.fasta --datatype nt --template raxml

#                         Model         Score        Weight
#----------------------------------------------------------
#       BIC            GTR+I+G4   110977.6731        1.0000
#       AIC            GTR+I+G4   108899.3749        1.0000
#      AICc            GTR+I+G4   109052.3749        1.0000

raxmlHPC -m GTRGAMMAIX -p 12345 -T 8 -# 20 -s quick_tree_mafft_gt05_FOR_TREE.fasta -n quick_tree_mafft_gt05
raxmlHPC -m GTRGAMMAIX -p 12345 -T 8 -b 12345 -# 1000 -s quick_tree_mafft_gt05_FOR_TREE.fasta -n quick_tree_mafft_gt05_BS
raxmlHPC -m GTRGAMMAIX -p 12345 -f b -t RAxML_bestTree.quick_tree_mafft_gt05 -z RAxML_bootstrap.quick_tree_mafft_gt05_BS -n quick_tree_mafft_gt05_BS_BIPART



