#retrieve perl format converter (from https://github.com/soedinglab/hh-suite/blob/master/scripts/reformat.pl)

#retrieve phylofisher database https://figshare.com/articles/dataset/Data_Associated_with_PhyloFisher/15141900?file=29093409

~/Data/phylo_rev/comm_og_search/alignments/
#realing from amazingly convenient ready-to-use alignment set, because "ready-to-use" alignments would have encoding issue with hidden characters
for i in ./* ; do mafft --thread 14 --localpair --maxiterate 16 --reorder "$i"  > "$i"_mafft.fasta ; done

for i in *_mafft.fasta ; do perl ../reformat.pl fas sto $i ./"$i".sto ; done

for i in *sto ; do mmseqs convertmsa $i "$i"_querymsaDB ; done

for i in *_querymsaDB ; do mmseqs msa2profile $i "$i"queryprofileDB --match-mode 1 --match-ratio 0.5 ; done


ls * >> id_list.txt
sed -i 's@.fasta@@g' ./id_list.txt

cat ./id_list.txt | while read i ; do mmseqs createdb "$i".fasta "$i"_targetDB ; done



cat /home/daryna/Data/phylo_rev/comm_og_search/proteomes_CDhit90/id_list.txt | while read e ; do for i in ./*queryprofileDB ; do mmseqs search $i /home/daryna/Data/phylo_rev/comm_og_search/proteomes_CDhit90/"$e"_targetDB "$i"_"$e"_ogRES tmp/ ; done ; done


mmseqs convertalis queryDB targetDB resultDB resultDB.m8
cat /home/daryna/Data/phylo_rev/comm_og_search/proteomes_CDhit90/id_list.txt | while read e ; do for i in ./*queryprofileDB ; do mmseqs convertalis $i /home/daryna/Data/phylo_rev/comm_og_search/proteomes_CDhit90/"$e"_targetDB /home/daryna/Data/phylo_rev/comm_og_search/ogRES/"$i"_"$e"_ogRES "$i"_"$e"_ogRES_blast6 ; done ; done



/home/daryna/Data/phylo_rev/comm_og_search/proteomes_CDhit90/

cat ./db_list.txt | while read i ; do mmseqs search queryconsensusDB ../../common_init_files/small_singlecopy_OG_set_v2/sto/"$i" "$i"_results ./tmp_dir ; done


###Run mmseq_res_viz.Rmd, phylo_all_hits.tsv has non-spurious mathes to PF OGs with reasonable pid, eval, and taxa occupancy

while IFS=$'\t' read -r a b c d e; do awk -v p="$b" -v s="$a" 'BEGIN{RS=">";FS="\n"} {split($1,h," ")} h[1]==p{printf ">%s___%s",s,$0}' ./proteomes_CDhit90/"$a"*.fasta >> ./pf_discoba_ogs/"$c".fasta; done < phylo_all_hits.tsv


#cd pf_discoba_ogs

for i in ./* ; do mafft --thread 14 --localpair --maxiterate 16 --reorder "$i"  > "$i"_mafft.fasta ; done
for i in *_mafft.fasta ; do /home/daryna/soft/trimal/source/trimal -in "$i" -out "$i"_mafft_gappyout.fasta -gappyout -fasta ; done
for i in ./*_mafft_gappyout.fasta ; do iqtree2 -bb 1000 -seed 1234 -nt 14 -s "$i" ; done

#for some reason, duplicate seq names in Rhum; must be some name parsing bug; manually renamed and tree ran
for i in "SEC23" "RPS4" "RPS26" ; do iqtree2 -bb 1000 -seed 1234 -nt 14 -s "$i"*mafft_gappyout.fasta ; done



#ls *.fasta | sed 's/.fasta*//g' | sed 's/_mafft.*//g' | sort -u | wc -l
ls *.fasta | sed 's/.fasta*//g' | sed 's/_mafft.*//g' | sort -u > ../PF_names.txt


#fixing truncated names in fasta
#awk '/^>/{sub(/[ \t(),:;\[\]\047].*/,"");print;next}1' RPL2.fasta > renamed/RPL2.fasta
mkdir renamed
#cat ../PF_names.txt | while read i ; do awk '/^>/{sub(/[ \t(),:;\[\]\047].*/,"");print;next}1' "$i".fasta > renamed/"$i"_renamed.fasta ; done
cat ../PF_names.txt | while read i; do seqkit seq -w0 "$i".fasta > /tmp/flat.fa; tr ',' '\n' < "$i".fasta*contree | sed 's/.*(//' | cut -d: -f1 | grep '___' | while read t; do printf '>%s\n' "$t"; grep -F -m1 -A1 ">$t" /tmp/flat.fa | tail -1; done > renamed/"$i"_renamed.fasta; done



cat ./PF_names.txt | while read i ; do orthosnap -f ./pf_discoba_ogs/renamed/"$i"_renamed.fasta -t ./pf_discoba_ogs/"$i".fasta*contree -d "___" -s 40 --report_inparalog_handling --output_path ./orthosnap_pfsg_out --plot_snap_ogs ; done
#13 are already single-copy; 77 curated; 18 failed to be split


echo "CCT-G CLAT CS GCST HMT1 NFS1-MITO ODPB PSMD RPL19 RPL2 RPL3 RPL32 RPS12 RPS26 RPS6 S15A SUCA SYGM1" | tr ' ' '\n' | while read i ; do orthosnap -f ./pf_discoba_ogs/renamed/"$i"_renamed.fasta -t ./pf_discoba_ogs/"$i".fasta*contree -d "___" -s 40 --occupancy-count 15 --report_inparalog_handling --output_path ./orthosnap_pfsg_out --plot_snap_ogs ; done
#GCST  NFS1-MITO  RPL19  RPL2  RPL32  RPS26  RPS6  S15A return 0 OGs, so dismissed from further analysis




mkdir realign
cp ./orthosnap_pfsg_out/*.fa ./realign/
#SUCA gene -take OG 1 not OG 0
rm ./realign/SUCA_renamed.fasta.orthosnap.0.fa
for i in IMP4 NSA2 PACE2-A PSMA-H PSMB-K PSMB-L PSMB-M PSMB-N PSMD6 RPF1 RPL21 RPL44 VBP1; do cp ./pf_discoba_ogs/renamed/"$i"_renamed.fasta ./realign/"$i"_renamed.fasta.orthosnap.0.fa; done
#ls ./realign/* | wc -l

#cd realign
cat ../PF_names.txt | while read i ; do mafft --thread 24 --localpair --maxiterate 1000 --reorder "$i"*.fa  > ""$i"_AFTERCHECK_realigned.fasta" ; done
for i in *AFTERCHECK_realigned.fasta ; do /home/daryna/soft/trimal/source/trimal -in "$i" -out "$i"_gappyout.fasta -gappyout -fasta ; done


