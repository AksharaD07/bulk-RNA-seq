import os
import sys

#indexing of genome
indexing_1= "bwa index -a is /mnt/c/Users/User/Documents/Kushi_ran_seq/ref_genome/GCF_000195955.2_ASM19595v2_genomic_hyg-gfp_cassette-at-end.fna"
#os.system(indexing_1)


## aligning reads to the reference genome
read_files=os.listdir("/mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/Kushi-23-08-2022")
sai_folder="mkdir /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sai"
#os.system(sai_folder)

for f in read_files:
 #   print(f)
    align="bwa aln -q 20 /mnt/c/Users/User/Documents/Kushi_ran_seq/ref_genome/GCF_000195955.2_ASM19595v2_genomic_hyg-gfp_cassette-at-end.fna /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/Kushi-23-08-2022/%s >/mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sai/%s.sai"%(f,f.split(".gz")[0])
  #  os.system(align)


sam_folder="mkdir /mnt/c/Users/User/Documents/Kushi_ran_seq//Gquadraplex_rna_seq/g_sam"
#os.system(sam_folder)


## convert sai files to sam files
for sai in os.listdir("/mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sai"):
 #   print(sai)
    sam_convert="bwa samse /mnt/c/Users/User/Documents/Kushi_ran_seq/ref_genome/GCF_000195955.2_ASM19595v2_genomic_hyg-gfp_cassette-at-end.fna /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sai/%s /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/Kushi-23-08-2022/%s.gz > /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sam/%ssam"%(sai, sai.split(".sai")[0], sai.split("sai")[0])
  #  os.system(sam_convert)


#sam to bam conversion
bam_folder="mkdir /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_bam"
#os.system(bam_folder)

for sam in os.listdir("/mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sam"):
 #   print(sam)
    bam_convert= "samtools view -q 1 -Sb /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sam/%s > /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_bam/%s.bam"%(sam,sam[:-4])
   # os.system(bam_convert)

#sorted bam 

sorted_bam="mkdir /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sorted_bam"
#os.system(sorted_bam)

for bam in os.listdir("/mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_bam"):
  #  print(bam)
    sort_bam="samtools sort /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_bam/%s -o /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sorted_bam/%s.sorted"%(bam,bam)
 #   os.system(sort_bam)

#sorted index bam files
bam_sort_index="mkdir /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sort_index_bam"
#os.system(bam_sort_index)

stat_out="mkdir /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_flagstat_files"
#os.system(stat_out)

for f in os.listdir("/mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sorted_bam"):
#    print("indexning")
    index_bam="samtools index /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sorted_bam/%s > /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sort_index_bam/%s.index"%(f,f)
    #os.system(index_bam)
    if f.endswith("sorted"):
 #       print(f)
        stat="samtools flagstat /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sorted_bam/%s > /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_flagstat_files/%s"%(f,f)
 #       os.system(stat)

#converting to bed files

bed_dir="mkdir /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_bed"
#os.system(bed_dir)
for f in os.listdir("/mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sorted_bam"):
    if f.endswith("sorted"):
 #       print(f)
        convert_bed="bedtools bamtobed -i /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_sorted_bam/%s > /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_bed/%s.bed"%(f,f)
#        os.system(convert_bed)


#making cov file
cov="mkdir /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_cov_files"
os.system(cov)

for b in os.listdir("/mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_bed"):
    print(b)
    cv="bedtools coverage  -s -a /mnt/c/Users/User/Documents/Kushi_ran_seq/ref_genome/annotation.bed -b /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_bed/%s > /mnt/c/Users/User/Documents/Kushi_ran_seq/Gquadraplex_rna_seq/g_cov_s/%s_s.cov"%(b,b)
    os.system(cv)












