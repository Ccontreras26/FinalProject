#if it has a "#" that means I ran it in the server, if you want to run something similar you can use collab just note it might take longer! 
<p align="center">
  <img src="assets/windows-user.gif" width="88" height="31" alt="Windows User">
  <img src="assets/another-button.gif" width="88" height="31" alt="Another Badge">
  <img src="assets/third-button.gif" width="88" height="31" alt="Third Badge">
</p>


#new programs!
!apt install bwa
!apt install samtools
!apt install bcftools

#Did this portion in the server
#!gdown 1-19R0FnpDSljtWkNKCKiciDW8HESq03P
#!gdown 10n-w54s2d32aAGJKrgKjm5d8EMVpy-45
#!gdown 1-0aDSqXLDsrNCEGPRTO4ppqx-0HF-f8R

#ls -lh (did this to check out downloads and file names)
total 5.4G 
#Output
#-rw-r--r-- 1 root root 4.1G Nov 19  2023 Human38.tar.gz
#-rw-r--r-- 1 root root 663M Dec  7  2023 HumanWGS.SUBSET.R1.fastq
#-rw-r--r-- 1 root root 663M Dec  7  2023 HumanWGS.SUBSET.R2.fastq
#drwxr-xr-x 1 root root 4.0K Dec  8 14:29 sample_data/

#Then had to unpack downloads using TAR ( done in Terminal)
#!nohup tar -xzf Human38.tar.gz > untar.log 2>&1 &

#Aligning (done in terminal)
#nohup bwa mem -t 8 Human38/Human HumanWGS.SUBSET.R1.fastq HumanWGS.SUBSET.R2.fastq > Human.sam 2> bwa.log &

#Convert SAM to BAM, keep only alignments with a good mapping quality( done in the terminal)
#samtools view -@ 8 -bS -q 12 Human.sam | samtools sort -@ 8 -o Human.sorted.bam

#Filter, sort and indexing ( done in the terminal)
#samtools index Human.sorted.bam
#samtools flagstat Human.sorted.bam > flagstat.txt
#cat flagstat.txt

#Calling varients (done in the terminal)
#bcftools mpileup -f Human38/Human.fasta --max-depth 2000 Human.sorted.bam | bcftools call -mv -Oz -o Human.Variants.vcf.gz
#gzip -df Human.Variants.vcf.gz
#cd ~/project3
#rm -f Human.Variants.vcf Human.Variants.vcf.gz
#nohup sh -c 'bcftools mpileup -f Human38/Human.fasta --max-depth 2000 Human.sorted.bam | bcftools call -mv -Ov -o 
Human.Variants.vcf' > varcall.log 2>&1 

#After we called the vairents we ran grep to check the final numbers before I move it to collab--> We got 1,357,292 variants in a 133 MB VCF.
##ls -lh Human.Variants.vcf
#grep -vc "^#" Human.Variants.vcf
#cat varcall.log


#IMPORTANT STEP (need to transfer back into collab!)--> Uploaded file to move back into collab and move it via winSCP
#Get deliverable 1! (did in collab)
import pandas as pd
cols = ["CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","SAMPLE"]
df = pd.read_csv("Human.Variants.vcf", sep="\t", comment="#", header=None, names=cols)
print(df.shape)

#Get the top 20% for quality, Deliverable 2
threshold = df["QUAL"].quantile(0.80)
df_top20 = df[df["QUAL"] >= threshold].copy()
print(threshold, df_top20.shape)

#Get deliverable 3, Data frame 3, chromosomes 1-9
chr1_9 = [f"chr{i}" for i in range(1, 10)]
df_chr1_9 = df[df["CHROM"].isin(chr1_9)].copy()
print(df_chr1_9.shape, sorted(df_chr1_9.CHROM.unique()))

#Deliverable 4, final chart & make it pretty
import matplotlib.pyplot as plt

order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
counts = df["CHROM"].value_counts().reindex(order).dropna()

counts.plot(kind="bar", figsize=(12, 5), color="pink")
plt.xlabel("Chromosome")
plt.ylabel("Number of variants")
plt.title("Variants per chromosome")
plt.show()
plt.rcParams["font.family"] = "serif"      
plt.rcParams["font.size"] = 12
