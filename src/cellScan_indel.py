#!/usr/bin/env python3

import argparse
import sys
import os
import logging
import shutil
import glob
import re
import pysam
import time
import subprocess
import pandas as pd
import numpy as np
import gzip
from pysam import VariantFile
import multiprocessing as mp
from multiprocessing import Pool

def robust_get_tag(read, tag_name):
	try:
		return read.get_tag(tag_name)
	except KeyError:
		return "NotFound"

def decode(allele):
	info=""
	# coding mode Ref_depth/Alt_depth
	vec = allele.split('/')
	if len(vec)==1:
		cnt = vec[0].split(':')
		if cnt[0]=="0":
			info=str(cnt[1])+"/0"
		if cnt[0]=="1":
			info="0/"+str(cnt[1])
	if len(vec)==2:
		cnt_1 = vec[0].split(':')
		cnt_2 = vec[1].split(':')
		if cnt_1[0]=="0":
			info = str(cnt_1[1]) + "/" + str(cnt_2[1])
		if cnt_1[0]=="1":
			info = str(cnt_2[1]) + "/" + str(cnt_1[1])
	return(info)

def bam2mat_indel(para):
	### Need to verify the output

	para_lst = para.strip().split(">")
	#print(para_lst)

	bam2gz_indel(para);

	#### gz to matrix ### 
	mat_infile = para_lst[1] + "/somatic/" + para_lst[0] + ".cell_indel.mat.gz"
	indel_infile = para_lst[1] + "/somatic/" + para_lst[0] + ".cell_indel.indelID.csv"
	cell_infile = para_lst[1] + "/somatic/" + para_lst[0] + ".cell_indel.cellID.csv"
	meta_info = para_lst[1] + "/somatic/" + para_lst[0] + ".gl.vcf.filter.DP4"

	cell_clst = pd.read_csv(cell_infile)
	indel_clst =  pd.read_csv(indel_infile)  
	mat = pd.read_csv(mat_infile, sep="\t", header=None) 
	mat_out = gzip.open(para_lst[1] + "/somatic/" +  para_lst[0] + ".gl.filter.hc.cell.indel.mat.gz","wt")
	#mat_out = gzip.open("test/" + para_lst[0] + ".gl.filter.hc.cell.indel.mat.gz","wt")

	mat.columns = ['indelIndex','cellIndex','allele'] 
	mat['cnt']=1
	mat_sum=mat.groupby(by=['indelIndex','cellIndex','allele'], as_index=False).sum()

	mat_sum['flag'] = mat_sum['allele'].astype(str)  + ":" + mat_sum['cnt'].astype(str) 
	mat_sum = mat_sum.drop(columns=['allele','cnt'])

	mat_merge=mat_sum.groupby(by=['indelIndex','cellIndex'])['flag'].agg(lambda x: '/'.join(x)).reset_index()
	mat_merge = pd.DataFrame(mat_merge)
	mat_merge =mat_merge.pivot_table(index='indelIndex', columns='cellIndex', values='flag', aggfunc='first', fill_value='')
	mat = mat_merge

	meta_info = pd.read_csv(meta_info, sep="\t", header=None) 
	meta_info.columns=["chr","pos","ref_allele","alt_allele","Dep","dep1","dep2","dep3","dep4","genotype","QS","VDB","RPB","MQB","BQB","MQSB","SGB","MQ0F"]

	overlapSNV_index=set(indel_clst["index"]).intersection(set(mat.index))

	cell_clst.loc[list(mat.columns)]['cell'].to_csv(para_lst[1] + "/somatic/" + para_lst[0] + ".cell_indel.cellID.filter.csv")

	## meta_info_id is similar with indel_clst
	n_cell = mat.shape[1]
	for index in overlapSNV_index:
		info = meta_info.iloc[index].astype(str)
		geno = info["genotype"]
		info = "\t".join(info)
		flag = 0
		phase_info = ["0/0"]*n_cell
		tp = mat.loc[index]
		pos = tp.dropna().index
		for value in pos:
				allele = tp.loc[value]
				index_vec = tp.index.get_loc(value)
				if allele != "":
					phase_info[index_vec]=decode(allele)
		mat_out.write(info+"\t" +'\t'.join(phase_info))
		mat_out.write('\n')

	return(para_lst[0])

def bam2gz_indel(para):
			
		para_lst = para.strip().split(">")

		#assert os.path.isfile(bam_filter), "*.fiter.targeted.bam file {} cannot be found!".format(bam_filter)
		#in_fasta = "/rsrch3/scratch/bcb/jdou1/scAncestry/ref/fasta/genome.fa"
		#in_vcf = "/rsrch3/scratch/bcb/jdou1/bam_process/chr1.gp.vcf"
		#in_bam = "/rsrch3/scratch/bcb/jdou1/bam_process/chr1.filter.targeted.bam"

		# joblst.append(id+">"+args.out+">"+args.reference)
		
		in_dp4 = para_lst[1] + "/somatic/" + para_lst[0] + ".gl.vcf.filter.DP4"
		in_bam = para_lst[1] + "/Bam/" + para_lst[0] + ".filter.targeted.bam"
		in_fasta = para_lst[2]
		in_cell_barcode = para_lst[3]

		# read cell barcode file 
		cell_clst = pd.read_csv(in_cell_barcode)   
		df = pd.DataFrame(cell_clst, columns= ['cell','id'])
		df = df.sort_values(by=['id'], ascending=False)
		df['index']=range(len(df.index))
		cell_set = list(df["cell"])

		ref_fa = pysam.FastaFile(in_fasta)
		indel_info = {}
		tp = list()
		index = 0 
		indel_tol = 0 

		# index 0-based 
		# Filter SNV variants 
		with open(in_dp4,'r') as fp:
			for line in fp:
				line = line.strip()
				line = line.split("\t")
				if len(line[2]) != 1 or len(line[3]) != 1:
					chrom = line[0]
					pos = int(line[1])
					ref = line[2] 
					alt = line[3]
					ref_len = len(ref) - 1
					
					# Get motif for INDEL by scanning left and right sides. 
					# Fetch the left flanking sequence
					seq_left = ref_fa.fetch(chrom, pos - 4, pos - 1)
					if seq_left[-1].upper() in [ref[0], alt[0]]:
						start_pos_l = pos - 2
						end_pos_l = pos - 1
						while ref_fa.fetch(chrom, start_pos_l, end_pos_l)[0].upper() in [ref[0], alt[0]]:
							start_pos_l -= 1
						seq_left = ref_fa.fetch(chrom, start_pos_l, end_pos_l)
					else:
						start_pos_l = pos - 4
						end_pos_l = pos - 1
						seq_left = ref_fa.fetch(chrom, start_pos_l, end_pos_l)

					# Fetch the right flanking sequence
					seq_right = ref_fa.fetch(chrom, pos + ref_len, pos + ref_len + 3)
					if seq_right[0].upper() in [ref[-1], alt[-1]]:
						start_pos_r = pos + ref_len
						end_pos_r = start_pos_r + 1
						while ref_fa.fetch(chrom, start_pos_r, end_pos_r)[-1].upper() in [ref[-1], alt[-1]]:
					 		end_pos_r += 1
						seq_right = ref_fa.fetch(chrom, start_pos_r, end_pos_r)
					else:
						start_pos_r = pos + ref_len
						end_pos_r = start_pos_r + 3
						seq_right = ref_fa.fetch(chrom, start_pos_r, end_pos_r)

					motif_pos = seq_left + ref + seq_right
					motif_neg = seq_left + alt + seq_right
					
					# Combine left and right flanking sequences
					seq_flank = ref_fa.fetch(chrom, start_pos_l, end_pos_r)
					id = str(chrom)+":"+str(pos) + ":" + ref + ":" + alt
     
					ref_depth = line[5] + line[6]
					alt_depth = line[7] + line[8]
					mydict = dict(id=index, chr = chrom, pos = pos, motif_pos= motif_pos, motif_neg = motif_neg, seq_left = seq_left, seq_right = seq_right, ref_allele = ref, alt_allele=alt, ref_depth=ref_depth, alt_depth=alt_depth)			
					indel_info[index]=mydict  
					index = index + 1
					indel_tol = indel_tol + 1
					tp.append(id)

				else:
					index +=1

		#print(indel_info_out)
		## output cell indel meta information 
		
		df.to_csv(para_lst[1] + "/somatic/" + para_lst[0] + ".cell_indel.cellID.csv", index = False) 
		#df.to_csv("test/" + para_lst[0] + ".cell_indel.cellID.csv", index = False) 
		indel_info_out = pd.DataFrame()
		indel_info_out['indelID'] = tp 
		indel_info_out['index'] = range(len(tp))
		indel_info_out.to_csv(para_lst[1] + "/somatic/" + para_lst[0] + ".cell_indel.indelID.csv",index = False)
		#indel_info_out.to_csv("test/" + para_lst[0] + ".cell_indel.indelID.csv",index = False)  
		
		#####################
		read_tol = 0 
		read_cover_tol = 0 
		read_wild_tol = 0
		read_mutated_tol = 0 
		read_noAllele_tol = 0 
		overlap = 0 
		index = 0
		lower_index = min(indel_info.keys()) if indel_info else 0

		infile = pysam.AlignmentFile(in_bam,"rb")
		fp = gzip.open(para_lst[1] + "/somatic/" + para_lst[0] + ".cell_indel.mat.gz", "wt")
		#fp = gzip.open("test/" + para_lst[0] + ".cell_indel.mat.gz", "wt")
		# fp = open(para_lst[1] + "/somatic/" + para_lst[0] + ".cell_indel.mat", "wt")
		for s in infile:

			cell_barcode  = robust_get_tag(s,"CB")
			#if cell_barcode=="NotFound" and s.query_name.find("_")!=-1:
			if s.query_name.find("_")!=-1:
				### no cell barcode file detected.
				### check whether the barcode added in the query name 	
				cell_barcode = s.query_name.strip().split("_")[1]

			if cell_barcode in cell_set:
				cell_barcode_index = cell_set.index(cell_barcode)
			else:
				### cell barcode is not detected, should move to next read 
				continue

			read_name = s.query_name 
			align_chr = s.reference_name
			align_start = s.reference_start
			align_seq = s.query_sequence
			mystart = str(indel_info[lower_index]["pos"])

			### flags used to see whether SNVs covered in different scenarios
			read_tol = read_tol + 1 
			read_cover = 0
			read_wild = 0 
			read_mutated = 0
			read_noAllele = 0
			read_len = len(align_seq)

			### get the SNVs locating in [align_start, align_start + read_len] ### 
			if read_tol%1000000 == 0:
				print("scanning read " + str(read_tol)) 
			lock = 0 
			indel_cover = ""

			for i in range(lower_index, indel_tol-1,1):
				if i in indel_info.keys():
					indel_pos = indel_info[i]["pos"]
					wild_allele = indel_info[i]["ref_allele"]
					alt_allele = indel_info[i]["alt_allele"]
					if indel_pos >= align_start:
						if lock==0: 
							lower_index = i 
						lock = lock + 1 
						if indel_pos <= align_start + read_len: 
							read_cover = read_cover + 1 
							indel_cover = str(indel_cover) + ":" + str(indel_pos)
		
							motif_pos = indel_info[i]["motif_pos"]
							motif_neg = indel_info[i]["motif_neg"]

							motif_len_max = max(len(motif_pos), len(motif_neg))
							motif_len_downstream = len(indel_info[i]['seq_right']) + max(len(indel_info[i]['ref_allele']), len(indel_info[i]['alt_allele']))
							motif_len_upstream = len(indel_info[i]['seq_left']) + max(len(indel_info[i]['ref_allele']), len(indel_info[i]['alt_allele']))
						
							if re.search(motif_pos, align_seq, re.IGNORECASE):
								read_wild = read_wild + 1 
								fp.write(str(i)+"\t"+str(cell_barcode_index)+"\t0\n")
								#print(str(i)+"\t"+str(cell_barcode_index)+"\t0\n")
							elif re.search(motif_neg, align_seq, re.IGNORECASE):
								read_mutated = read_mutated + 1
								fp.write(str(i)+"\t"+str(cell_barcode_index)+"\t1\n")
								#print(str(i)+"\t"+str(cell_barcode_index)+"\t1\n")
							else:
								### the SNVs locating in the flank region of reads (shorter than the motif length)
								delta = indel_pos - align_start	

								# Partial motif search when remaining read length is less than motif length
								if read_len - delta < motif_len_downstream:
									motif_pos_part = indel_info[i]["seq_left"] + indel_info[i]["ref_allele"]
									motif_neg_part = indel_info[i]["seq_left"] + indel_info[i]["alt_allele"]
									seq_part = align_seq[read_len - motif_len_max: read_len]
									
									if re.search(motif_pos_part, seq_part, re.IGNORECASE):
										read_wild = read_wild + 1 	
										fp.write(str(i)+"\t"+str(cell_barcode_index)+"\t0\n")	
										#print(str(i)+"\t"+str(cell_barcode_index)+"\t0\n")	
									elif re.search(motif_neg_part, seq_part, re.IGNORECASE):	
										read_mutated = read_mutated + 1
										fp.write(str(i)+"\t"+str(cell_barcode_index)+"\t1\n")
										#print(str(i)+"\t"+str(cell_barcode_index)+"\t1\n")
			
								# Partial motif search when SNV is close to start of the read
								elif delta <= motif_len_upstream: 
									motif_pos_part = indel_info[i]["ref_allele"] + indel_info[i]["seq_right"]
									motif_neg_part = indel_info[i]["alt_allele"] + indel_info[i]["seq_right"]
									seq_part = align_seq[0: motif_len_max]

									if re.search(motif_pos_part, seq_part, re.IGNORECASE):
										read_wild = read_wild + 1 
										fp.write(str(i)+"\t"+str(cell_barcode_index)+"\t0\n")
										#print(str(i)+"\t"+str(cell_barcode_index)+"\t0\n")	
									elif re.search(motif_neg_part, seq_part, re.IGNORECASE):
										read_mutated = read_mutated + 1
										fp.write(str(i)+"\t"+str(cell_barcode_index)+"\t1\n")
										#print(str(i)+"\t"+str(cell_barcode_index)+"\t1\n")
								else:
									#fp.write(str(indel_info[i])+"\n")
									#fp.write(str(align_chr) + ":" + str(align_start) + ":" + align_seq+"\n") 
									read_noAllele = read_noAllele + 1 
						else:
							break 
						
			if read_cover > 0: 
				read_cover_tol = read_cover_tol + 1 
			if read_wild > 0: 
				read_wild_tol = read_wild_tol + 1 
			if read_mutated > 0 and read_wild>0: 
				overlap = overlap + 1
			if read_mutated > 0: 
				read_mutated_tol = read_mutated_tol + 1 
			if read_noAllele > 0: 
				read_noAllele_tol = read_noAllele_tol + 1
		infile.close()
		fp.close()	
		print(str(read_tol) + ":" + str(read_cover_tol) + ":" + str(read_wild_tol) + ":" + str(read_mutated_tol) + ":" + str(overlap) + ":" + str(read_noAllele_tol))
		return(para_lst[0])

import argparse

if __name__ == "__main__":
        # Set up argument parser
	parser = argparse.ArgumentParser(description="Process BAM to matrix for indel calling.")
	parser.add_argument("chr", type=int, help="Chromosome number")
	args = parser.parse_args()
	
	# Use the chromosome number as part of the input string
	chr_num = args.chr
	bam2mat_indel(f"chr{chr_num}>/rsrch8/scratch/bcb/zwang31/hapmap_test/out>/rsrch3/scratch/bcb/jdou1/scAncestry/ref/fasta/genome.fa>/rsrch8/scratch/bcb/zwang31/hapmap_test/scripts/hapmap_barcode_read_counts.csv")
	print(f"Testing indel calling for chr{chr_num}")
