import sys
import os


'''
script python 

arg1: GFF of reference genome
arg2: fasta of reference genome
'''

def extract_infos(string):
	chaine=string.strip("\n").split("\t")
	return(chaine[0], int(chaine[3])-1,int(chaine[4]),chaine[-1])

genome_ref=""
with open(sys.argv[2],'r') as fi:
	fi.readline()
	for line in fi:
		genome_ref+=line.strip("\n")


out=""
with open(sys.argv[1],'r') as fi:
	for line in fi:
		chromo, start, stop, INFO = extract_infos(line)
		Locus=INFO.split(";")[0].split("=")[1]
		out+=">"+Locus+";"+chromo+":"+str(start+1)+"-"+str(stop)+"\n"+genome_ref[start:stop]+"\n"

print(out)	