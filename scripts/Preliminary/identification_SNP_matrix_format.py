#!/usr/bin/python3
# coding: utf-8


import sys
import argparse
import pysam
import gffutils
from intervaltree import Interval, IntervalTree
from Bio.Data import CodonTable
from Bio import SeqIO
from Bio.Seq import Seq
from math import ceil
import copy
import pandas

def main(vcf_file, gff_file, output_file,out):
    # Load the data and prepare the GFF genes
    vcf_data = pysam.VariantFile(vcf_file)
    gff_db = gffutils.create_db(gff_file, dbfn=':memory:', merge_strategy='error', force=True)
    
    # Build the interval tree
    gene_tree = build_interval_tree(gff_db)
    
    # Analyze the mutations and write the results to a file
    sample_list=[]
    with open(vcf_file,"r") as fi:
        for line in fi:
            if "#CHROM" in line:
                sample_list=line.strip("\n").split("\t")[9:]
                break
    analyze_mutations(vcf_data, gene_tree, output_file,out,sample_list)

def build_interval_tree(gff_db):
    tree = IntervalTree()
    for gene in gff_db.all_features():
        tree.addi(gene.start, gene.end+1, gene)
    return tree

def analyze_intragenic_mutation(record, gene, output_file,snp):
    table = CodonTable.unambiguous_dna_by_id[11]
    pos = record.pos
    ref = record.ref
    strand = gene.strand
    if strand == '+':
         codon_pos = (pos - gene.start) % 3
         pos_gene=(pos - gene.start)
         sequence_gene=str(sequence.seq[gene.start-1:gene.end])
    else:
         codon_pos = (gene.end - pos) % 3
         pos_gene=(gene.end - pos)
         sequence_gene=str(sequence.seq[gene.start-1:gene.end].reverse_complement())
    if codon_pos == 0:
        codon_ref=Seq(sequence_gene[pos_gene:pos_gene+3])
        codon_mut=Seq(snp+sequence_gene[pos_gene+1:pos_gene+3])
    elif codon_pos == 1:
        codon_ref=Seq(sequence_gene[pos_gene-1:pos_gene+2])
        codon_mut=Seq(sequence_gene[pos_gene-1]+snp+sequence_gene[pos_gene+1])
    else:
        codon_ref=Seq(sequence_gene[pos_gene-2:pos_gene+1])
        codon_mut=Seq(sequence_gene[pos_gene-2:pos_gene]+snp) 
    # print(codon_ref, codon_mut, ref,snp, codon_pos, pos_gene) 
    # ref_aa = table.forward_table.get(codon_ref, None)
    ref_aa = codon_ref.translate(table=11)
    # alt_aa = table.forward_table.get(codon_mut, None)
    alt_aa = codon_mut.translate(table=11)
    return(codon_ref,codon_mut,ref_aa, alt_aa)

def filter_snp(record_pos,sample_list):
    maf=ceil(len(sample_list)*args.maf)
    maximum = len(sample_list)-maf
    snp_samples={}
    mutation_list=[]
    depth=int(record_pos.info["DPB"])
    for key in sample_list:
        curr=record_pos.samples[key]["AD"]
        if len(curr) > 1 and depth >= 30:
            if None in curr:
                tmp=list(curr)
                for i in range(len(curr)):
                    if tmp[i] == None:
                        tmp[i]=0
            else:
                tmp=list(curr)
            for i in range(1,len(tmp)):
                fraction=int(tmp[i]) / depth
                if fraction >= 0.5:
                    if record_pos.alts[i-1] not in mutation_list:
                        mutation_list.append(record_pos.alts[i-1])
                        snp_samples[record_pos.alts[i-1]]=[key]
                    else:
                        snp_samples[record_pos.alts[i-1]].append(key)
    final_list=copy.copy(mutation_list)
    for snp in mutation_list:
        if len(snp_samples[snp]) <= maf or len(snp_samples[snp]) >= maximum or snp == record_pos.ref:
            del final_list[final_list.index(snp)]
            snp_samples.pop(snp)
    return(snp_samples, final_list)

def analyze_mutations(vcf_data, gene_tree, output_file,out,sample_list):
    # print(sample_list)
    cont=1
    counter=0
    pos_list=[]
    final_dict={}
    for record in vcf_data:
        pos = record.pos
        # print(type(pos))
        # pos=4410930
        overlapping_genes = list(gene_tree[pos])
        snp_samples, snp_list=filter_snp(record,sample_list)
        Flag=False
        N_snp=len(sample_list)-1
        snp_counter=0
        if record.pos in pos_list:
            continue
        elif len(snp_list) == 0:
            continue
        elif len(snp_list) > 1:
            count=1
            Flag=True
            counter+=len(snp_list)-1
        # print(snp_list, overlapping_genes, pos, len(snp_samples.keys()))
        if overlapping_genes:
            for i in range(len(snp_list)):
                if len(snp_list[i]) == 1 and len(record.ref) == 1:
                    if Flag:
                        name="SNP_"+str(pos)+"_a"+str(count)
                        final_dict[name]=['0']*len(sample_list)
                        count+=1
                    else:
                        name="SNP_"+str(pos)
                        final_dict[name]=['0']*len(sample_list)
                    # print(pos,overlapping_genes)
                    for gene in overlapping_genes:
                        for sample in snp_samples[snp_list[i]]:
                            index=sample_list.index(sample)
                            final_dict[name][index]="1"
                        if gene.data.featuretype == "CDS":
                            codon_ref,codon_mut,ref_aa, alt_aa=analyze_intragenic_mutation(record, gene.data, output_file,snp_list[i])
                            out=str(pos)+"\t"+record.ref+"\t"+snp_list[i]+"\t"+str(codon_ref)+"\t"+str(codon_mut)+"\t"+str(ref_aa)+"\t"+str(alt_aa)+"\t"+gene.data.attributes["Locus"][0]+"\t"+gene.data.attributes["Name"][0]+"\t"+name+"\n"
                        else:
                            out=str(pos)+"\t"+record.ref+"\t"+snp_list[i]+"\t-\t-\t-\t-\t"+gene.data.attributes["Locus"][0]+"\t"+gene.data.attributes["Name"][0]+"\t"+name+"\n"
                    # print(codon_ref,codon_mut,ref_aa,alt_aa)       
                    # print(out)
                        with open(args.output_file,'a') as fo:
                            fo.write(out)
                else:
                    if Flag:
                        name="SNP_"+str(pos)+"_a"+str(count)
                        final_dict[name]=['0']*len(sample_list)
                        count+=1
                    else:
                        name="SNP_"+str(pos)
                        final_dict[name]=['0']*len(sample_list)
                    for gene in overlapping_genes:
                        for sample in snp_samples[snp_list[i]]:
                            index=sample_list.index(sample)
                            # if record.pos == 1302:
                            #     print(index,sample,strain_list[index],"ICI")
                            final_dict[name][index]="1"
                        out=str(pos)+"\t"+record.ref+"\t"+snp_list[i]+"\t-\t-\t-\t-\t"+gene.data.attributes["Locus"][0]+"\t"+gene.data.attributes["Name"][0]+"\t"+name+"\n"
                        with open(args.output_file,'a') as fo:    
                            fo.write(out)
            # if record.pos == 1302:
            #     print(final_dict['SNP_1302'])
        else:
            # if record.pos == 1552:
            #     print("##########################")
            #     break
            for i in range(len(snp_list)):
                if Flag:
                    name="SNP_inter_"+str(pos)+"_a"+str(count)
                    count+=1
                else:
                    name="SNP_inter_"+str(pos)
                final_dict[name]=['0']*len(sample_list)
                upstream_gene, downstream_gene = find_upstream_downstream_genes(pos, gene_tree)
                # print(upstream_gene,downstream_gene)
                for sample in snp_samples[snp_list[i]]:
                    index=sample_list.index(sample)
                    final_dict[name][index]="1"

                if upstream_gene.strand == "+":
                    name_up="_UP"
                else:
                    name_up="_DO"
                if downstream_gene.strand == "+":
                    name_do="_DO"
                else:
                    name_do="_UP"
                out=str(pos)+"\t"+record.ref+"\t"+snp_list[i]+"\t-\t-\t-\t-\t"+downstream_gene.attributes["Locus"][0]+name_do+"-"+upstream_gene.attributes["Locus"][0]+name_up+"\t"+downstream_gene.attributes["Name"][0]+name_do+"-"+upstream_gene.attributes["Name"][0]+name_up+"\t"+name+"\n"
                with open(args.output_file,'a') as fo:
                    fo.write(out)
                cont+=1
        # if "SNP_1302" in final_dict:
        #     print(final_dict["SNP_1302"],snp_samples,record.pos,name)
        pos_list.append(pos)

    df=pandas.DataFrame(final_dict,index=sample_list)
    print(df)
    df.to_csv(args.output_file2,sep="\t")

def find_upstream_downstream_genes(pos, gene_tree):
    # upstream_genes = sorted(gene_tree[:pos], key=lambda x: x.end, reverse=True)
    # downstream_genes = sorted(gene_tree[pos+1:], key=lambda x: x.begin)
    upstream_genes = sorted(gene_tree[pos+1:])
    downstream_genes = sorted(gene_tree[:pos])
    if(pos > 4410929):
        upstream_genes=downstream_genes[0].data
        downstream_genes=downstream_genes[-1].data
    else:
        # print(upstream_genes[0].data.strand)
        upstream_genes=upstream_genes[0].data
        downstream_genes=downstream_genes[-1].data
    return upstream_genes, downstream_genes

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Analyze mutations in a VCF file and determine whether they are intragenic or intergenic.')
    parser.add_argument('-vcf', action="store", dest='vcf_file',
        type=str, required=True, help='VCF file containing the mutations.')
    parser.add_argument('-gff', action="store", dest='gff_file',
        type=str,required=True,help='GFF file containing the gene annotations.')
    parser.add_argument('-maf',action='store',dest='maf',
        type=float, required=True, help='Minor allele frequency (MAF) threshold to use.')
    parser.add_argument('-fasta',action='store',dest='genome',
        type=str, required=True, help='H37Rv reference genome (FASTA).')
    parser.add_argument('-o',action='store',dest='output_file',
        type=str, required=True, help='Output file containing the per-SNP annotation results.')
    parser.add_argument('-o2',action='store',dest='output_file2',
        type=str, required=True, help='Output file containing the SNP presence/absence matrix (samples x SNPs).')
    args = parser.parse_args()
    if len(sys.argv)==1:
        parser.print_help()
        sys.exit(1)

    ref_dict=SeqIO.to_dict(SeqIO.parse(args.genome, "fasta"))
    sequence=ref_dict["NC_000962.3"]
    out="position\tnucl_ref\tnucl_mut\tcodon_ref\tcodon_mut\taa_ref\taa_mut\tLocus\tgene\tSNP_name\n"
    with open(args.output_file,'a') as fo:
        fo.write(out)
    main(args.vcf_file, args.gff_file, args.output_file,out)