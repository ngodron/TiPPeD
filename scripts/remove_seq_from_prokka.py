import sys

if len(sys.argv) == 1:
	print("Prokka gff path is mandatory as argument 1")
	exit()

with open(sys.argv[1],'r') as fi:
	liste=fi.readlines()
try:
  indice=liste.index("##FASTA\n")
except: 
  print("Nothing to remove, this GFF does not seem to be a native prokka output.")
  exit()

out="".join(liste[0:indice])

with open(sys.argv[1],'w') as fo:
	fo.write(out)
