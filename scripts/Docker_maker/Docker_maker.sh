#!/bin/bash

# Built from Debian Bullseye image

# To launch :
# docker run -v /home/nicolas/Stage_IAME_2022/Bact_GWAS_Docker/00Docker/tools/:/GWAS_tools -it --name TiPPeD debian:bullseye

# root password : bgwas12

## V this can help V
## apt remove r-base -y && apt autoremove -y

###
##### INSTALLING ESSENTIALS ######################################################################################################################
###

apt update && apt upgrade -y # -y gives 'yes' answer when prompted

apt install less vim tree man htop watch time sudo sed tar gzip -y
apt install python3 python3-pip -y
apt install git gdebi-core curl wget -y # gdebi -> installs .deb files similarly to apt but locally

apt install libfontconfig1-dev libssl-dev libxml2-dev libharfbuzz-dev libfribidi-dev -y
apt install libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev libmagick++-dev -y


# ll alias
echo "alias ls='ls --color=auto'" >> ~/.bashrc
echo "alias ll='ls -alF'" >> ~/.bashrc
source ~/.bashrc

###
##### INSTALLING TOOLS ######################################################################################################################
###

tools="/00Docker/tools"
mkdir -p $tools
cp -R /GWAS_tools/* $tools
cd $tools

#### I.DBGWAS #### Installing DBGWAS dependencies
printf "\n\n\nI.DBGWAS\nInstalling R and dependencies\n\n\n"

## R
export R_VERSION=4.1.3 # Set R_VERSION variable in environment, phangorn requires (≥ 4.1.0)

curl -O https://cdn.rstudio.com/r/debian-11/pkgs/r-${R_VERSION}_1_amd64.deb # Retrieve appropriate R version
printf "\n\nR version $R_VERSION .deb file retrieved from RStudio server\n\n"
gdebi --n r-${R_VERSION}_1_amd64.deb # --n for non-interactive
rm r-${R_VERSION}_1_amd64.deb
ln -s /opt/R/${R_VERSION}/bin/R /usr/bin/R
ln -s /opt/R/${R_VERSION}/bin/Rscript /usr/bin/Rscript

## R packages
printf 'install.packages("tidyverse", repos="http://cran.us.r-project.org")\n' > R_deps
printf 'install.packages("ape", repos="http://cran.us.r-project.org")\n' >> R_deps
printf 'install.packages("phangorn", repos="http://cran.us.r-project.org")\n' >> R_deps

### DBGWAS dependency: bugwas
printf 'install.packages("https://raw.githubusercontent.com/sgearle/bugwas/master/build/bugwas_1.0.tar.gz", repos=NULL, type="source")\n' >> R_DBGWAS_deps

### treeWAS dependencies
printf 'install.packages("usethis", dep=TRUE, repos="http://cran.us.r-project.org")\n' >> R_deps
printf 'install.packages("devtools", dep=TRUE, repos="http://cran.us.r-project.org")\n' >> R_deps

# GRanges
printf 'install.packages("BiocManager", repos="http://cran.us.r-project.org")\n' >> R_deps
printf 'BiocManager::install("GenomicRanges")\n' >> R_deps

Rscript R_deps
rm R_deps

#### I.DBGWAS #### Installing DBGWAS
printf "\n\n\nI.DBGWAS\nInstalling software\n\n\n"

cd $tools/dbgwas
tar -zxvf DBGWAS-0.5.4-Linux-precompiled.tar.gz
cd $tools

## Troubleshooting : phantomjs bug fixed by running next line in master shell
export OPENSSL_CONF=/etc/ssl/


#### II.POUTINE #### Installing POUTINE
printf "\n\n\nII.POUTINE\nInstalling dependencies\n\n\n"

apt install openjdk-17-jre -y # Installing Java Dev Kit 17 with corresponding Java Runtime Environment

# Installing v0.8.6 to avoid the "curly braces in filenames" bug (see POUTINE)
cd $tools/treetime
git checkout 7b1ab62
python3 -m pip install .
cd $tools

printf "\n\n\nII.POUTINE\nInstalling software\n\n\n"

## Nothing to do if tool is local (in $tools/POUTINE). Will need to be started from this directory for now.
printf "\n\n\nNot much to see here\n\n\n"


#### III.treeWAS #### Installing TreeWAS
printf "\n\n\nIII.treeWAS\nInstalling software\n\n\n"

printf 'library(devtools)\n' > R_install_treeWAS
printf 'install_local("/2022_Bact-GWAS_NiGo/00Docker/tools/treeWAS")\nlibrary(treeWAS)' >> R_install_treeWAS
Rscript R_install_treeWAS
rm R_install_treeWAS

#### IV.pyseer #### Installing Miniconda (part 1)
printf "\n\n\nIV.pyseer\nInstalling dependencies\n\n\n"

bash Miniconda3-py39_4.12.0-Linux-x86_64.sh -b


# TO RUN DIRECTLY FROM TERMINAL:
eval "$(/root/miniconda3/bin/conda shell.bash hook)"

#### Bash terminal taken over by conda, stops rest of script.
#### Follow-up in Docker_maker_part2.sh