echo 'Warning: you should have run "manually" in Docker terminal:'
echo 'eval "$(/root/miniconda3/bin/conda shell.bash hook)"'

#### Bash terminal taken over by conda, stops rest of script

#### IV.pyseer #### Installing conda channels and solver (part 2)

conda init

conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge

conda install -n base conda-libmamba-solver -y
conda config --set solver libmamba

#### IV.pyseer #### Installing pyseer & Co. (fsm-lite, seer, unitig-counter and unitig-caller) (part 3)
printf "\n\n\nIV.pyseer\nInstalling software & friends\n\n\n"

conda install pyseer seer unitig-counter unitig-caller -y
conda install fsm-lite --channel bioconda -y # Is it worth installing ? Very greedy computing, ressource-wise.


# Extra steps

## Troubleshooting : phantomjs bug of DBGWAS fixed by running next line in master shell (might need to be run after scripts via CLI)
export OPENSSL_CONF=/etc/ssl/

chgrp -R +3000 /root/miniconda3
chgrp -R +3000 /root
chmod 770 -R /root/miniconda3
chmod 770 -R /root

echo 'root:bgwas12' | chpasswd
