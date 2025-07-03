#BSUB -W 10:00
#BSUB -L /bin/bash
#BSUB -o    /rsrch3/scratch/bcb/jdou1/scAncestry/Monopogen_v1.5/test
#BSUB -cwd  /rsrch3/scratch/bcb/jdou1/scAncestry/Monopogen_v1.5/test
#BSUB -q medium
#BSUB -n 16
#BSUB -M 10
#BSUB -R rusage[mem=40]
#BSUB -J job
#BSUB -P project_name
#PBS -S /bin/bash



path="$(cd "$(dirname "${BASH_SOURCE[0]}")/../" && pwd)"

# python  ${path}/src/Monopogen.py  preProcess -b bam.somatic.lst -o somatic  -a ${path}/apps -t 8

# python  ${path}/src/Monopogen.py  germline  \
#     -a  ${path}/apps -t 8   -r  ${path}/test/region.lst \
#     -p  ${path}/example/ \
#     -g  ${path}/example/chr20_2Mb.hg38.fa   -m 3 -s all  -o out


python  ${path}/src/Monopogen.py  somatic  \
    -a  ${path}/apps  -r  ${path}/test/region.lst  -t 22 \
    -i  out  -l ${path}/test.csv  -s featureInfo    \
    -g  ${path}/example/chr20_2Mb.hg38.fa   


python  ${path}/src/Monopogen.py  somatic  \
    -a  ${path}/apps  -r  ${path}/test/region.lst  -t 22 \
    -i  out  -l ${path}/test.csv  -s cellScan    \
    -g  ${path}/example/chr20_2Mb.hg38.fa


####### Not work due to fewer marker size 

module load R 
python  ${path}/src/Monopogen.py  somatic  \
    -a  ${path}/apps  -r  ${path}/test/region.lst  -t 22 \
    -i  out  -l ${path}/test.csv  -s LDrefinement   \
    -g  ${path}/example/chr20_2Mb.hg38.fa
