path="$(cd "$(dirname "${BASH_SOURCE[0]}")/../" && pwd)"
# export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:${path}/apps

python  ${path}/src/Monopogen.py  preProcess -b ${path}/test/bam.lst -o out  -a ${path}/apps -t 8
