#!/bin/bash
np=256
queue=TH_HPC3N #two queues that I can use: TH_HPC3N, debug3N
#queue=debug3N
cat > t.sh <<endmsg
#!/bin/bash
date
yhrun -n ${np}  -p  ${queue} ./TEK
date
endmsg

module load Intel_compiler/19.0.5
module load MPI/Intel/IMPI/5.1.3.210
module load lapack
module load blas
make clean
make on_tianhe
if [[ $? -ne 0 ]]; then
    echo "*****error in compiling****"
    exit
fi

name=cbc_kbm0
for i in  0.4 0.6 0.8 1.0 1.2 2.0 2.2 2.4 2.6
do
  rsync -avz --delete ./ ../${name}_${i}/
  cd ../${name}_${i}/  
  sed "/density_unit = xxx/c\density_unit = ${i}, ${i}" cbc/input_kbm.nmlt > input.nmlt
  yhbatch -n ${np} -p ${queue}  --job-name=${i}  ./t.sh
  cd -
done



