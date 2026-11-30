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

name=tem1
for i in  30 35 40
do
  rsync -avz --delete ./ ../${name}_${i}/
  cd ../${name}_${i}/  
  #k=$((i*10))
  #k=$(echo "4.66*10^(19)*$i" | bc -l) #floating computation using bc
  sed "/nsegment = xxx/c\nsegment = ${i}" cbc/input_tem.nmlt > input.nmlt
  #sed "/density_unit = xxx/c\density_unit = ${i}, ${i}" cbc/input_kbm.nmlt > input.nmlt
  #sed  -i "/nsegment=/c\nsegment=${k}" input.nmlt
  yhbatch -n ${np} -p ${queue}  --job-name=${i}  ./t.sh
  cd -
done



