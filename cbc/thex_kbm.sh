#!/bin/bash
np=512
queue=cp6

cat > t.sh <<endmsg
#!/bin/bash
date
yhrun -n ${np}  -p  ${queue} ./TEK
date
endmsg

# module load  GCC/8.5.0
# module load MPI/mpich/4.0.2-mpi-n-gcc8.5
# module load fftw/3.3.10-gcc8.5-mpi-x

module add Intel_compiler/19.0.4
module load MPI/mpich/4.0.2-mpi-x-icc19.0

module load fftw/3.3.10-icc19.0
module load lapack/3.10.0-icc19.0 

make clean
rm *.txt
make on_thex

if [[ $? -ne 0 ]]; then
    echo "*****error in compiling****"
    exit
fi


name=cbc_kbm1
for i in 0.2 0.4 0.6 0.8 1.0 1.2 1.4 1.6 1.8 2.0 2.2 2.4
do
  rsync -avz --delete ./ ../${name}_${i}/
  cd ../${name}_${i}/  
  sed "/density_unit = xxx/c\density_unit = ${i}, ${i}" cbc/input_kbm.nmlt > input.nmlt
  yhbatch -n ${np} -p ${queue}  --job-name=${i}  ./t.sh
  cd -
done


